"""Compare rtcbook.pidtune() without a crossover with published optimal designs.

Garpinger's report TFRT-7645 (2015) prints the PI and PID controllers with the
least load error for 134 processes, with the peaks of S and T limited to 1.2,
1.4, 1.6 and 1.8. This script reads those 1,072 designs from the report, tunes
the same processes, and judges both sets of gains with the process's exact
delay. The report may not be redistributed, so download it yourself; README.md
here says how.
"""
import argparse
import json
import os
import re
import subprocess
import time
import warnings
from multiprocessing import Pool

import control as ct
import numpy as np
from scipy.signal import lfilter

from rtcbook import PID, pidtune
from rtcbook.tuning.optimal import load_error

LIMITS = (1.2, 1.4, 1.6, 1.8)


# --- the published designs ------------------------------------------------

def published(pdf):
    """The rows of tables 1 to 72: the unfiltered PI and PID controllers."""
    text = subprocess.run(["pdftotext", "-layout", pdf, "-"], capture_output=True, text=True, check=True).stdout
    rows, table = [], None
    for line in text.splitlines():
        title = re.search(r"Table (\d+)\s+P(\d)", line)
        if title:
            what = re.search(r"Unfiltered (PID|PI)\b.*?([\d.]+)\s*$", line)
            table = (int(title[2]), what[1], float(what[2])) if what else None
            continue
        cells = line.split()
        if not table or len(cells) < 7 or not all(re.fullmatch(r"[\d.]+", c) for c in cells):
            continue
        family, kind, limit = table
        values = [float(c) for c in cells]
        n = {6: 2, 7: 3}.get(family, 1)  # the number of process parameters
        if len(values) != n + (8 if kind == "PID" else 6):
            continue
        K, Ti = values[n + 1], values[n + 2]
        Td = values[n + 3] if kind == "PID" else 0.0
        rows.append({"family": family, "parameters": values[:n], "kind": kind, "limit": limit,
                     "gains": (K, K / Ti, K * Td)})
    return rows


# --- the processes --------------------------------------------------------

def process(family, parameters):
    """The numerator, the lags (0 for an integrator) and the delay."""
    a = parameters[0]
    return {
        1: lambda: ([1.0], [a], 1.0),
        2: lambda: ([1.0], [a, a], 1.0),
        3: lambda: ([1.0], [1.0, a, a], 0.0),
        4: lambda: ([1.0], [1.0] * int(a), 0.0),
        5: lambda: ([1.0], [1.0, a, a**2, a**3], 0.0),
        6: lambda: ([1.0], [0.0, a] if a else [0.0], parameters[1]),
        7: lambda: ([1.0], [a, parameters[1]] if parameters[1] else [a], parameters[2]),
        8: lambda: ([-a, 1.0], [1.0] * 3, 0.0),
        9: lambda: ([1.0], None, 0.0),
    }[family]()


def denominator(family, parameters, lags):
    if family == 9:
        T = parameters[0]
        return np.polymul([1, 1], [T * T, 1.4 * T, 1])
    den = np.array([1.0])
    for lag in lags:
        den = np.polymul(den, [lag, 1.0] if lag else [1.0, 0.0])
    return den


def peak(num, den, delay, C):
    """The larger peak of S and T, with the exact delay."""
    corners = np.abs(np.roots(den))
    corners = [*corners[corners > 0], C.Ki / C.Kp]
    corners += [1 / delay] if delay else []
    corners += [1 / C.Tf] if C.Tf else []
    s = 1j * np.geomspace(1e-3 * min(corners), 1e3 * max(corners), 100_000)
    controller = C.Kp + C.Ki / s + C.Kd * s / (1 + C.Tf * s)
    loop = controller * np.polyval(num, s) / np.polyval(den, s) * np.exp(-s * delay)
    return float(np.max(np.maximum(1, np.abs(loop)) / np.abs(1 + loop)))


def exact_load_error(num, den, lags, delay, C):
    """The IAE after a unit load step. With a delay, the loop is simulated one
    delay at a time, because the controller can't see anything newer."""
    if not delay:
        return load_error(C, ct.tf(num, den))
    n = int(np.ceil(delay / min(delay / 200, min([lag for lag in lags if lag] + [delay]) / 20)))
    dt = delay / n
    filters = [([dt / (2 * T + dt)] * 2, [1, -(2 * T - dt) / (2 * T + dt)]) if T else ([dt / 2] * 2, [1, -1.0])
               for T in lags]
    states = [np.zeros(1) for _ in lags]
    u, integral, y_last, total, previous, mark = np.zeros(n), 0.0, 0.0, 0.0, 0.0, 64
    for block in range(1, 2**17):
        y = u
        for i, (b, a) in enumerate(filters):
            before, (y, states[i]) = y, lfilter(b, a, y, zi=states[i])
        slope = (before - y) / lags[-1] if lags[-1] else before
        area = np.cumsum((np.concatenate([[y_last], y[:-1]]) + y) / 2) * dt + integral
        integral, y_last = area[-1], y[-1]
        total += float(np.sum(np.abs(y))) * dt
        u = 1 - (C.Kp * y + C.Ki * area + C.Kd * slope)
        if not np.isfinite(total) or total > 1e9:
            return np.inf
        if block == mark:
            if block >= 128 and total - previous < 1e-5 * total:
                return total
            previous, mark = total, 2 * mark
    return np.nan


# --- the comparison -------------------------------------------------------

def tune(job):
    """One design, with a higher Padé order if the exact delay breaks the limit."""
    family, parameters, kind, limit, ratio, gains = job
    num, lags, delay = process(family, parameters)
    den = denominator(family, parameters, lags)
    out = {"family": family, "parameters": parameters, "kind": kind, "limit": limit, "ratio": ratio}
    for order in (6, 12):
        pade_num, pade_den = ct.pade(delay, order) if delay else ([1.0], [1.0])
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", UserWarning)
            start = time.perf_counter()
            C = pidtune(ct.tf(np.polymul(num, pade_num), np.polymul(den, pade_den)), kind, Ms=limit, filter_ratio=ratio)
            seconds = time.perf_counter() - start
        out.update(order=order, seconds=seconds, returned=C.kind, iae=C.iae, peak=peak(num, den, delay, C),
                   gains=(C.Kp, C.Ki, C.Kd, C.Tf))
        out.setdefault("first_peak", out["peak"])
        if not delay or out["peak"] <= 1.005 * limit:
            break
    if gains:
        theirs = PID(*gains, 0.0, "pid")
        out["exact"] = exact_load_error(num, den, lags, delay, C)
        out["published"] = exact_load_error(num, den, lags, delay, theirs)
        out["published_peak"] = peak(num, den, delay, theirs)
    return out


def report(results):
    def name(r, kind=None, limit=None):
        return r["family"], tuple(r["parameters"]), kind or r["kind"], limit or r["limit"]

    by_name = {name(r): r for r in results if r["ratio"] == 3.0}
    print("IAE over the published design's (exact delay)")
    print(f"{'':10}{'n':>5}{'median':>9}{'5%':>7}{'95%':>7}{'worst':>8}{'  peak over the limit, worst'}")
    for kind in ("PI", "PID"):
        for limit in LIMITS:
            rows = [r for r in results if r["kind"] == kind and r["limit"] == limit]
            if rows:
                q = [r["exact"] / r["published"] for r in rows]
                low, high = np.percentile(q, [5, 95])
                print(f"{kind:4}{limit:<6}{len(q):5}{np.median(q):9.4f}{low:7.3f}{high:7.3f}{max(q):8.4f}"
                      f"{max(r['peak'] / limit for r in rows):10.4f}")
    over = [r for r in results if r["first_peak"] > 1.005 * r["limit"]]
    still = [r for r in over if r["peak"] > 1.005 * r["limit"]]
    print(f"\n{len(results)} designs; over the limit by more than 0.5% with the exact delay: {len(over)} with a Padé "
          f"order of 6, {len(still)} of them with 12 too")
    for r in still:
        print(f"  P{r['family']} {r['parameters']} {r['kind']} at {r['limit']}: {r['peak']:.3f}")
    worse = [name(r) for r in by_name.values() for limit in LIMITS
             if limit > r["limit"] and (up := by_name.get(name(r, limit=limit))) and up["order"] == r["order"]
             and up["iae"] > 1.001 * r["iae"]]
    print(f"Designs with more load error at a higher limit: {worse or 'none'}")

    pidfs = [r for r in results if r["kind"] == "PIDF"]
    if pidfs:
        print("\nPIDF, medians\nlimit  filter pole   IAE/PID's   IAE/PI's (worst)   high-frequency gain/PI's")
        for limit, ratio in sorted({(r["limit"], r["ratio"]) for r in pidfs}):
            rows = [r for r in pidfs if (r["limit"], r["ratio"]) == (limit, ratio)]
            pid = [r["iae"] / by_name[name(r, "PID")]["iae"] for r in rows]
            pi = [r["iae"] / by_name[name(r, "PI")]["iae"] for r in rows]
            high = [(r["gains"][0] + r["gains"][2] / r["gains"][3]) / by_name[name(r, "PI")]["gains"][0]
                    for r in rows if r["returned"] == "pidf"]
            print(f"{limit:<7}{ratio:4g} wc{np.median(pid):13.2f}{np.median(pi):11.2f} ({max(pi):.2f})"
                  f"{np.median(high):17.1f}   PI returned: {sum(r['returned'] != 'pidf' for r in rows)}")


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("pdf", help="the downloaded report")
    parser.add_argument("--every", type=int, default=1, help="try only every n-th process")
    parser.add_argument("--pidf", action="store_true", help="also compare PIDFs with the PIs and PIDs")
    parser.add_argument("--jobs", type=int, default=max(1, (os.cpu_count() or 2) - 2))
    parser.add_argument("--save", help="write every result to this JSON file")
    args = parser.parse_args()

    rows = published(args.pdf)
    processes = sorted({(r["family"], *r["parameters"]) for r in rows})
    print(f"{len(rows)} published designs for {len(processes)} processes")
    chosen = set(processes[::args.every])
    rows = [r for r in rows if (r["family"], *r["parameters"]) in chosen]
    jobs = [(r["family"], r["parameters"], r["kind"], r["limit"], 3.0, r["gains"]) for r in rows]
    if args.pidf:
        jobs += [(r["family"], r["parameters"], "PIDF", r["limit"], ratio, None) for r in rows if r["kind"] == "PI"
                 for ratio in ((3.0, 5.0, 10.0) if r["limit"] == 1.4 else (3.0,))]
    start = time.perf_counter()
    with Pool(args.jobs) as pool:
        results = pool.map(tune, jobs, chunksize=1)
    if args.save:
        with open(args.save, "w") as file:
            json.dump(results, file)
    report(results)
    print(f"\n{time.perf_counter() - start:.0f} s")


if __name__ == "__main__":
    main()
