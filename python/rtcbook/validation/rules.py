"""Compare SIMC and AMIGO with the least load error on Garpinger's batch.

The batch is the 134 processes of Åström & Hägglund (2006), eq. 7.2, as
Garpinger's report TFRT-7645 lists them. For each process, PI and PID, this
script tunes by SIMC, iSIMC and AMIGO through rtcbook.simc() and
rtcbook.amigo(), judges each design with the process's exact delay, and
compares its load error with the least one a design with the same peaks of
S and T can have, and with the least at peaks of 1.4. No numbers from the
report are used, so the results can be published.
"""
import argparse
import json
import os
import time
import warnings
from multiprocessing import Pool

import control as ct
import numpy as np

from published_optima import denominator, exact_load_error, process
from rtcbook import amigo, parameters, pidtune, simc
from rtcbook.tuning.margins import as_tf, check_loop
from rtcbook.tuning.noise import Program, hold_delay
from rtcbook.tuning.optimal import RandomNoise, least_error, load_error

KINDS = ("PI", "PID")
RULES = ("SIMC", "iSIMC", "AMIGO")
HIGHEST = 2.0  # the highest limit pidtune takes; above it, least_error is called directly
OVER = 1.001  # an optimum's exact peaks may exceed its limit by this factor, the search's own tolerance
ATTEMPTS = 8  # designs per optimum: Padé orders 6 and 12, then lower limits
L1 = (0.01, 0.02, 0.05, 0.1, 0.3, 0.5, 0.7, 0.9, 1.0)  # the book's values for P6 and P7


def batch():
    """The 134 processes as (family, parameters), in the form process() takes."""
    processes = [(1, [T]) for T in (0.02, 0.05, 0.1, 0.2, 0.3, 0.5, 0.7, 1, 1.3, 1.5, 2, 4, 6, 8, 10, 20, 50, 100, 200,
                                    500, 1000)]
    processes += [(2, [T]) for T in (0.01, 0.02, 0.05, 0.1, 0.2, 0.3, 0.5, 0.7, 1, 1.3, 1.5, 2, 4, 6, 8, 10, 20, 50,
                                     100, 200, 500)]
    processes += [(3, [T]) for T in (0.005, 0.01, 0.02, 0.05, 0.1, 0.2, 0.5, 2, 5, 10)]
    processes += [(4, [n]) for n in (3, 4, 5, 6, 7, 8)]
    processes += [(5, [a]) for a in (0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9)]
    processes += [(6, [round(1 - L, 10), L]) for L in sorted((*L1, 0.2))]  # TFRT-7645 adds L1 = 0.2
    processes += [(7, [T, round(1 - L, 10), L]) for T in (1, 2, 5, 10) for L in L1]
    processes += [(8, [a]) for a in (0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0, 1.1)]
    processes += [(9, [T]) for T in (0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0)]
    assert len(processes) == 134
    return processes


def peaks(num, den, delay, C):
    """Ms and Mt with the exact delay."""
    corners = np.abs(np.roots(den))
    corners = [*corners[corners > 0], *([C.Ki / C.Kp] if C.Kp else [C.Ki])]
    corners += [1 / delay] if delay else []
    corners += [1 / C.Tf] if C.Tf else []
    s = 1j * np.geomspace(1e-3 * min(corners), 1e3 * max(corners), 100_000)
    controller = C.Kp + C.Ki / s + C.Kd * s / (1 + C.Tf * s)
    loop = controller * np.polyval(num, s) / np.polyval(den, s) * np.exp(-s * delay)
    return float(np.max(1 / np.abs(1 + loop))), float(np.max(np.abs(loop / (1 + loop))))


def pade(num, den, delay, order):
    p, q = ct.pade(delay, order) if delay else ([1.0], [1.0])
    return ct.tf(np.polymul(num, p), np.polymul(den, q))


def design(rule, P, kind, delay, tau_c=None):
    """A rule's design, with its warnings."""
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always", UserWarning)
        if rule == "AMIGO":
            C = amigo(P, kind, delay=delay)
        else:
            C = simc(P, kind, tau_c, delay=delay, improved=rule == "iSIMC")
    return C, [str(w.message) for w in caught]


def optimum(num, den, lags, delay, kind, limit):
    """The least load error at peaks of at most ``limit``, judged with the
    exact delay: pidtune with a Padé order of 6, then 12 if the exact peaks
    are over the limit, and then with the limit it is asked for lowered by
    the excess until they are not; above 2, least_error itself. An error
    gives the attempt that failed, without the values of earlier ones."""
    out = {"limit": limit}
    asked, order = limit, 6
    for _ in range(ATTEMPTS):
        plant = pade(num, den, delay, order)
        failed = {"limit": limit, "order": order, "asked": asked, "direct": asked > HIGHEST}
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", UserWarning)
            try:
                if asked > HIGHEST:
                    C = least_error(plant, kind.lower(), asked)
                    if C is None:
                        return {**failed, "error": "no design"}
                else:
                    C = pidtune(plant, kind, Ms=asked)
            except ValueError as error:
                return {**failed, "error": str(error)}
        Ms, Mt = peaks(num, den, delay, C)
        out.update(order=order, asked=asked, direct=asked > HIGHEST, kind=C.kind, gains=(C.Kp, C.Ki, C.Kd), Ms=Ms, Mt=Mt)
        excess = max(Ms, Mt) / limit
        if not delay or excess <= OVER:
            break
        if order == 6:
            order = 12
        else:
            asked /= excess
    out["iae"] = exact_load_error(num, den, lags, delay, C)
    return out


def run(job):
    """Every rule on one process and kind."""
    family, params, kind = job
    num, lags, delay = process(family, params)
    den = denominator(family, params, lags)
    P = ct.tf(num, den)
    out = {"family": family, "parameters": params, "kind": kind, "at_1.4": optimum(num, den, lags, delay, kind, 1.4)}
    for rule in RULES:
        try:
            C, notes = design(rule, P, kind, delay)
        except ValueError as error:
            out[rule] = {"refused": str(error)}
            continue
        Ms, Mt = peaks(num, den, delay, C)
        row = {"kind": C.kind, "gains": (C.Kp, C.Ki, C.Kd), "Ms": Ms, "Mt": Mt, "warnings": notes,
               "model": str(C.model), "iae": exact_load_error(num, den, lags, delay, C)}
        row["optimum"] = optimum(num, den, lags, delay, kind, round(max(Ms, Mt), 4))
        out[rule] = row
    return out


# --- the sweep of tau_c ------------------------------------------------------

SWEEP = [(1, [1]), (1, [10]), (4, [4]), (6, [0.9, 0.1])]
RATIOS = (0.5, 0.75, 1, 1.5, 2, 3)


def motor():
    p = parameters("T1a", examples=True)
    return ct.tf([p.Ka * p.Km], [p.J, p.B, 0])


def sweep_one(job):
    """SIMC at several tau_c, the least load error at several limits, and
    AMIGO and iSIMC as points, for one plant and kind."""
    name, kind = job
    T = None
    if name == "motor":
        P, T, delay = motor(), 0.005, 0.0

        held = P * hold_delay(T)

        def measure(C):
            """The program's peaks, and the load error with the hold's delay."""
            guess = 40.0  # rad/s, about the motor's crossovers
            wc = max((w for w, _ in check_loop(C, as_tf(held, guess), guess).crossovers), default=guess)
            check = check_loop(C, Program(P, T).plant(wc), wc)
            return check.Ms, check.Mt, load_error(C, as_tf(held, wc))

        def best(limit, design=None):
            """The least load error at the limit: with a design, at its random
            noise and with its kind of filter, as a PIDF's filter is otherwise
            tied to the crossover (filter_ratio = 3)."""
            program = Program(P, T)
            filter = design.filter if design is not None else "derivative"
            if limit <= HIGHEST:
                noise = {} if design is None else {"noise": design.noise, "filter": filter}
                C = pidtune(P, kind, T=T, Ms=limit, **noise)
            else:
                random = None if design is None else RandomNoise(design.noise, program)
                C = least_error(as_tf(held, 40.0), kind.lower(), limit, random=random, program=program, filter=filter)
            return C and (*measure(C), C.Kp, C.Ki, C.Kd, C.Tf)
    else:
        family, params = name
        num, lags, delay = process(family, params)
        den = denominator(family, params, lags)
        P = ct.tf(num, den)

        def measure(C):
            return (*peaks(num, den, delay, C), exact_load_error(num, den, lags, delay, C))

        def best(limit, design=None):
            found = optimum(num, den, lags, delay, kind, limit)
            return None if "error" in found else (found["Ms"], found["Mt"], found["iae"], *found["gains"])

    def same(point, design):
        """The least load error at the point's own peak, and for the motor at
        the design's own random noise."""
        try:
            return best(round(max(point[:2]), 4), design if name == "motor" else None)
        except ValueError:
            return None

    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        theta = simc(P, kind, T=T, delay=delay).model.theta
        simc_points = []
        for ratio in RATIOS:
            try:
                C = simc(P, kind, ratio * theta, T=T, delay=delay)
                point = measure(C)
                simc_points.append({"ratio": ratio, "tau_c": ratio * theta, "point": point, "noise": C.noise,
                                    "gains": (C.Kp, C.Ki, C.Kd, C.Tf), "least_same": same(point, C)})
            except ValueError as error:
                simc_points.append({"ratio": ratio, "tau_c": ratio * theta, "refused": str(error)})
        points = {}
        for rule in ("iSIMC", "AMIGO"):
            try:
                C = amigo(P, kind, T=T, delay=delay) if rule == "AMIGO" else simc(P, kind, T=T, delay=delay, improved=True)
                point = measure(C)
                points[rule] = {"point": point, "noise": C.noise, "filter": C.filter, "gains": (C.Kp, C.Ki, C.Kd, C.Tf),
                                "least_same": same(point, C)}
            except ValueError as error:
                points[rule] = {"refused": str(error)}
    highest = max((max(p["point"][:2]) for p in simc_points if "point" in p), default=HIGHEST)
    limits = [round(x, 2) for x in np.arange(1.2, HIGHEST + 0.001, 0.1)]
    limits += [round(x, 2) for x in np.arange(HIGHEST + 0.2, highest + 0.2, 0.2)]
    frontier = []
    for limit in limits:
        try:
            frontier.append({"limit": limit, "point": best(limit)})
        except ValueError as error:
            frontier.append({"limit": limit, "error": str(error)})
    label = "motor" if name == "motor" else f"P{name[0]} {name[1]}"
    return {"plant": label, "kind": kind, "theta": theta, "simc": simc_points, **points, "least": frontier}


# --- the summary ---------------------------------------------------------------

def ratios(rows, rule, which):
    out = []
    for r in rows:
        row = r.get(rule, {})
        best = row.get("optimum") if which == "same" else r["at_1.4"]
        if "iae" in row and best and "iae" in best and np.isfinite(best["iae"]) and best["iae"] > 0:
            out.append(row["iae"] / best["iae"])
    return out


def report(results):
    print("Load error over the least one, with the exact delay")
    print(f"{'':12}{'designed':>9}{'refused':>8}{'Ms':>12}{'Mt':>12}"
          f"{'same peak: best':>17}{'median':>8}{'worst':>7}{'Ms 1.4: median':>16}{'worst':>7}")
    for kind in KINDS:
        rows = [r for r in results if r["kind"] == kind]
        for rule in RULES:
            done = [r[rule] for r in rows if "iae" in r.get(rule, {})]
            refused = sum("refused" in r.get(rule, {}) for r in rows)
            if not done:
                continue
            same, fixed = ratios(rows, rule, "same"), ratios(rows, rule, "1.4")
            Ms, Mt = [d["Ms"] for d in done], [d["Mt"] for d in done]
            print(f"{rule + ' ' + kind:12}{len(done):9}{refused:8}{min(Ms):6.2f}-{max(Ms):<5.2f}{min(Mt):6.2f}-{max(Mt):<5.2f}"
                  f"{min(same):17.3f}{np.median(same):8.3f}{max(same):7.2f}{np.median(fixed):16.3f}{max(fixed):7.2f}")
    print("\nMedian load error over the least one at the same peak, by family")
    print(f"{'':12}" + "".join(f"{'P' + str(f):>7}" for f in range(1, 10)))
    for kind in KINDS:
        for rule in RULES:
            cells = []
            for family in range(1, 10):
                q = ratios([r for r in results if r["kind"] == kind and r["family"] == family], rule, "same")
                cells.append(f"{np.median(q):7.2f}" if q else f"{'-':>7}")
            print(f"{rule + ' ' + kind:12}" + "".join(cells))
    direct = sum(r[rule]["optimum"]["direct"] for r in results for rule in RULES if "optimum" in r.get(rule, {}))
    optima = [(r["family"], r["parameters"], r["kind"], rule, r[rule]["optimum"]) for r in results for rule in RULES
              if "Ms" in r.get(rule, {}).get("optimum", {})]
    failed = [(r["family"], r["parameters"], r["kind"], rule, r[rule]["optimum"]["error"]) for r in results
              for rule in RULES if "error" in r.get(rule, {}).get("optimum", {})]
    over = [o[:4] for o in optima if max(o[4]["Ms"], o[4]["Mt"]) > OVER * o[4]["limit"]]
    lowered = [(o[:4], round(o[4]["asked"] / o[4]["limit"], 4)) for o in optima if o[4]["asked"] < o[4]["limit"]]
    print(f"\nOptima above a peak of {HIGHEST:g}, from least_error directly: {direct}. Optima over their limit by more than "
          f"{100 * (OVER - 1):g}% with the exact delay: {len(over)} {over[:5] if over else ''}. Optima for which pidtune "
          f"was asked for a lower limit: {len(lowered)} {lowered[:8] if lowered else ''}. Optima with no design: "
          f"{len(failed)} {failed[:5] if failed else ''}")


def report_sweep(sweep):
    print("\nThe sweep of tau_c: (peak, load error) for SIMC, and the least load error at the same peak "
          "(for the motor's PIDFs, also at the same random noise and with the same kind of filter)")
    for s in sweep:
        print(f"{s['plant']} {s['kind']}, theta {s['theta']:.4g}")
        def line(name, p):
            if "point" not in p:
                return f"  {name}: refused"
            peak, iae, least = max(p["point"][:2]), p["point"][2], p.get("least_same")
            return (f"  {name}: peak {peak:.2f}, IAE {iae:.4g}"
                    + (f", least at that peak {least[2]:.4g} ({iae / least[2]:.2f}x)" if least else ""))
        for p in s["simc"]:
            print(line(f"tau_c {p['ratio']:4g} theta", p))
        for rule in ("iSIMC", "AMIGO"):
            if rule in s:
                print(line(rule, s[rule]))


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--every", type=int, default=1, help="try only every n-th process")
    parser.add_argument("--jobs", type=int, default=max(1, (os.cpu_count() or 2) - 2))
    parser.add_argument("--save", help="write every result to this JSON file")
    parser.add_argument("--sweep", action="store_true", help="also sweep SIMC's tau_c on a few plants and the motor")
    args = parser.parse_args()

    jobs = [(family, params, kind) for family, params in batch()[::args.every] for kind in KINDS]
    start = time.perf_counter()
    with Pool(args.jobs) as pool:
        results = pool.map(run, jobs, chunksize=1)
        sweep = pool.map(sweep_one, [(name, kind) for name in [*SWEEP, "motor"]
                                     for kind in (("PIDF",) if name == "motor" else KINDS)], chunksize=1) if args.sweep else None
    if args.save:
        with open(args.save, "w") as file:
            json.dump({"batch": results, **({"sweep": sweep} if sweep else {})}, file)
    report(results)
    if sweep:
        report_sweep(sweep)
    print(f"\n{time.perf_counter() - start:.0f} s")


if __name__ == "__main__":
    main()
