"""When is a filter on the measurement better than one on the derivative? See
README.md in this folder."""

import argparse
import json
import warnings
from multiprocessing import Pool

import control as ct
import numpy as np
from published_optima import denominator, process

from rtcbook import parameters, pidtune

# Garpinger's (2015) processes, by family and parameters, and four others
PROCESSES = ((1, (0.3,)), (1, (8.0,)), (2, (0.02,)), (2, (1.5,)), (3, (2.0,)), (5, (0.1,)), (6, (0.99, 0.01)), (7, (1.0, 0.0, 1.0)))
OTHERS = {"integrator with a delay": ([1], [1, 0], 0.1), "resonance with a delay": ([1], [1, 0.2, 1], 0.1),
          "resonance and lag": ([1], [1, 1.2, 1.2, 1], 0), "right-half-plane zero": ([-1, 1], [1, 2, 1], 0)}
RATES = (12, 30, 80, 200, 800)  # the sample rate over the crossover of the design without T or a limit
LEVELS = (2.0, 1.0, 0.3)  # the limit on the noise over that of the design without one


def plants() -> dict[str, ct.TransferFunction]:
    out = {}
    for family, values in PROCESSES:
        num, lags, delay = process(family, values)
        out[f"P{family} {values}"] = ct.tf(num, denominator(family, values, lags)) * (ct.tf(*ct.pade(delay, 4)) if delay else 1)
    for name, (num, den, delay) in OTHERS.items():
        out[name] = ct.tf(num, den) * (ct.tf(*ct.pade(delay, 3)) if delay else 1)
    return out


def motor():
    p = parameters("T1a", examples=True)
    return ct.tf([p.Ka * p.Km], [p.J, p.B, 0])


def compare(job) -> list[dict]:
    """The two filters at the same noise, for one plant and sample period."""
    warnings.simplefilter("ignore")
    name, rate = job
    if rate is None:
        L, T, levels = motor(), 0.005, (2.0, 1.0, 0.5, 0.3, 0.1)
    else:
        L, levels = plants()[name], LEVELS
        T = 2 * np.pi / (rate * pidtune(L, "PIDF").wc)
    default, rows = pidtune(L, "PIDF", T=T).noise, []
    for level in levels:
        row = {"plant": name, "rate": rate, "T": T, "level": level, "noise": level * default}
        for filter in ("derivative", "measurement"):
            C = pidtune(L, "PIDF", T=T, noise=level * default, filter=filter)
            row[filter] = {"kind": C.kind, "iae": C.iae, "jump": C.jump, "wc": C.wc, "Tf": C.Tf, "noise": C.noise, "H2": C.H2}
        if row["derivative"]["kind"] != "i":
            rows.append(row)
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jobs", type=int, default=4)
    parser.add_argument("--save")
    args = parser.parse_args()
    jobs = [("motor", None)] + [(name, rate) for rate in RATES for name in plants()]
    with Pool(args.jobs) as pool:
        rows = [row for rows in pool.imap_unordered(compare, jobs, chunksize=1) for row in rows]
    if args.save:
        with open(args.save, "w") as file:
            json.dump(rows, file, indent=1)

    report(rows)


def report(rows):
    def ratios(rate, level, what):
        return [r["measurement"][what] / r["derivative"][what] for r in rows if (r["rate"], r["level"]) == (rate, level)]

    print("With the filter on the measurement, over the filter on the derivative, at the same noise.")
    print("For each limit: the median, lowest and highest load error, and the median jump")
    print("sample rate over crossover | " + " | ".join(f"{level:g} times the noise" for level in LEVELS))
    for rate in RATES:
        cells = []
        for level in LEVELS:
            errors, jumps = ratios(rate, level, "iae"), ratios(rate, level, "jump")
            cells.append(f"{np.median(errors):.2f} ({min(errors):.2f} to {max(errors):.2f}), {np.median(jumps):.1f}" if errors else "-")
        print(f"{rate} | " + " | ".join(cells))
    print("the motor at 5 ms:")
    for r in sorted((r for r in rows if r["plant"] == "motor"), key=lambda r: -r["level"]):
        print(f"  noise {r['noise']:.3g}: load error {r['derivative']['iae']:.4g} and {r['measurement']['iae']:.4g}, "
              f"jump {r['derivative']['jump']:.3g} and {r['measurement']['jump']:.3g}")
    # With the filter on the measurement the H2 norm is finite, and sqrt(T) times the norm is nearly the noise.
    some = [(r["measurement"]["Tf"] / r["T"], np.sqrt(r["T"]) * r["measurement"]["H2"] / r["measurement"]["noise"])
            for r in rows if r["measurement"]["kind"] == "pidf"]
    print("sqrt(T) times the H2 norm over the noise, by the filter time in sample periods:")
    for low, high in ((0, 0.5), (0.5, 1), (1, 2), (2, 5), (5, np.inf)):
        ratios = [x for t, x in some if low <= t < high]
        if ratios:
            print(f"  {low} to {high:g}: {len(ratios)} designs, {min(ratios):.3g} to {max(ratios):.3g}")


if __name__ == "__main__":
    main()
