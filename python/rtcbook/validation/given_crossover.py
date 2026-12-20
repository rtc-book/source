"""Compare the search at a given crossover with a separate one, on random
plants with random crossovers and limits. See README.md in this folder."""

import argparse
import json
import time
import warnings
from multiprocessing import Pool

import control as ct
import numpy as np
from random_plants import FAMILIES, random_plant
from scipy.optimize import minimize

from rtcbook.tuning import PID, check_loop, pidtune
from rtcbook.tuning.crossover import least_error_at, least_peak_at
from rtcbook.tuning.noise import Program, hold_delay
from rtcbook.tuning.optimal import load_error

TOLERANCE = 1.003  # how far the separate search may be above a limit, because its penalty is soft


def random_problem(seed):
    """A plant (with the delay of the program, if there is one), the program,
    and what is asked for. A third of the limits are those that a design from
    the equations keeps to, and the last result is that design."""
    rng = np.random.default_rng(seed)
    P = random_plant(rng, FAMILIES[seed % len(FAMILIES)])
    sizes = np.abs(np.concatenate([P.poles(), P.zeros()]))
    middle = np.exp(np.mean(np.log(sizes[sizes > 1e-9 * sizes.max()])))
    kind = str(rng.choice(["pi", "pid", "pidf", "pidf", "pidf"]))
    pm = None if rng.random() < 0.4 else float(rng.uniform(35, 70))
    ratio = float(rng.choice([3.0, 3.0, 10.0]))
    sampled, any_crossover, plant = kind != "pid" and rng.random() < 0.4, rng.random() < 0.2, P
    simple = rng.random() < 1 / 3  # whether the limits come from the equations instead of the search
    for _ in range(12 + 28 * simple):
        wc, program, T = float(10 ** rng.uniform(-1.3, 1.3) * middle), None, None
        if sampled:
            T = float(10 ** rng.uniform(-2.5, -0.5) / wc)
            program, P = Program(plant, T), plant * hold_delay(T)
        if simple:
            want = {"kind": kind, "wc": wc, "Ms": 1.95, "pm": None, "filter_ratio": ratio}
            C = equations(plant, want, T, float(rng.uniform(30, 70)))
            if C:
                j = judge(C, P, program, want)
                if meets(j, 1.0):
                    want["Ms"] = 1.95 * max(j["peak"], j["end"]) * 1.005
                    return rng, P, program, {**want, "pm": pm and j["spare"] - 0.1}, C
            continue
        lowest = least_peak_at(P, kind, wc, ratio, program)
        if any_crossover or lowest < 1.9:
            break
    # Limits from just above the lowest possible, and, at some crossovers, below it
    Ms = float(rng.choice([1.2, 1.4, 1.7, 2.0]) if any_crossover or simple else min(2.0, lowest * rng.choice([1.02, 1.1, 1.25, 1.5])))
    return rng, P, program, {"kind": kind, "wc": wc, "Ms": Ms, "pm": pm, "filter_ratio": ratio}, None


def equations(plant, want, T, pm) -> PID | None:
    """The design with two equal zeros, if there is one."""
    try:
        C = pidtune(plant, want["kind"], want["wc"], pm, T=T, filter_ratio=want["filter_ratio"])
    except ValueError:
        return None
    return PID(C.Kp, C.Ki, C.Kd, C.Tf, C.kind) if C.kind == want["kind"] else None


def separate_search(P, program, want, ours, rng) -> PID:
    """The best of several Nelder-Mead searches over the logarithms of Ti and
    Td, with a penalty for breaking a limit. The crossover gives the gain."""
    wc, Ms, pm, n = want["wc"], want["Ms"], want["pm"], 1 if want["kind"] == "pi" else 2
    Tf = 1 / (want["filter_ratio"] * wc) if want["kind"] == "pidf" else 0.0
    corners = np.concatenate([P.poles(), P.zeros()])
    sizes = np.abs(corners)
    sizes = np.append(sizes[sizes > 1e-9 * sizes.max()], wc)
    w = [np.geomspace(1e-4 * sizes.min(), 1e3 * sizes.max(), 1500), np.geomspace(wc / 30, 30 * wc, 400), [wc]]
    for p in corners:  # more points around each light resonance
        if p.imag > 0 and abs(p.real) < 0.3 * abs(p):
            away = np.geomspace(max(abs(p.real), 1e-4 * abs(p)) / 8, 0.3 * p.imag, 60)
            w += [p.imag - away, p.imag + away]
    w = np.unique(np.concatenate(w))
    at, G = int(np.searchsorted(w, wc)), P(1j * w)
    H = program.response(w) if program else G

    def controller(x):
        Ti, Td = (*np.exp(np.clip(x, -40, 40)), 0.0)[:2]
        shape = 1 + 1 / (1j * wc * Ti) + 1j * wc * Td / (1 + 1j * wc * Tf)
        K = float(1 / abs(G[at] * shape))
        return PID(K, K / Ti, K * Td, Tf if n == 2 else 0.0, want["kind"])

    def cost(x):
        C = controller(x)
        c = C.Kp + C.Ki / (1j * w) + 1j * w * C.Kd / (1 + 1j * w * C.Tf)
        over, size = 0.0, np.abs(G * c)
        for loop in (G * c, H * c) if program else (G * c,):
            over = max(over, np.max(np.maximum(1, np.abs(loop)) / np.abs(1 + loop)) / Ms)
        over = max(over, np.max(size[at + 1:]) / (1 - 1e-9), np.max(size[w > 2 * wc]) / 0.7, size[-1] / (1 - 1 / Ms))
        if pm:
            crosses = np.flatnonzero((size[:at] >= 1) != (size[1:at + 1] >= 1))
            near = np.abs(1 + (G * c)[np.append(crosses, at)])
            over = max(over, 2 * np.sin(np.radians(pm) / 2) / np.min(near))
        try:
            error = load_error(C, P)
        except np.linalg.LinAlgError:
            return 1e6
        if not np.isfinite(error):
            return 1e3 + np.log1p(max(0, np.max(ct.feedback(C.tf * P, 1).poles().real)) / wc)
        return np.log(error) + 300 * max(0, over - 1)

    starts = []
    for _ in range(60):
        x = np.log(10 ** rng.uniform([-2, -2.5][:n], [2, 1.5][:n]) / wc)
        starts.append((cost(x), tuple(x)))
    starts = [np.array(x) for _, x in sorted(starts)[:8]]
    if ours and ours.kind == want["kind"] and ours.Kp > 1e-12:
        near = np.log([ours.Kp / ours.Ki] + ([ours.Kd / ours.Kp] if n == 2 else []))
        starts += [near + rng.normal(0, 0.3, n) for _ in range(4)]
    best = (np.inf, starts[0])
    for x in starts:
        for step in (0.6, 0.2, 0.06, 0.02, 0.006):
            result = minimize(cost, x, method="Nelder-Mead", options={
                "initial_simplex": np.vstack([x, x + step * np.eye(n)]), "xatol": 1e-6, "fatol": 1e-7, "maxiter": 400})
            x = result.x
        best = min(best, (float(result.fun), x), key=lambda b: b[0])
    return controller(best[1])


def judge(C, P, program, want) -> dict:
    """Whether a design is stable, its highest peak over the limit, its margin
    less the one asked for, its highest crossover over the one asked for, its
    highest loop gain from an octave above that, and what the loop gain that is
    left at high frequency counts as, over the limit."""
    wc = want["wc"]
    checks = [check_loop(C, P, wc)] + ([check_loop(C, program.plant(wc), wc)] if program else [])
    return {"stable": all(c.stable for c in checks), "peak": max(max(c.Ms, c.Mt) for c in checks) / want["Ms"],
            "spare": abs(checks[0].phase_margin) - (want["pm"] or 0),
            "crossover": max((w for w, _ in checks[0].crossovers), default=np.inf) / wc, "octave_up": octave_up(C, P, wc),
            "end": 1 / max(1e-9, 1 - checks[0].high_frequency_gain) / want["Ms"]}


def octave_up(C, P, wc) -> float:
    """The highest loop gain from an octave above the crossover."""
    corners = np.concatenate([P.poles(), P.zeros()])
    w = np.geomspace(2 * wc, 1e3 * max(wc, *np.abs(corners)), 4000)
    for p in corners[corners.imag > 0]:
        w = np.append(w, p.imag + np.linspace(-5, 5, 400) * abs(p.real))
    return float(np.max(np.abs((C.tf * P)(1j * w[w >= 2 * wc]))))


def meets(j, peak=TOLERANCE, spare=-0.2) -> bool:
    return j["stable"] and j["peak"] < peak and j["spare"] > spare and abs(j["crossover"] - 1) < 1e-4 and j["octave_up"] < 0.7 * peak and j["end"] < peak


def compare(seed) -> dict:
    warnings.simplefilter("ignore")
    rng, P, program, want, simple = random_problem(seed)
    start = time.perf_counter()
    C = least_error_at(P, program=program, **want)
    row = {"seed": seed, "family": FAMILIES[seed % len(FAMILIES)], "T": program and program.T, **want,
           "seconds": time.perf_counter() - start, "returned": C and C.kind, "ours": load_error(C, P) if C else np.inf,
           "equations": load_error(simple, P) if simple else None}
    if C:
        row["judged"] = judge(C, P, program, want)
    other = separate_search(P, program, want, C, rng)
    judged = judge(other, P, program, want)
    row["separate"], row["separate_judged"] = load_error(other, P) if meets(judged) else np.inf, judged
    if row["separate"] < 0.99 * row["ours"]:
        # Near the edge of what is possible the tolerance matters. So tune again, with the limits that the separate design reached.
        want = {**want, "Ms": want["Ms"] * max(1, judged["peak"]), "pm": want["pm"] and want["pm"] + min(0, judged["spare"])}
        again = least_error_at(P, program=program, **want)
        row["ours_again"] = load_error(again, P) if again else np.inf
    return row


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--count", type=int, default=240)
    parser.add_argument("--first", type=int, default=1000)
    parser.add_argument("--jobs", type=int, default=4)
    parser.add_argument("--save")
    args = parser.parse_args()
    rows = []
    with Pool(args.jobs) as pool:
        for row in pool.imap(compare, range(args.first, args.first + args.count), chunksize=1):
            rows.append(row)
            if args.save:
                with open(args.save, "w") as file:
                    json.dump(rows, file, indent=1)

    ours = [r for r in rows if r["returned"]]
    print(f"{len(rows)} problems, a design for {len(ours)}")
    print(f"limits not met: {sum(not meets(r['judged'], 1.002, -1e-3) for r in ours)}")
    print(f"highest peak over its limit: {max(r['judged']['peak'] for r in ours):.4f}")
    print(f"smallest margin less the one asked for: {min(r['judged']['spare'] for r in ours):.4f} degrees")
    print(f"only ours found one: {sum(r['separate'] == np.inf for r in ours)}")
    print(f"ours better by more than 1%: {sum(r['separate'] > 1.01 * r['ours'] for r in ours)}")
    simple = [r for r in rows if r["equations"] is not None]
    print(f"limits from the equations: {len(simple)}, with a better design from the equations: {sum(r['ours'] > 1.001 * r['equations'] for r in simple)}")
    print(f"seconds: median {np.median([r['seconds'] for r in rows]):.2f}, longest {max(r['seconds'] for r in rows):.2f}")
    worse = [r for r in rows if r["separate"] < 0.99 * r["ours"]]
    print(f"the separate search better by more than 1%, or the only one with a design: {len(worse)}")
    for r in worse:
        print(f"  seed {r['seed']}, {r['family']}, {r['kind']}, wc {r['wc']:.3g}, Ms {r['Ms']}, pm {r['pm'] and round(r['pm'], 1)}, T {r['T']}: "
              f"load error {r['separate'] / r['ours']:.3f} times ours, {r['separate'] / r['ours_again']:.3f} times at the same limits")


if __name__ == "__main__":
    main()
