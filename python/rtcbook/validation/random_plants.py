"""Compare the search with a limit on the noise with a separate one, on random
plants with random limits. See README.md in this folder."""

import argparse
import json
import warnings
from multiprocessing import Pool

import control as ct
import numpy as np
from scipy.optimize import minimize

from rtcbook.tuning import PID, check_loop
from rtcbook.tuning.optimal import least_error, load_error

FAMILIES = ("flexible", "two light resonances", "notch", "unstable", "right-half-plane zero", "lags")
TOLERANCE = 1.003  # how far the separate search may be above a limit, because its penalty is soft


def random_plant(rng, family) -> ct.TransferFunction:
    def size(low=-1.0, high=1.0):
        return 10 ** rng.uniform(low, high)

    def pair(damping, w):
        return [w * complex(-damping, sign * np.sqrt(1 - damping**2)) for sign in (1, -1)]

    zeros = []
    if family == "flexible":
        poles = [0.0, -size(-0.5, 0.5)] + pair(size(-2.5, -0.8), size(0, 1.3))
    elif family == "two light resonances":
        poles = [-size(-0.5, 0.5)] + pair(size(-2, -0.7), size(-0.3, 0.7)) + pair(size(-2, -0.7), size(0, 1.2))
    elif family == "notch":
        poles = [-size(), -size()] + pair(size(-2, -0.5), size(-0.3, 1))
        zeros = pair(size(-2, -0.5), size(-0.3, 1))
    elif family == "unstable":
        poles = [size(-0.5, 0.3), -size(0, 1)]
    elif family == "right-half-plane zero":
        poles = [-size() for _ in range(rng.integers(1, 4))]
        zeros = [size(-0.5, 1)]
    else:
        poles = [-size() for _ in range(rng.integers(2, 6))] + [0.0] * int(rng.choice([0, 0, 1, 2]))
    num, den = np.atleast_1d(np.real(np.poly(zeros))), np.real(np.poly(poles))
    lowest = [c for c in den if c][-1]
    P = ct.tf(num * abs(lowest) / num[-1], den)  # a gain of 1 at low frequency, apart from integrators
    delay = rng.choice([0, size(-1.3, 0)])
    delay = {"unstable": 0.1, "right-half-plane zero": 0}.get(family, delay)
    return P * ct.tf(*ct.pade(delay, 3)) if delay else P


def separate_search(P, kind, Ms, Mn, ours, rng) -> PID:
    """The best of several Nelder-Mead searches over the logarithms of K, Ti,
    Td and Tf, with a penalty for breaking a limit. It doesn't find the allowed
    gains first, as the package does."""
    n = 2 if kind == "pi" else 4
    corners = np.concatenate([P.poles(), P.zeros()])
    sizes = np.abs(corners)
    sizes = sizes[sizes > 1e-9 * sizes.max()]
    num, den = (np.atleast_1d(v[0][0]) for v in ct.tfdata(P))
    num = np.trim_zeros(num, "f")
    more_poles = len(P.poles()) - len(P.zeros())
    fastest = max(sizes.max(), abs(Mn * num[0] / den[0]) ** (1 / more_poles) if more_poles else 0)
    slowest = sizes.min()
    w = [np.geomspace(1e-5 * slowest, 1e3 * fastest, 1800)]
    for p in corners:  # more points around each light resonance
        if p.imag > 0 and abs(p.real) < 0.3 * abs(p):
            away = np.geomspace(max(abs(p.real), 1e-4 * abs(p)) / 8, 0.3 * p.imag, 60)
            w += [p.imag - away, p.imag + away]
    w = np.unique(np.concatenate(w))
    G = P(1j * w)

    def controller(x):
        K, Ti, *more = np.exp(np.clip(x, -40, 40))
        return PID(K, K / Ti, K * more[0], more[1], "pidf") if more else PID(K, K / Ti, 0, 0, "pi")

    def cost(x):
        C = controller(x)
        loop = G * (C.Kp + C.Ki / (1j * w) + 1j * w * C.Kd / (1 + 1j * w * C.Tf))
        top = abs(G[-1]) * (C.Kp + C.Ki / w[-1] + C.Kd * w[-1] / abs(1 + 1j * w[-1] * C.Tf))
        over = max(np.max(np.maximum(1, np.abs(loop)) / np.abs(1 + loop)) / Ms, top / (1 - 1 / Ms))
        error = load_error(C, P)
        if not np.isfinite(error):  # unstable: go to where it is less so
            return 1e3 + np.log1p(max(0, np.max(ct.feedback(C.tf * P, 1).poles().real)))
        return np.log(error) + 300 * max(0, over - 1) + 300 * max(0, C.Mn / Mn - 1)

    starts = []
    for _ in range(80):
        wc = 10 ** rng.uniform(np.log10(slowest) - 2, np.log10(fastest) + 0.3)
        Ti, Td, Tf = 10 ** rng.uniform(-1, 2) / wc, 0.0, 0.0
        if n == 4:
            Td = 10 ** rng.uniform(-1.5, 1.5) / wc
            Tf = Td / 10 ** rng.uniform(-0.3, 1.7)
        shape = 1 + 1 / (1j * wc * Ti) + 1j * wc * Td / (1 + 1j * wc * Tf)
        K = min(1 / abs(P(1j * wc) * shape), Mn / (1 + (Td / Tf if Tf else 0)))
        x = np.log([K, Ti, Td, Tf][:n])
        starts.append((cost(x), tuple(x)))
    starts = [np.array(x) for _, x in sorted(starts)[:9]]
    if ours and ours.kind == kind and ours.Kp > 1e-12:
        near = np.log([ours.Kp, ours.Kp / ours.Ki] + ([ours.Kd / ours.Kp, ours.Tf] if n == 4 else []))
        starts += [near + rng.normal(0, 0.3, n) for _ in range(4)]
    best = (np.inf, starts[0])
    for x in starts:
        for step in (0.6, 0.2, 0.06, 0.02):
            result = minimize(cost, x, method="Nelder-Mead", options={
                "initial_simplex": np.vstack([x, x + step * np.eye(n)]), "xatol": 1e-5, "fatol": 1e-7, "maxiter": 500})
            x = result.x
        best = min(best, (float(result.fun), x), key=lambda b: b[0])
    return controller(best[1])


def random_problem(seed):
    rng = np.random.default_rng(seed)
    family = FAMILIES[seed % len(FAMILIES)]
    P = random_plant(rng, family)
    kind = str(rng.choice(["pi", "pidf", "pidf", "pidf"]))
    Ms = float(rng.choice([1.2, 1.4, 1.7, 2.0]))
    sizes = np.abs(np.concatenate([P.poles(), P.zeros()]))
    middle = np.exp(np.mean(np.log(sizes[sizes > 1e-9 * sizes.max()])))
    Mn = float(10 ** rng.uniform(-1.3, 1.7) / abs(P(1j * middle)))
    return rng, family, P, kind, Ms, Mn


def compare(seed) -> dict:
    warnings.simplefilter("ignore")
    rng, family, P, kind, Ms, Mn = random_problem(seed)
    row = {"seed": seed, "family": family, "kind": kind, "Ms": Ms, "Mn": Mn}
    C = least_error(P, kind, Ms, Mn=Mn)
    row["returned"], row["ours"] = (C.kind, load_error(C, P)) if C else (None, np.inf)
    if C:
        check = check_loop(C, P, 1.0)
        row.update(stable=check.stable, peak=max(check.Ms, check.Mt) / Ms, noise=C.Mn / Mn)
    other = separate_search(P, kind, Ms, Mn, C, rng)
    check = check_loop(other, P, 1.0)
    allowed = check.stable and max(check.Ms, check.Mt) < TOLERANCE * Ms and other.Mn < TOLERANCE * Mn
    row["separate"] = load_error(other, P) if allowed else np.inf
    return row


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--count", type=int, default=240)
    parser.add_argument("--first", type=int, default=7000)
    parser.add_argument("--jobs", type=int, default=4)
    parser.add_argument("--save")
    args = parser.parse_args()
    with Pool(args.jobs) as pool:
        rows = pool.map(compare, range(args.first, args.first + args.count), chunksize=1)
    if args.save:
        with open(args.save, "w") as file:
            json.dump(rows, file, indent=1)

    ours = [r for r in rows if r["returned"]]
    print(f"{len(rows)} plants, a design for {len(ours)}")
    print(f"not stable: {sum(not r['stable'] for r in ours)}")
    print(f"highest peak over its limit: {max(r['peak'] for r in ours):.4f}")
    print(f"highest Mn over its limit: {max(r['noise'] for r in ours):.4f}")
    print(f"only the separate search found a design: {sum(not r['returned'] and r['separate'] < np.inf for r in rows)}")
    print(f"only ours found one: {sum(r['separate'] == np.inf for r in ours)}")
    print(f"ours better by more than 1%: {sum(r['separate'] > 1.01 * r['ours'] for r in ours)}")
    worse = [r for r in ours if r["separate"] < 0.99 * r["ours"]]
    print(f"the separate search better by more than 1%: {len(worse)}")
    for r in worse:
        print(f"  seed {r['seed']}, {r['family']}, {r['kind']}, Ms {r['Ms']}: load error {r['separate'] / r['ours']:.3f} times ours")


if __name__ == "__main__":
    main()
