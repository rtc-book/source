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
from rtcbook.tuning.noise import Program, h2_norm, hold_delay, noise_ratio
from rtcbook.tuning.optimal import RandomNoise, least_error, load_error

FAMILIES = ("flexible", "two light resonances", "notch", "unstable", "right-half-plane zero", "lags")
MEASURES = ("Mn", "noise", "H2")
TOLERANCE = 1.003  # how far the separate search may be above a limit, because its penalty is soft


def weights(x):
    """For the integral of samples at ``x`` by the trapezoidal rule."""
    steps = np.diff(x) / 2
    return np.concatenate([steps, [0]]) + np.concatenate([[0], steps])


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


def separate_search(P, kind, Ms, measure, most, filter, program, ours, rng) -> PID:
    """The best of several Nelder-Mead searches over the logarithms of K, Ti,
    Td and Tf, with a penalty for breaking a limit. It doesn't find the allowed
    gains first, as the package does."""
    # The same limit as a gain at high frequency, for the range of the starts
    Mn = most if measure != "H2" else most / np.exp(np.mean(np.log(np.abs([p for p in P.poles() if abs(p) > 1e-9])))) ** 0.5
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
    if measure == "noise":  # the program's frequencies, up to half the sample rate
        T = program.T
        f = np.union1d(np.geomspace(1e-5, 1, 600), np.linspace(0, 1, 600))[1:-1] * np.pi / T
        f = np.union1d(f, (1 - np.geomspace(1e-9, 0.5, 600)) * np.pi / T)  # where a filter much faster than T has its peak
        sharp = [2 / T * np.arctan(p.imag * T / 2) for p in program.plant(1 / T).poles() if p.imag > 0 and abs(p.real) < 0.3 * abs(p)]
        f = np.unique(np.concatenate([f, *(x * (1 + np.linspace(-0.2, 0.2, 800)) for x in sharp)]))
        f = f[f < np.pi / T]
        s = 2j / T * np.tan(f * T / 2)
        H, each = program.response(s.imag), weights(f) * T / np.pi
    else:  # far enough up for the noise that a very fast filter lets through
        f = np.union1d(w, np.geomspace(w[-1], 1e9 * fastest, 1500))
        s, H, each = 1j * f, P(1j * f), weights(f) / np.pi

    def controller(x):
        K, Ti, *more = np.exp(np.clip(x, -40, 40))
        return PID(K, K / Ti, K * more[0], more[1], "pidf", filter=filter) if more else PID(K, K / Ti, 0, 0, "pi")

    def response(C, s):
        if C.filter == "measurement":
            return (C.Kp + C.Ki / s + s * C.Kd) / (1 + s * C.Tf + (s * C.Tf) ** 2 / 2)
        return C.Kp + C.Ki / s + s * C.Kd / (1 + s * C.Tf)

    def peak(loop):
        return np.max(np.maximum(1, np.abs(loop)) / np.abs(1 + loop))

    def noise(C):
        """The noise over its limit, and the program's peak."""
        if measure == "Mn":
            return C.Mn / most, 0
        c = response(C, s)
        size = np.sqrt(np.sum(each * np.abs(c / (1 + c * H)) ** 2))
        return size / most, peak(c * H) if measure == "noise" else 0

    def cost(x):
        C = controller(x)
        loop = G * response(C, 1j * w)
        ends = np.array([w[-1], max(w[-1], 1.4 / C.Tf if C.Tf else 0)])  # the gain can still rise above the last frequency
        top = abs(G[-1]) * np.max(np.abs(response(PID(C.Kp, 0, C.Kd, C.Tf, C.kind, filter=C.filter), 1j * ends)) * (w[-1] / ends))
        loud, program_peak = noise(C)
        over = max(max(peak(loop), program_peak) / Ms, top / (1 - 1 / Ms))
        try:
            error = load_error(C, P)
        except np.linalg.LinAlgError:  # gains so far off that the numbers overflow
            return 1e6
        if not np.isfinite(error):  # unstable: go to where it is less so
            return 1e3 + np.log1p(max(0, np.max(ct.feedback(C.tf * P, 1).poles().real)))
        return np.log(error) + 300 * max(0, over - 1) + 300 * max(0, loud - 1)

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


def random_problem(seed, measure):
    rng = np.random.default_rng(seed)
    family = FAMILIES[seed % len(FAMILIES)]
    P = random_plant(rng, family)
    kind = str(rng.choice(["pi", "pidf", "pidf", "pidf"])) if measure == "Mn" else "pidf"
    Ms = float(rng.choice([1.2, 1.4, 1.7, 2.0]))
    sizes = np.abs(np.concatenate([P.poles(), P.zeros()]))
    middle = np.exp(np.mean(np.log(sizes[sizes > 1e-9 * sizes.max()])))
    most = float(10 ** rng.uniform(-1.3, 1.7) / abs(P(1j * middle)))
    program = None
    if measure == "noise":
        T = float(10 ** rng.uniform(-2.5, 0) / middle)
        program, P = Program(P, T), P * hold_delay(T)
    elif measure == "H2":
        most *= middle**0.5
    return rng, family, P, kind, Ms, most, program


def judge(C, P, Ms, measure, most, program) -> tuple[bool, float, float]:
    """Whether a design is stable, and its highest peak and noise over the limits."""
    checks = [check_loop(C, P, 1.0)]
    noise = C.Mn
    if measure == "noise":
        checks.append(check_loop(C, program.plant(1 / program.T), 1 / program.T))
        noise = noise_ratio(C, program, 1 / program.T)
    elif measure == "H2":
        noise = h2_norm(C, P, 1.0)
    return all(c.stable for c in checks), max(max(c.Ms, c.Mt) for c in checks) / Ms, noise / most


def compare(job) -> dict:
    warnings.simplefilter("ignore")
    seed, measure, filter = job
    rng, family, P, kind, Ms, most, program = random_problem(seed, measure)
    row = {"seed": seed, "family": family, "kind": kind, "Ms": Ms, measure: most, "T": program and program.T}
    limit = {"Mn": most} if measure == "Mn" else {"random": RandomNoise(most, program), "filter": filter}
    C = least_error(P, kind, Ms, **limit)
    row["returned"], row["ours"] = (C.kind, load_error(C, P)) if C else (None, np.inf)
    if C:
        row["stable"], row["peak"], row["noise"] = judge(C, P, Ms, measure, most, program)
    other = separate_search(P, kind, Ms, measure, most, filter, program, C, rng)
    stable, peak, noise = judge(other, P, Ms, measure, most, program)
    allowed = stable and peak < TOLERANCE and noise < TOLERANCE
    row["separate"] = load_error(other, P) if allowed else np.inf
    row.update(separate_stable=stable, separate_peak=peak, separate_noise=noise)
    if row["separate"] < 0.99 * row["ours"]:
        # Near the edge of what is possible, the load error depends so much on the limits that the tolerance
        # matters. So tune again, with the limits that the separate design reached.
        most *= max(1, noise)
        limit = {"Mn": most} if measure == "Mn" else {"random": RandomNoise(most, program), "filter": filter}
        again = least_error(P, kind, Ms * max(1, peak), **limit)
        row["ours_again"] = load_error(again, P) if again else np.inf
    return row


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--limit", choices=MEASURES, default="Mn", help="the measure of noise that is limited")
    parser.add_argument("--filter", choices=("derivative", "measurement"), default="derivative")
    parser.add_argument("--count", type=int, default=240)
    parser.add_argument("--first", type=int, default=7000)
    parser.add_argument("--jobs", type=int, default=4)
    parser.add_argument("--save")
    args = parser.parse_args()
    if args.limit == "H2":
        args.filter = "measurement"
    elif args.limit == "Mn" and args.filter == "measurement":
        parser.error("Mn can't limit a PIDF with the filter on the measurement")
    jobs = [(seed, args.limit, args.filter) for seed in range(args.first, args.first + args.count)]
    rows = []
    with Pool(args.jobs) as pool:
        for row in pool.imap(compare, jobs, chunksize=1):
            rows.append(row)
            if args.save:
                with open(args.save, "w") as file:
                    json.dump(rows, file, indent=1)

    ours = [r for r in rows if r["returned"]]
    print(f"{len(rows)} plants, a design for {len(ours)}")
    print(f"not stable: {sum(not r['stable'] for r in ours)}")
    print(f"highest peak over its limit: {max(r['peak'] for r in ours):.4f}")
    print(f"highest {args.limit} over its limit: {max(r['noise'] for r in ours):.4f}")
    print(f"only the separate search found a design: {sum(not r['returned'] and r['separate'] < np.inf for r in rows)}")
    print(f"only ours found one: {sum(r['separate'] == np.inf for r in ours)}")
    print(f"ours better by more than 1%: {sum(r['separate'] > 1.01 * r['ours'] for r in ours)}")
    worse = [r for r in ours if r["separate"] < 0.99 * r["ours"]]
    print(f"the separate search better by more than 1%: {len(worse)}")
    for r in worse:
        print(f"  seed {r['seed']}, {r['family']}, {r['kind']}, Ms {r['Ms']}: load error {r['separate'] / r['ours']:.3f} times ours, "
              f"{r['separate'] / r['ours_again']:.3f} times at the same limits")


if __name__ == "__main__":
    main()
