"""The least load error under a limit on the peaks of S and T."""
import warnings

import control as ct
import numpy as np
import pytest
from plants import PLANTS
from scipy.optimize import minimize

from rtcbook.tuning import PID, check_loop
from rtcbook.tuning.noise import Program, h2_norm, hold_delay, noise_ratio
from rtcbook.tuning.optimal import (RandomNoise, _integral_of_size, allowed_gains, least_error, least_noise, limits_gain,
                                    load_error)

S = ct.tf("s")


def delay(T, order=3):
    return ct.tf(*ct.pade(T, order))


# The project's plants, with a delay where nothing else limits the gain.
LIMITED = {name: (L if limits_gain(L, "pid", 1.4) else L * delay(0.0025 if name == "motor" else 0.1))
           for name, (L, _) in PLANTS.items()}


def peaks(C, P):
    """The peak of S or T, whichever is higher, on a grid of its own."""
    corners = np.abs(np.concatenate([P.poles(), P.zeros(), ct.feedback(C.tf * P, 1).poles()]))
    corners = corners[corners > 1e-9 * np.max(corners)]
    s = 1j * np.geomspace(1e-3 * np.min(corners), 1e3 * np.max(corners), 40_000)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        loop = C.tf(s) * P(s)
    return float(np.max(np.maximum(1, np.abs(loop)) / np.abs(1 + loop)))


# --- the load error -------------------------------------------------------

def simulated_load_error(C, P):
    """From a step response on a fine grid, with the state-space matrices."""
    num, den = (np.atleast_1d(c[0][0]) for c in ct.tfdata(P))
    closed = np.polyadd(np.polymul(den, [C.Tf, 1, 0]), np.polymul(num, [C.Kd + C.Kp * C.Tf, C.Kp + C.Ki * C.Tf, C.Ki]))
    poles = np.roots(closed)
    t = np.linspace(0, 25 / np.min(-poles.real), 400_001)
    e = ct.impulse_response(ct.tf2ss(ct.tf(np.polymul(num, [C.Tf, 1]), closed)), t).outputs
    return float(np.sum(np.abs(e[1:]) + np.abs(e[:-1])) / 2 * (t[1] - t[0]))


def test_load_error_of_a_published_design():
    """Garpinger (2015), TFRT-7645, prints an IAE of 2.14 for these gains."""
    assert load_error(PID(1.33, 0.63, 1.79, 0, "pid"), 1 / (S + 1)**4) == pytest.approx(2.14, abs=0.01)


def test_load_error_without_a_change_of_sign():
    assert load_error(PID(3.0, 2.0, 0, 0, "pi"), 1 / (S + 1)) == pytest.approx(0.5, rel=1e-9)


@pytest.mark.parametrize("n", [2, 3, 4])
def test_load_error_with_repeated_poles(n):
    """An integrator or PI chosen so that the closed loop is (s + 1)^n."""
    closed = np.poly(-np.ones(n))
    P = ct.tf([1], closed[:-1] if n == 2 else closed[:-2])
    C = PID(0, 1.0, 0, 0, "i") if n == 2 else PID(closed[-2], 1.0, 0, 0, "pi")
    if n > 2:
        P = ct.tf([1], np.append(closed[:-2], 0.0))
    poles = np.roots(np.polyadd(np.polymul(ct.tfdata(P)[1][0][0], [1, 0]), [C.Kp, C.Ki]))
    assert np.allclose(poles, -1, atol=1e-3)
    assert load_error(C, P) == pytest.approx(simulated_load_error(C, P), rel=1e-3)


def test_load_error_matches_a_simulation():
    for name, P in LIMITED.items():
        for wc in PLANTS[name][1]:
            for C in (PID(0.1 / abs(P(1j * wc)), 0.02 * wc / abs(P(1j * wc)), 0, 0, "pi"),
                      PID(0.2 / abs(P(1j * wc)), 0.1 * wc / abs(P(1j * wc)), 0.2 / wc / abs(P(1j * wc)), 0.3 / wc, "pidf")):
                if check_loop(C, P, wc).stable:
                    assert load_error(C, P) == pytest.approx(simulated_load_error(C, P), rel=1e-3), (name, wc, C)


@pytest.mark.parametrize("d", [0, 1e-6, 1e-3, 1e-2, 0.05, 0.2, 1.0])
def test_load_error_with_a_change_of_sign_and_nearly_equal_poles(d):
    """The error (1 - s)/((s + 1)^2 + d^2) changes sign once, or more often
    for a larger d. For d = 0 it is exp(-t) (2t - 1)."""
    found = _integral_of_size(np.array([-1.0, 1.0]), np.array([1.0, 2.0, 1.0 + d * d]))
    t = np.linspace(0, 40, 400_001)
    e = np.exp(-t) * (2 * (np.sin(d * t) / d if d else t) - np.cos(d * t))
    assert found == pytest.approx(np.sum(np.abs(e[1:]) + np.abs(e[:-1])) / 2 * (t[1] - t[0]), rel=1e-4)


def test_load_error_of_random_loops():
    """Against a simulation, for closed loops of up to six poles: real, light,
    repeated or nearly so, and zeros in both half planes."""
    rng = np.random.default_rng(40)
    for _ in range(300):
        poles = []
        while len(poles) < rng.integers(2, 6):
            w = 10 ** rng.uniform(-1, 1)
            if rng.random() < 0.5:
                zeta = 10 ** rng.uniform(-2, 0)
                poles += [w * complex(-zeta, np.sqrt(1 - zeta**2)), w * complex(-zeta, -np.sqrt(1 - zeta**2))]
            else:
                poles.append(-w)
            if rng.random() < 0.3:
                poles.append(poles[-1].real * (1 + rng.choice([0, 1e-6, 1e-3, 1e-2])))
        a = np.real(np.poly(poles))
        zeros = 10 ** rng.uniform(-1, 1, rng.integers(0, len(poles))) * rng.choice([-1, 1])
        b = np.atleast_1d(np.real(np.poly(zeros))) if len(zeros) else np.ones(1)
        t = np.linspace(0, 25 / np.min(-np.real(poles)), 400_001)
        e = ct.impulse_response(ct.tf2ss(ct.tf(b, a)), t).outputs
        simulated = np.sum(np.abs(e[1:]) + np.abs(e[:-1])) / 2 * (t[1] - t[0])
        assert _integral_of_size(b, a) == pytest.approx(simulated, rel=3e-3), (b, poles)


def test_load_error_of_two_slow_oscillations():
    """Too many periods to find every change of sign."""
    a = np.polymul([1, 2e-4, 1], [1, 2e-4 * 1.7, 1.7**2])
    t = np.linspace(0, 25 / 1e-4, 4_000_001)
    p = np.roots(a)
    r = 1 / np.array([np.prod([x - y for y in p if y != x]) for x in p])
    e = sum((r[k] * np.exp(p[k] * t)).real for k in range(4))
    assert _integral_of_size(np.ones(1), a) == pytest.approx(np.sum(np.abs(e)) * (t[1] - t[0]), rel=5e-3)


def test_load_error_of_a_slowly_decaying_oscillation():
    """500 periods, which only the geometric series makes quick."""
    P, C = 1 / (S**2 + 0.002 * S + 1), PID(0, 1e-4, 0, 0, "i")
    assert load_error(C, P) == pytest.approx(simulated_load_error(C, P), rel=1e-3)


def test_load_error_of_an_unstable_loop():
    assert load_error(PID(1.0, 10.0, 0, 0, "pi"), 1 / (S + 1)**3) == np.inf
    assert load_error(PID(1.0, 1.0, 0, 0, "pi"), -1 / (S + 1)) == np.inf


# --- the limit ------------------------------------------------------------

@pytest.mark.parametrize("Ms", [1.2, 1.4, 2.0])
def test_allowed_gains(Ms):
    """Inside the ranges the peaks are below the limit, outside above it."""
    w = np.geomspace(1e-3, 1e3, 4000)
    for P in (1 / (S + 1)**3, 1 / (S * (S + 1)), 1 / ((S + 1) * (S**2 + 0.2 * S + 1)), 1 / (S - 1) * delay(0.1)):
        G = P(1j * w) * (1 + 0.5 / (1j * w))
        ranges = allowed_gains(G, Ms)
        assert ranges[0][0] == 0 and ranges[-1][1] == np.inf
        for K in np.geomspace(1e-3, 1e3, 200):
            peak = np.max(np.maximum(1, np.abs(K * G)) / np.abs(1 + K * G))
            assert any(low < K < high for low, high in ranges) == (peak < Ms), (P, K)


@pytest.mark.parametrize("P, limits", [
    (1 / (S + 1), {"pi": False, "pid": False, "pidf": False}),
    (1 / (S * (S + 1)), {"pi": True, "pid": False, "pidf": False}),
    (1 / (S + 1)**3, {"pi": True, "pid": True, "pidf": True}),
    ((S + 2) / (S + 1), {"pi": False, "pid": False, "pidf": False}),
    ((2 - S) / (S + 1)**2, {"pi": True, "pid": True, "pidf": True}),
    (delay(0.1) / (S + 1), {"pi": True, "pid": True, "pidf": True}),
])
def test_which_plants_limit_the_gain(P, limits):
    assert {kind: limits_gain(P, kind, 1.4) for kind in limits} == limits


def test_a_slow_filter_makes_the_plant_limit_the_gain():
    """With the filter pole at half the crossover there is too little phase
    left for a high gain, so a design exists, and it is robust."""
    P = PLANTS["motor"][0]
    assert limits_gain(P, "pidf", 1.4, 0.5) and not limits_gain(P, "pidf", 1.4, 3.0)
    C = least_error(P, "pidf", 1.4, 0.5)
    assert C is not None and peaks(C, P) < 1.4 * 1.005


def test_nothing_hides_above_the_last_frequency():
    """An unfiltered PID on a first-order lag with a delay has a constant loop
    gain at high frequency. It must leave room for more delay. Garpinger's
    report prints kd = 0.0057."""
    C = least_error(delay(1.0, 6) / (0.02 * S + 1), "pid", 1.4)
    assert C.Kd == pytest.approx(0.00571, abs=2e-5)
    # And no crossover can be there: the gains here were 1e10 without that rule.
    assert least_error(1 / (S + 1)**3, "pid", 1.4).Kp < 10


# --- published optima -----------------------------------------------------

PUBLISHED = [  # Garpinger (2015), TFRT-7645: process, kind, limit, K, Ti, Td
    (delay(1, 6) / (0.02 * S + 1), "pi", 1.4, 0.16, 0.34, 0),
    (delay(1, 6) / (0.02 * S + 1), "pid", 1.2, 0.1, 0.38, 0.032),
    (delay(1, 6) / (S + 1), "pi", 1.6, 0.53, 1.05, 0),
    (delay(1, 6) / (S + 1), "pid", 1.4, 0.66, 0.96, 0.4),
    (delay(1, 6) / (0.5 * S + 1)**2, "pi", 1.8, 0.5, 1.1, 0),
    (delay(1, 6) / (0.5 * S + 1)**2, "pid", 1.6, 0.66, 1.04, 0.47),
    (1 / ((S + 1) * (0.2 * S + 1)**2), "pi", 1.2, 0.63, 0.98, 0),
    (1 / ((S + 1) * (0.2 * S + 1)**2), "pid", 1.8, 17.2, 0.21, 0.31),
    (1 / (S + 1)**8, "pi", 1.6, 0.37, 3.74, 0),
    (1 / (S + 1)**8, "pid", 1.4, 0.55, 3.71, 2.43),
    (1 / ((S + 1) * (0.5 * S + 1) * (0.25 * S + 1) * (0.125 * S + 1)), "pi", 1.8, 1.34, 1.37, 0),
    (1 / ((S + 1) * (0.5 * S + 1) * (0.25 * S + 1) * (0.125 * S + 1)), "pid", 1.6, 3.49, 0.85, 0.49),
    (delay(1, 6) / S, "pi", 1.2, 0.19, 19.4, 0),
    (delay(1, 6) / S, "pid", 1.8, 0.75, 2.56, 0.43),
    (delay(0.5, 6) / (S * (0.5 * S + 1)), "pi", 1.4, 0.33, 7.48, 0),
    (delay(0.5, 6) / (S * (0.5 * S + 1)), "pid", 1.2, 0.41, 9.69, 0.57),
    (delay(0.1, 6) / ((S + 1) * (0.9 * S + 1)), "pi", 1.6, 1.68, 1.44, 0),
    (delay(0.1, 6) / ((S + 1) * (0.9 * S + 1)), "pid", 1.4, 9.3, 0.8, 0.31),
    ((1 - 0.5 * S) / (S + 1)**3, "pi", 1.8, 0.78, 2.32, 0),
    ((1 - 0.5 * S) / (S + 1)**3, "pid", 1.6, 1.35, 2.02, 0.88),
    (1 / ((S + 1) * (0.09 * S**2 + 0.42 * S + 1)), "pi", 1.2, 0.42, 0.87, 0),
    (1 / ((S + 1) * (0.09 * S**2 + 0.42 * S + 1)), "pid", 1.8, 6.3, 0.34, 0.5),
]

@pytest.mark.parametrize("P, kind, Ms, K, Ti, Td", PUBLISHED)
def test_published_optima(P, kind, Ms, K, Ti, Td):
    """As little load error as the published optimum, whose gains are rounded
    to two or three digits, and no peak above the limit."""
    C = least_error(P, kind, Ms)
    assert C.kind == kind
    assert load_error(C, P) <= 1.035 * load_error(PID(K, K / Ti, K * Td, 0, kind), P)
    assert peaks(C, P) <= 1.005 * Ms


def test_example_in_the_thesis():
    """Garpinger (2009) prints kp = 1.33, ki = 0.63 and kd = 1.78 for this
    plant, and TFRT-7645 (2015) the same with kd = 1.79."""
    C = least_error(1 / (S + 1)**4, "pid", 1.4)
    assert (C.Kp, C.Ki) == (pytest.approx(1.33, abs=0.01), pytest.approx(0.63, abs=0.01))
    assert C.Kd == pytest.approx(1.785, abs=0.02)


# --- what every design promises -------------------------------------------

@pytest.mark.parametrize("name", LIMITED)
def test_designs_for_the_project_plants(name):
    """The peaks keep to the limit, a higher limit never costs load error, and
    neither does a derivative."""
    P = LIMITED[name]
    errors = {}
    for Ms in (1.4, 2.0):
        for kind in ("pi", "pid", "pidf"):
            C = least_error(P, kind, Ms)
            if C is None:
                assert (name, Ms) == ("unst", 1.4)
                continue
            assert np.max(ct.feedback(C.tf * P, 1).poles().real) < 0
            assert peaks(C, P) <= 1.005 * Ms, (kind, Ms)
            errors[kind, Ms] = load_error(C, P)
        if ("pi", Ms) in errors:
            assert errors["pidf", Ms] <= 1.002 * errors["pi", Ms] and errors["pid", Ms] <= 1.002 * errors["pi", Ms]
    for kind in ("pi", "pid", "pidf"):
        if (kind, 1.4) in errors:
            assert errors[kind, 2.0] <= 1.001 * errors[kind, 1.4], kind


def test_filter_pole_is_tied_to_the_highest_crossover():
    for name in ("lag4", "delay", "motor"):
        for ratio in (3.0, 8.0):
            C = least_error(LIMITED[name], "pidf", 1.4, ratio)
            wc = 1 / (ratio * C.Tf)
            assert check_loop(C, LIMITED[name], wc).crossovers[-1][0] == pytest.approx(wc, rel=1e-6)


def test_best_gain_inside_the_allowed_range():
    """On a lightly damped plant, the largest gain allowed isn't the best."""
    P = PLANTS["osc"][0]
    low, high = (least_error(P, "pi", Ms) for Ms in (1.4, 2.0))
    assert low.kind == high.kind == "i"  # any proportional gain makes it worse
    assert peaks(high, P) < 1.75
    assert load_error(high, P) < load_error(low, P)
    assert load_error(high, P) < load_error(PID(0, 1.05 * high.Ki, 0, 0, "i"), P)
    assert load_error(high, P) < load_error(PID(0, 0.95 * high.Ki, 0, 0, "i"), P)


def test_narrow_range_of_crossovers():
    """At a strict limit the PIDF's allowed crossovers are a narrow range. A
    coarse scan misses it, and then the PIDF comes out worse than the PI."""
    for P in (1 / (S + 1)**4, delay(1, 6) / (S + 1), delay(1, 6) / S):
        pi, pidf = (least_error(P, kind, 1.2) for kind in ("pi", "pidf"))
        assert pidf.kind == "pidf" and load_error(pidf, P) < 0.99 * load_error(pi, P)


@pytest.mark.parametrize("zeta", [1e-2, 1e-3])
def test_sharp_resonance_has_no_hidden_peak(zeta):
    P = 1 / ((S + 1) * (S**2 + 2 * zeta * S + 1))
    for kind in ("pi", "pid"):
        C = least_error(P, kind, 1.4)
        check = check_loop(C, P, 1.0)
        assert check.stable and max(check.Ms, check.Mt) <= 1.005 * 1.4


@pytest.mark.parametrize("Ms, pi_error, pidf_error", [(1.4, 3.779, 3.606), (1.8, 2.754, 2.749)])
def test_right_half_plane_zero(Ms, pi_error, pidf_error):
    """The closed loop's slowest poles nearly coincide here. The errors are
    from a separate search from random starts."""
    P = (1 - S) / (S + 1)
    pi, pidf = (least_error(P, kind, Ms) for kind in ("pi", "pidf"))
    assert load_error(pi, P) == pytest.approx(simulated_load_error(pi, P), rel=1e-3)
    assert load_error(pi, P) == pytest.approx(pi_error, rel=2e-3)
    assert pidf.kind == "pidf" and load_error(pidf, P) == pytest.approx(pidf_error, rel=2e-3)


@pytest.mark.parametrize("T, error", [(0.2, 1.694), (0.25, 2.276), (0.3, 3.055)])
def test_crossover_next_to_a_light_resonance(T, error):
    """A motor with a flexible shaft: the best crossovers are in a window 0.2%
    wide. The errors are from a separate search from random starts."""
    P = 1 / (S * (S + 1) * ((S / 10)**2 + 0.008 * S + 1)) * delay(T)
    C = least_error(P, "pidf", 1.4)
    assert load_error(C, P) < 1.005 * error and peaks(C, P) < 1.4 * 1.005


@pytest.mark.parametrize("P, kind", [
    (1 / (S * (S**2 + 1e-3 * S + 1)), "pi"),
    (1 / (S * (S**2 + 2e-4 * S + 1)), "pi"),
    (1 / ((S + 1) * (S**2 + 2e-4 * S + 1)), "pid"),
])
def test_very_sharp_resonance(P, kind):
    """The crossover is thousands of times below the plant's corner."""
    C = least_error(P, kind, 1.4)
    check = check_loop(C, P, 1.0)
    assert check.stable and max(check.Ms, check.Mt) <= 1.005 * 1.4


def test_very_strict_limit():
    P = 1 / (S + 1)**4
    assert load_error(least_error(P, "pidf", 1.02), P) < 0.95 * load_error(least_error(P, "pi", 1.02), P)


def test_gain_and_time_scale_do_not_matter():
    for kind in ("pi", "pid", "pidf"):
        C = least_error(LIMITED["lag4"], kind, 1.4)
        for gain, w in ((1e-6, 1e5), (1e6, 1e-5)):
            P = gain * 1 / (S / w + 1)**4
            D = least_error(P, kind, 1.4)
            assert (D.Kp * gain, D.Ki * gain / w, D.Kd * gain * w, D.Tf * w) == pytest.approx(
                (C.Kp, C.Ki, C.Kd, C.Tf), rel=0.01)  # the optimum is flat
            assert load_error(D, P) / gain * w == pytest.approx(load_error(C, LIMITED["lag4"]), rel=1e-5)


# --- a limit on the measurement noise ---------------------------------------

def test_noise_gain_of_a_controller():
    assert PID(2.0, 1.0, 0.5, 0.1, "pidf").Mn == 7.0
    assert PID(2.0, 1.0, 0, 0, "pi").Mn == 2.0
    assert PID(0, 1.0, 0, 0, "i").Mn == 0.0
    assert PID(2.0, 1.0, 0.5, 0, "pid").Mn == np.inf


@pytest.mark.parametrize("P, gains, Tf, error", [
    (1.507 * (3.42 * S + 1) * (1 - 0.816 * S)
     / ((577 * S + 1) * (18.1 * S + 1) * (0.273 * S + 1) * (104.6 * S**2 + 15 * S + 1)), (17.0778, 0.2372, 320.06), 4.7131, 4.83),
    (delay(5, 6) / (S * (S + 1) * (0.5 * S + 1) * (0.25 * S + 1) * (0.125 * S + 1)), (0.1177, 0.0063, 0.3961), 0.8353, 207.22),
])
def test_published_designs_with_a_noise_limit(P, gains, Tf, error):
    """Gp3 and Gp6 in table 3 of Šekara & Mataušek (2012), for Ms = 2. Their
    filter acts on all three parts, so the PIDF for it is found by division."""
    Kp, Ki, Kd = gains
    # (Kd s^2 + Kp s + Ki)/(s (Tf s + 1)) as a PIDF
    published = PID(Kp - Ki * Tf, Ki, Kd - Tf * (Kp - Ki * Tf), Tf, "pidf")
    assert published.Mn == pytest.approx(Kd / Tf)
    assert load_error(published, P) == pytest.approx(error, rel=2e-3)
    assert check_loop(published, P, 0.05).Ms == pytest.approx(2, abs=0.005)
    C = least_error(P, "pidf", 2.0, Mn=Kd / Tf)
    assert load_error(C, P) < load_error(published, P)
    assert C.Mn <= Kd / Tf * (1 + 1e-9) and peaks(C, P) <= 2.0 * 1.005


@pytest.mark.parametrize("Ms, factors", [(1.4, (1, 4)), (1.8, (0.25, 1))])
@pytest.mark.parametrize("name", LIMITED)
def test_designs_with_a_noise_limit(name, Ms, factors):
    """Both limits hold, a higher one never costs load error, and neither does
    a derivative. At the noise gain of the design with the filter at 3 times
    the crossover, the load error is no higher than that design's."""
    P, before = LIMITED[name], np.inf
    tied = least_error(P, "pidf", Ms)
    if tied is None:
        assert (name, Ms) == ("unst", 1.4)
        return
    for factor in factors:
        # The best design for a plant with a light resonance can be an integrator, whose noise gain is 0.
        Mn = factor * max(tied.Mn, 0.1 / abs(P(1j * PLANTS[name][1][0])))
        pi, C = (least_error(P, kind, Ms, Mn=Mn) for kind in ("pi", "pidf"))
        if C is None:
            assert name == "unst" and Mn < least_noise(P, "pidf", Ms)
            continue
        assert np.max(ct.feedback(C.tf * P, 1).poles().real) < 0
        assert C.Mn <= Mn * (1 + 1e-9) and peaks(C, P) <= Ms * 1.005
        error = load_error(C, P)
        assert error <= 1.002 * before
        if tied.Mn <= Mn:
            assert error <= 1.002 * load_error(tied, P)
        if pi:
            assert pi.Mn <= Mn * (1 + 1e-9) and error <= 1.002 * load_error(pi, P)
        before = error


@pytest.mark.parametrize("P, Ms, Mn, error", [
    # Unstable plants, whose allowed designs are in a small region. Td is 0.12, 0.015 and 0.007 times Ti.
    (delay(0.1) / ((S / 1.74561 - 1) * (S / 1.05451 + 1)), 1.7, 2928, 2.188),
    (delay(0.1) / ((S / 0.41772 - 1) * (S / 9.50427 + 1)), 1.4, 8.196, 0.7024),
    (delay(0.1) / ((S / 0.92094 - 1) * (S / 7.84693 + 1)), 1.4, 2356, 5.038),
    # A flexible shaft under a strict limit. The filter time is 12 times Td.
    (1 / (S * (S / 0.394489 + 1) * (S**2 / 1.741725 + 0.0681039 * S + 1)), 1.2, 20.73, 417.3),
    # Two integrators and five lags. The limit is so high that Td/Tf may be in the thousands.
    (1 / (S**2 * (S / 9.706 + 1) * (S / 2.29096 + 1) * (S / 0.398102 + 1) * (S / 0.370698 + 1) * (S / 0.146266 + 1)),
     1.2, 1299, 1.18e7),
    # A flexible shaft with a delay under a generous limit. With Td/Tf of 4 or more, every start leads to a worse design.
    (delay(0.112575) / (S * (S / 2.267301 + 1) * (S**2 / 43.96017 + 0.0165754 * S + 1)), 1.4, 1178, 3.302),
])
def test_designs_that_are_hard_to_find(P, Ms, Mn, error):
    """The load errors are from a separate search from random starts."""
    C = least_error(P, "pidf", Ms, Mn=Mn)
    assert C.Mn <= Mn * (1 + 1e-9) and peaks(C, P) <= 1.005 * Ms
    assert load_error(C, P) < 1.01 * error


def test_noise_limit_places_the_filter_better():
    """At the noise gain of the design with the filter at 3 times the
    crossover, the motor's load error is more than a third lower."""
    P = LIMITED["motor"]
    tied = least_error(P, "pidf", 1.4)
    C = least_error(P, "pidf", 1.4, Mn=tied.Mn)
    assert load_error(C, P) < 0.65 * load_error(tied, P)


@pytest.mark.parametrize("Mn", [1e-5, 1e-2, 14.1, 1e3, 1e6])
def test_noise_limit_on_a_plant_without_one_of_its_own(Mn):
    """The motor without any delay. The crossover is at 0.005 rad/s for the
    lowest limit and at 10^4 rad/s for the highest, far from the motor's pole
    at 0.5 rad/s."""
    P = PLANTS["motor"][0]
    assert limits_gain(P, "pidf", 1.4, Mn=Mn) and not limits_gain(P, "pidf", 1.4)
    pi, C = (least_error(P, kind, 1.4, Mn=Mn) for kind in ("pi", "pidf"))
    assert C.Mn == pytest.approx(Mn, rel=1e-6)  # all of it is used
    assert peaks(C, P) <= 1.4 * 1.005 and load_error(C, P) <= 1.001 * load_error(pi, P)
    if Mn >= 1e3:  # So fast, the motor is a double integrator k/s^2. A separate search from random starts gave 82.34.
        k = 0.06 * 0.0698 / 1.1e-5
        assert load_error(C, P) == pytest.approx(82.34 / np.sqrt(k) / Mn**1.5, rel=0.01)


def test_plants_without_a_best_integral_gain():
    """With as many zeros as poles the noise limit doesn't bound Ki."""
    assert not limits_gain((S + 2) / (S + 1), "pidf", 1.4, Mn=1.0)
    assert limits_gain(1 / (S + 1), "pi", 1.4, Mn=1.0)


def test_lowest_noise_gain_of_an_unstable_plant():
    P = delay(0.1, 4) / (S - 1)
    for kind in ("pi", "pidf"):
        lowest = least_noise(P, kind, 1.7)
        assert 2.0 < lowest < 3.0
        assert least_error(P, kind, 1.7, Mn=0.98 * lowest) is None
        C = least_error(P, kind, 1.7, Mn=1.02 * lowest)
        assert C.Mn <= 1.02 * lowest and peaks(C, P) <= 1.7 * 1.005
    assert least_noise(LIMITED["lag4"], "pi", 1.4) == 0.0
    assert least_noise(-LIMITED["lag4"], "pi", 1.4) == np.inf


def test_lowest_noise_gain_near_the_edge_of_what_is_possible():
    """The search for it once ran off to times of 10^19, where rounding makes an
    unstable loop look stable, and returned 0."""
    P = delay(0.02) / (S * (S - 1) * (S / 50 + 1))
    lowest = least_noise(P, "pidf", 1.22)
    assert 5 < lowest < np.inf
    C = least_error(P, "pidf", 1.22, Mn=1.02 * lowest)
    assert C.Mn <= 1.02 * lowest and peaks(C, P) <= 1.22 * 1.005


def test_region_that_the_scan_misses():
    """Just above the lowest noise gain of an unstable plant."""
    P = delay(0.1, 4) / (S - 1)
    C = least_error(P, "pidf", 1.4, Mn=4.22)
    assert C.Mn <= 4.22 * (1 + 1e-9) and peaks(C, P) <= 1.4 * 1.005


@pytest.mark.parametrize("Mn", [1e-5, 1e-9])
def test_crossover_far_below_the_plants_pole(Mn):
    """It is at about Mn, and the pole at 100 rad/s."""
    P = 1 / (S * (0.01 * S + 1))
    for kind in ("pi", "pidf"):
        C = least_error(P, kind, 1.4, Mn=Mn)
        check = check_loop(C, P, Mn)
        assert check.stable and max(check.Ms, check.Mt) <= 1.4 * 1.005 and C.Mn <= Mn * (1 + 1e-9)


def test_gain_and_time_scale_do_not_matter_with_a_noise_limit():
    C = least_error(LIMITED["lag4"], "pidf", 1.4, Mn=5.0)
    for gain, w in ((1e-6, 1e5), (1e6, 1e-5)):
        P = gain * 1 / (S / w + 1)**4
        D = least_error(P, "pidf", 1.4, Mn=5.0 / gain)
        assert (D.Kp * gain, D.Ki * gain / w, D.Kd * gain * w, D.Tf * w) == pytest.approx(
            (C.Kp, C.Ki, C.Kd, C.Tf), rel=0.02)
        assert load_error(D, P) / gain * w == pytest.approx(load_error(C, LIMITED["lag4"]), rel=1e-4)


@pytest.mark.parametrize("zeta", [0.05, 1e-3])
@pytest.mark.parametrize("Mn", [0.1, 1.0, 100.0])
def test_light_resonance_with_a_noise_limit(zeta, Mn):
    P = 1 / ((S + 1) * (S**2 + 2 * zeta * S + 1))
    pi, C = (least_error(P, kind, 1.4, Mn=Mn) for kind in ("pi", "pidf"))
    check = check_loop(C, P, 1.0)
    assert check.stable and max(check.Ms, check.Mt) <= 1.005 * 1.4 and C.Mn <= Mn * (1 + 1e-9)
    assert load_error(C, P) <= 1.002 * load_error(pi, P)


# --- with a limit on random noise -----------------------------------------

@pytest.mark.parametrize("Ti, Td, Tf, K", [(2.32, 1.36, 0.50, 0.84), (2.39, 1.43, 0.78, 0.72), (2.59, 1.75, 1.50, 0.59)])
def test_published_designs_with_a_limit_on_the_norm(Ti, Td, Tf, K):
    """PID1 to PID3 in table 1 of Garpinger (2015), paper IV, for the limit 1.4."""
    P, published = PLANTS["lag4"][0], PID(K, K / Ti, K * Td, Tf, "pidf", filter="measurement")
    norm = h2_norm(published, P, 0.5)
    C = least_error(P, "pidf", 1.4, random=RandomNoise(norm), filter="measurement")
    assert C.filter == "measurement" and h2_norm(C, P, 0.5) == pytest.approx(norm, rel=1e-4)
    assert peaks(C, P) <= 1.4 * 1.005
    assert 0.95 * load_error(published, P) < load_error(C, P) < 0.99 * load_error(published, P)


@pytest.mark.parametrize("filter", ["derivative", "measurement"])
@pytest.mark.parametrize("name", PLANTS)
def test_designs_with_a_limit_on_random_noise(name, filter):
    """Both limits hold, a higher one never costs load error, and neither does
    a derivative. The sample rate is 40 times the plant's lower test crossover."""
    L, (wc, _) = PLANTS[name]
    T = 2 * np.pi / (40 * wc)
    P, program, before = L * hold_delay(T), Program(L, T), np.inf
    tied = least_error(P, "pidf", 1.6)
    most = max(noise_ratio(tied, program, wc), 0.1 / abs(L(1j * wc)))
    for limit in (RandomNoise(0.4 * most, program), RandomNoise(most, program)):
        pi, C = least_error(P, "pi", 1.6, random=limit), least_error(P, "pidf", 1.6, random=limit, filter=filter)
        if C is None:
            assert name == "unst" and limit.most < least_noise(P, "pidf", 1.6, random=limit, filter=filter)
            continue
        assert np.max(ct.feedback(C.tf * P, 1).poles().real) < 0 and peaks(C, P) <= 1.6 * 1.005
        assert noise_ratio(C, program, wc) <= limit.most * 1.001
        check = check_loop(C, program.plant(1 / T), 1 / T)
        assert check.stable and max(check.Ms, check.Mt) <= 1.6 * 1.005
        error = load_error(C, P)
        assert error <= 1.002 * before
        if pi:
            assert noise_ratio(pi, program, wc) <= limit.most * 1.001 and error <= 1.002 * load_error(pi, P)
        before = error
    check = check_loop(tied, program.plant(1 / T), 1 / T)
    if filter == "derivative" and max(check.Ms, check.Mt) <= 1.6:
        assert before <= 1.002 * load_error(tied, P)


def test_limit_on_random_noise_that_does_not_matter():
    """The best design has a slow filter, which the starts with fast ones must
    not crowd out."""
    L, T = 1 / (S * (S + 1.1) * (S**2 + 0.36 * S + 11.7)), 0.38
    P, program = L * hold_delay(T), Program(L, T)
    C = least_error(P, "pidf", 1.2, random=RandomNoise(1e3, program))
    assert noise_ratio(C, program, 1.0) < 500
    assert load_error(C, P) <= 1.002 * load_error(least_error(P, "pidf", 1.2, Mn=1e3), P)


def test_best_design_without_a_derivative_part():
    """A PI with a filtered measurement is best here, and the derivative gain
    must not shrink until the analysis of the loop overflows."""
    L, T = ct.tf([1, 0.325, 1.283], [1, 0.315, 87.8]) / ((S + 1.84) * (S + 0.204)) * ct.tf(*ct.pade(0.72, 3)), 0.11
    P, program = L * hold_delay(T), Program(L, T)
    C = least_error(P, "pidf", 1.4, random=RandomNoise(1e3, program), filter="measurement")
    assert C.kind == "pidf" and C.Kd >= 0.99e-6 * C.Tf * C.Kp
    check = check_loop(C, program.plant(1 / T), 1 / T)
    assert check.stable and max(check.Ms, check.Mt) <= 1.4 * 1.005


@pytest.mark.parametrize("zeta, w0, pole, strict, loose", [(0.0464, 2.3, 0.542, 0.25, 10.0), (0.05, 3.4, 1.1, 1.0, 5.0)])
def test_slow_filter_beside_a_light_resonance(zeta, w0, pole, strict, loose):
    """The best filter on the measurement is about as slow as the resonance. A
    search that misses it finds a worse design for the looser limit."""
    L, T = 1 / (S * (S + pole) * (S**2 + 2 * zeta * w0 * S + w0**2)), 0.005
    P, program = L * hold_delay(T), Program(L, T)
    errors = []
    for most in (strict, loose):
        C = least_error(P, "pidf", 1.2, random=RandomNoise(most, program), filter="measurement")
        assert 1 < C.Tf * w0 < 3
        errors.append(load_error(C, P))
    assert errors[1] <= 1.001 * errors[0]


@pytest.mark.parametrize("P, norms", [(PLANTS["motor"][0], (1e-3, 1.0, 1e6)), ((S + 2) / (S + 1), (1e-3, 1.0, 1e3))])
def test_limit_on_the_norm_is_enough_for_any_plant(P, norms):
    """The motor without a delay, and a plant with as many zeros as poles."""
    for norm in norms:
        limit = RandomNoise(norm)
        assert limits_gain(P, "pidf", 1.4, random=limit) and not limits_gain(P, "pidf", 1.4)
        C = least_error(P, "pidf", 1.4, random=limit, filter="measurement")
        wc = max(w for w, _ in check_loop(C, P, 1.0).crossovers)
        check = check_loop(C, P, wc)
        assert check.stable and max(check.Ms, check.Mt) <= 1.4 * 1.005
        assert h2_norm(C, P, wc) == pytest.approx(norm, rel=1e-3)


def test_load_error_of_a_double_integrator_follows_the_norm():
    """By dimensional analysis it is proportional to the norm to the power -6/5."""
    P = 1 / S**2
    errors = [load_error(least_error(P, "pidf", 1.4, random=RandomNoise(norm), filter="measurement"), P) for norm in (1.0, 1e3)]
    assert errors[0] / errors[1] == pytest.approx(1e3**1.2, rel=5e-3)


@pytest.mark.parametrize("filter", ["derivative", "measurement"])
def test_lowest_random_noise_of_an_unstable_plant(filter):
    """There is a design just above it, and none below."""
    L, T = 1 / (S - 1), 0.1
    P, program = L * hold_delay(T), Program(L, T)
    lowest = least_noise(P, "pidf", 1.5, random=RandomNoise(1.0, program), filter=filter)
    assert 1.0 < lowest < 4.0
    assert least_error(P, "pidf", 1.5, random=RandomNoise(0.98 * lowest, program), filter=filter) is None
    C = least_error(P, "pidf", 1.5, random=RandomNoise(1.02 * lowest, program), filter=filter)
    assert noise_ratio(C, program, 1.0) <= 1.021 * lowest and peaks(C, P) <= 1.5 * 1.005
    if filter == "measurement":
        norm = least_noise(P, "pidf", 1.5, random=RandomNoise(1.0), filter=filter)
        C = least_error(P, "pidf", 1.5, random=RandomNoise(1.02 * norm), filter=filter)
        assert 0.95 * norm < h2_norm(C, P, 1.0) <= 1.021 * norm


def test_gain_and_time_scale_do_not_matter_with_a_limit_on_random_noise():
    def design(gain, w, norm):
        L, T = gain / (S / w + 1)**4, 0.1 / w
        limit = RandomNoise(1.6 / gain * np.sqrt(w)) if norm else RandomNoise(0.5 / gain, Program(L, T))
        C = least_error(L if norm else L * hold_delay(T), "pidf", 1.4, random=limit, filter="measurement")
        return C.Kp * gain, C.Ki * gain / w, C.Kd * gain * w, C.Tf * w

    for norm, scale in ((True, (1e-6, 1e5)), (False, (1e6, 1e-5))):
        assert design(*scale, norm) == pytest.approx(design(1, 1, norm), rel=0.02)


def test_limits_that_leave_a_simpler_type():
    """Where the noise must be very low the derivative isn't worth its noise."""
    P = PLANTS["osc"][0]
    C = least_error(P, "pidf", 1.4, random=RandomNoise(0.02), filter="measurement")
    assert C.kind in ("i", "pidf") and h2_norm(C, P, 1.0) <= 0.02 * 1.001
    assert least_error(P, "pi", 1.4, random=RandomNoise(0.02)).kind == "i"  # a PI has an infinite norm
    with pytest.raises(ValueError, match="needs a limit on the random noise"):
        least_error(P, "pidf", 1.4, filter="measurement")


# --- an independent search ------------------------------------------------

@pytest.mark.parametrize("name, kind", [("lag4", "pid"), ("nmp2", "pid"), ("osc", "pid"), ("intdelay", "pid"),
                                        ("lag3", "pidf"), ("delay", "pidf"), ("motor", "pidf")])
def test_random_starts_find_nothing_better(name, kind):
    """All the gains are free here, and breaking the limit costs a penalty."""
    P, Ms = LIMITED[name], 1.5
    ours = least_error(P, kind, Ms)
    scale = np.abs(np.concatenate([P.poles(), P.zeros()]))
    scale = scale[scale > 1e-9 * np.max(scale)]
    w = np.geomspace(1e-3 * np.min(scale), 1e3 * np.max(scale), 1500)
    G = P(1j * w)

    def controller(x):
        gains = np.exp(np.clip(x, -40, 40))
        if kind == "pid":
            return PID(*gains, 0, "pid")
        wc, Ti, Td = gains
        Tf = 1 / (3 * wc)
        K = 1 / abs(P(1j * wc) * (1 + 1 / (1j * wc * Ti) + 1j * wc * Td / (1 + 1j * wc * Tf)))
        return PID(K, K / Ti, K * Td, Tf, "pidf")

    def cost(x):
        C = controller(x)
        loop = G * (C.Kp + C.Ki / (1j * w) + 1j * w * C.Kd / (1 + 1j * w * C.Tf))
        top = abs(G[-1]) * (C.Kp + C.Ki / w[-1] + C.Kd * w[-1] / abs(1 + 1j * w[-1] * C.Tf))
        over = max(np.max(np.maximum(1, np.abs(loop)) / np.abs(1 + loop)) / Ms, top / (1 - 1 / Ms))
        if kind == "pidf":
            over = max(over, np.max(np.abs(loop[w > 1.001 / (3 * C.Tf)]), initial=0))
        error = load_error(C, P)
        return 1e30 if not np.isfinite(error) else np.log(error) + 1e3 * max(0.0, over - 1)

    rng = np.random.default_rng(1083)
    start = np.log([ours.Kp, ours.Ki, ours.Kd] if kind == "pid" else
                   [1 / (3 * ours.Tf), ours.Kp / ours.Ki, ours.Kd / ours.Kp])
    results = []
    for _ in range(8):
        x = start + rng.normal(0, 1.0, 3)
        for step in (0.5, 0.1):
            found = minimize(cost, x, method="Nelder-Mead", options={
                "initial_simplex": np.vstack([x, x + step * np.eye(3)]), "xatol": 1e-4, "fatol": 1e-6, "maxiter": 500})
            x = found.x
        results.append(found.fun)
    best = np.exp(min(results))
    assert best >= 0.99 * load_error(ours, P)
    assert best <= 1.05 * load_error(ours, P)  # so the comparison means something


@pytest.mark.parametrize("name, Mn", [("lag4", 1.0), ("motor", 14.1), ("intdelay", 4.2)])
def test_random_starts_find_nothing_better_with_a_noise_limit(name, Mn):
    """All four gains are free, and breaking a limit costs a penalty."""
    P, Ms = LIMITED[name], 1.4
    ours = load_error(least_error(P, "pidf", Ms, Mn=Mn), P)
    scale = np.abs(np.concatenate([P.poles(), P.zeros()]))
    scale = scale[scale > 1e-9 * np.max(scale)]
    w = np.geomspace(1e-3 * np.min(scale), 1e3 * np.max(scale), 1500)
    G = P(1j * w)

    def controller(x):
        K, Ti, Td, Tf = np.exp(np.clip(x, -40, 40))
        return PID(K, K / Ti, K * Td, Tf, "pidf")

    def cost(x):
        C = controller(x)
        loop = G * (C.Kp + C.Ki / (1j * w) + 1j * w * C.Kd / (1 + 1j * w * C.Tf))
        over = np.max(np.maximum(1, np.abs(loop)) / np.abs(1 + loop)) / Ms
        error = load_error(C, P)
        return 1e30 if not np.isfinite(error) else np.log(error) + 300 * (max(0.0, over - 1) + max(0.0, C.Mn / Mn - 1))

    rng = np.random.default_rng(1083)
    wc = {"lag4": 0.4, "motor": 40.0, "intdelay": 2.5}[name]  # about where a robust loop crosses over
    results = []
    for _ in range(8):
        Td = 10 ** rng.uniform(-0.5, 0.5) / wc
        Tf = Td / 10 ** rng.uniform(-0.3, 1)
        K = min(0.5 / abs(P(1j * wc)), Mn / (1 + Td / Tf))
        x = np.log([K, 10 ** rng.uniform(0.3, 1.2) / wc, Td, Tf])
        for step in (0.5, 0.2, 0.05, 0.02):
            x = minimize(cost, x, method="Nelder-Mead", options={
                "initial_simplex": np.vstack([x, x + step * np.eye(4)]), "xatol": 1e-5, "fatol": 1e-7, "maxiter": 500}).x
        results.append(cost(x))
    best = np.exp(min(results))
    assert 0.99 * ours <= best <= 1.05 * ours


@pytest.mark.parametrize("name, T, most, filter", [
    ("motor", 5e-3, 6.0, "derivative"), ("motor", 5e-3, 6.0, "measurement"), ("intdelay", 0.02, 1.0, "measurement"),
    ("lag4", None, 1.6, "measurement")])
def test_random_starts_find_nothing_better_with_a_limit_on_random_noise(name, T, most, filter):
    """All four gains are free, and breaking a limit costs a penalty. The noise
    comes from the transfer functions in z, or from a sum over a grid."""
    L, Ms = PLANTS[name][0], 1.4
    P = L * hold_delay(T) if T else L
    limit = RandomNoise(most, Program(L, T) if T else None)
    ours = load_error(least_error(P, "pidf", Ms, random=limit, filter=filter), P)
    scale = np.abs(np.concatenate([P.poles(), P.zeros()]))
    scale = scale[scale > 1e-9 * np.max(scale)]
    w = np.geomspace(1e-3 * np.min(scale), 1e3 * np.max(scale), 1500)
    G = P(1j * w)
    if T:
        f = np.union1d(np.geomspace(1e-4, 1, 400), np.linspace(0, 1, 400))[1:-1] * np.pi / T
        s, H = 2j / T * np.tan(f * T / 2), ct.sample_system(L, T, "zoh")(np.exp(1j * f * T))
        width = np.pi / T
    else:
        f, width = w, np.pi
        s, H = 1j * w, G

    def response(C, s):
        if filter == "measurement":
            return (C.Kp + C.Ki / s + C.Kd * s) / (1 + s * C.Tf + (s * C.Tf)**2 / 2)
        return C.Kp + C.Ki / s + C.Kd * s / (1 + s * C.Tf)

    def controller(x):
        K, Ti, Td, Tf = np.exp(np.clip(x, -40, 40))
        return PID(K, K / Ti, K * Td, Tf, "pidf", filter=filter)

    def cost(x):
        C = controller(x)
        loop = G * response(C, 1j * w)
        c = response(C, s)
        over = max(np.max(np.maximum(1, np.abs(g)) / np.abs(1 + g)) for g in (loop, c * H)) / Ms
        noise = np.sqrt(np.trapezoid(np.abs(c / (1 + c * H))**2, f) / width)
        error = load_error(C, P)
        return 1e30 if not np.isfinite(error) else np.log(error) + 300 * (max(0.0, over - 1) + max(0.0, noise / most - 1))

    rng = np.random.default_rng(1083)
    wc = {"lag4": 0.4, "motor": 25.0, "intdelay": 1.0}[name]  # about where a robust loop crosses over
    results = []
    for _ in range(8):
        Td = 10 ** rng.uniform(-0.5, 0.5) / wc
        x = np.log([0.3 / abs(P(1j * wc)), 10 ** rng.uniform(0.3, 1.2) / wc, Td, Td / 10 ** rng.uniform(0, 1)])
        for step in (0.5, 0.2, 0.05, 0.02):
            x = minimize(cost, x, method="Nelder-Mead", options={
                "initial_simplex": np.vstack([x, x + step * np.eye(4)]), "xatol": 1e-5, "fatol": 1e-7, "maxiter": 500}).x
        results.append(cost(x))
    best = np.exp(min(results))
    assert 0.99 * ours <= best <= 1.05 * ours
