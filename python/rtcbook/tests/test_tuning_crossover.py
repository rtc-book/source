"""The least load error at a given crossover."""
import warnings

import control as ct
import numpy as np
import pytest
from plants import CASES, PLANTS

from rtcbook.tuning import PID, check_loop, least_error, least_error_at, load_error, pidtune
from rtcbook.tuning.crossover import least_peak_at, most_margin_at
from rtcbook.tuning.noise import Program, hold_delay
from rtcbook.tuning.optimal import limits_gain

S = ct.tf("s")
MOTOR = PLANTS["motor"][0]


def highest(check):
    return max(w for w, _ in check.crossovers)


def octave_up(C, P, wc):
    """The highest loop gain from an octave above the crossover."""
    corners = np.concatenate([P.poles(), P.zeros()])
    w = [np.geomspace(2 * wc, 1e3 * max(wc, *np.abs(corners)), 4000)]
    w += [p.imag + np.linspace(-5, 5, 400) * abs(p.real) for p in corners if p.imag > 0]
    w = np.concatenate(w)
    return np.max(np.abs((C.tf * P)(1j * w[w >= 2 * wc])))


def keeps(C, P, wc, Ms, pm=None, program=None):
    """Whether a design does what was asked, by the analysis of the loop."""
    check = check_loop(C, P, wc)
    peaks = [check] + ([check_loop(C, program.plant(wc), wc)] if program else [])
    return (all(c.stable and max(c.Ms, c.Mt) < 1.0025 * Ms for c in peaks)
            and highest(check) == pytest.approx(wc, rel=1e-6)
            and octave_up(C, P, wc) < 0.702
            and (pm is None or all(abs(margin) > pm - 1e-3 for _, margin in check.crossovers)))


# --- published designs ----------------------------------------------------

# Karimi, Kunze & Longchamp (2007), tables 1 and 2: Kp, Ki, Kd (Tf is 0.1 s) and the load error. The first design
# in each table is that of Panagopoulos et al.
G1 = ct.tf([1], np.poly([-1] * 3)) * ct.tf(*ct.pade(5, 8))
G2 = (1 - 2 * S) / (S + 1) ** 3


@pytest.mark.parametrize("P, gains, published, ours", [
    (G1, (0.555, 0.173, 0.966), 9.10, 8.119),
    (G1, (0.241, 0.127, 0.678), 12.20, 8.649),
    (G1, (0.608, 0.139, 1.039), 7.54, 7.479),
    (G1, (0.263, 0.106, 0.640), 11.38, 9.928),
    (G2, (0.542, 0.262, 0.428), 6.11, 5.964),
    (G2, (0.247, 0.196, 0.278), 8.23, 6.689),
    (G2, (0.541, 0.208, 0.428), 6.10, 6.069),
])
def test_published_designs(P, gains, published, ours):
    theirs = PID(*gains, 0.1, "pidf")
    assert load_error(theirs, P) == pytest.approx(published, rel=0.01)
    check = check_loop(theirs, P, 0.2)
    wc, Ms = highest(check), max(check.Ms, check.Mt)
    C = least_error_at(P, "pidf", wc, Ms, filter_ratio=10 / wc)
    assert C.Tf == pytest.approx(0.1)
    assert keeps(C, P, wc, Ms)
    assert load_error(C, P) < load_error(theirs, P)
    assert load_error(C, P) == pytest.approx(ours, rel=2e-3)


# --- against the other designs --------------------------------------------

@pytest.mark.parametrize("name", [name for name, (P, _) in PLANTS.items() if limits_gain(P, "pidf", 1.4)])
def test_same_design_as_the_search_for_the_crossover(name):
    P = PLANTS[name][0]
    C = least_error(P, "pidf", 1.4)
    check = check_loop(C, P, 1.0)
    D = least_error_at(P, "pidf", highest(check), max(check.Ms, check.Mt) * (1 + 1e-6))
    assert load_error(D, P) == pytest.approx(load_error(C, P), rel=2e-3)


@pytest.mark.parametrize("kind", ["PI", "PIDF"])
def test_never_more_load_error_than_the_equations(kind):
    compared = 0
    for name, P, wc in CASES:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            try:
                C = pidtune(P, kind, wc)
            except ValueError:
                continue
        if highest(C.check) > wc * (1 + 1e-6) or octave_up(C, P, wc) > 0.7:
            continue
        # A PI has one free parameter. With exact limits, only a single design may be left.
        Ms, pm = max(C.Ms, C.Mt) * 1.001, C.phase_margin - 0.05
        D = least_error_at(P, kind.lower(), wc, Ms, pm)
        assert keeps(D, P, wc, Ms, pm), (name, wc)
        assert load_error(D, P) < 1.0015 * C.iae, (name, wc)
        compared += 1
    assert compared > 12


@pytest.mark.parametrize("name, wc, kind, Ms, pm", [
    ("lag4", 0.45, "pidf", 2.0, None), ("dtl", 0.5, "pid", 1.8, 55.0), ("reson", 3.0, "pidf", 1.6, None),
    ("unst", 4.0, "pidf", 1.6, 50.0), ("nmp", 0.3, "pi", 2.0, 60.0), ("intdelay", 3.0, "pidf", 1.6, 45.0),
])
def test_a_fine_grid_has_nothing_better(name, wc, kind, Ms, pm):
    """Every pair of times from a grid, judged without the search's code."""
    P = PLANTS[name][0]
    C = least_error_at(P, kind, wc, Ms, pm)
    assert keeps(C, P, wc, Ms, pm)
    Tf = 1 / (3 * wc) if kind == "pidf" else 0.0
    w = np.union1d(np.geomspace(1e-3 * wc, 1e3 * wc, 1200), [wc])
    G, at, best = P(1j * w), np.searchsorted(w, wc), np.inf
    for Ti in np.geomspace(0.02, 100, 90) / wc:
        for Td in [0.0] if kind == "pi" else np.geomspace(0.02, 20, 80) / wc:
            loop = G * (1 + 1 / (1j * w * Ti) + 1j * w * Td / (1 + 1j * w * Tf))
            K = 1 / abs(loop[at])
            loop *= K
            size, distance = np.abs(loop), np.abs(1 + loop)
            if (K / Ti <= 1 / best or np.max(np.maximum(1, size) / distance) > Ms or np.any(size[at + 1:] >= 1)
                    or np.any(size[w > 2 * wc] > 0.7) or size[-1] > 1 - 1 / Ms):
                continue
            near = np.append(np.flatnonzero((size[:at - 1] >= 1) != (size[1:at] >= 1)), at)
            if pm and np.min(distance[near]) < 2 * np.sin(np.radians(pm) / 2):
                continue
            best = min(best, load_error(PID(K, K / Ti, K * Td, Tf if Td else 0.0, kind), P))
    assert load_error(C, P) < 1.0005 * best < 1.1 * load_error(C, P)


# --- what a design promises -----------------------------------------------

@pytest.mark.parametrize("name, P, wc", CASES)
def test_designs_keep_to_what_was_asked(name, P, wc):
    for kind, T, pm in (("pidf", None, None), ("pidf", 0.1 / wc, 50.0), ("pi", None, 50.0)):
        program = Program(P, T) if T else None
        plant = P * hold_delay(T) if T else P
        lowest = least_peak_at(plant, kind, wc, program=program)
        C = least_error_at(plant, kind, wc, 1.7, pm, program=program)
        if C is None:
            assert lowest > 1.7 or pm
        else:
            assert lowest < 1.0025 * 1.7
            assert min(C.Kp, C.Ki, C.Kd) >= 0
            assert keeps(C, plant, wc, 1.7, pm, program), (kind, T, pm)


@pytest.mark.parametrize("name, wc", [("motor", 50.0), ("lag4", 0.5), ("unst", 5.0), ("dtl", 0.6), ("reson", 3.0)])
def test_limits_just_inside_what_is_possible(name, wc):
    P = PLANTS[name][0]
    Ms = 1.002 * least_peak_at(P, "pidf", wc)
    pm = np.degrees(2 * np.arcsin(1 / (2 * Ms)))  # the margin that the peaks guarantee
    C = least_error_at(P, "pidf", wc, Ms, pm)
    assert C is not None and keeps(C, P, wc, Ms, pm)
    assert least_error_at(P, "pidf", wc, 0.99 * Ms) is None


@pytest.mark.parametrize("P, kind, wc, Ms, error", [
    (1 / (S + 1) ** 3, "pid", 5.0, 2.0, 2.48),
    (1 / (S + 1) ** 3, "pid", 6.8, 2.7, 0.127),
    (1 / (S**2 * (0.1 * S + 1)), "pid", 6.0, 1.4, 0.578),
    (1 / (S**2 * (0.1 * S + 1)), "pidf", 6.0, 2.0, 2.22),
    # Here unstable loops with low peaks are next to the stable ones.
    (1 / (S**2 * (0.1 * S + 1)), "pid", 7.638, 1.5, 0.417),
    (1 / (S**2 * (0.1 * S + 1)), "pid", 9.574, 1.63, 0.273),
    (1 / (S**2 * (0.1 * S + 1)), "pid", 12.0, 2.0, 0.0228),
])
def test_loops_that_need_nearly_all_the_lead_there_is(P, kind, wc, Ms, error):
    # Only derivative gains in a range a few percent wide, or less, give it.
    C = least_error_at(P, kind, wc, Ms)
    assert keeps(C, P, wc, Ms)
    assert load_error(C, P) == pytest.approx(error, rel=0.02)


@pytest.mark.parametrize("P, wc, error", [
    (ct.tf([1], [1, 0, 1]), 3.0, 0.2811),
    (ct.ss(ct.tf([1], [1, 0, 1])), 3.0, 0.2811),
    (ct.tf([1], [1, 0, 4]), 6.0, 0.0351),
])
def test_undamped_resonance(P, wc, error):
    # The response has no value at the pole itself.
    C = pidtune(P, "PIDF", wc, Ms=1.7)
    assert C.stable and max(C.Ms, C.Mt) < 1.7025 and C.phase_margin > 41
    assert C.iae == pytest.approx(error, rel=2e-3)
    C = pidtune(P, "PIDF", wc, Ms=1.7, T=0.02)
    assert C.stable and C.iae == pytest.approx(error, rel=0.1)


@pytest.mark.parametrize("pole", [2.0, 3.0, 10.0, 100.0])
def test_undamped_resonance_on_the_grid_of_frequencies(pole):
    # Any of the search's frequencies can be exactly that of the pole.
    P = ct.tf([pole**2], [1, 0, pole**2]) / (S + 1)
    for kind in ("PI", "PIDF"):
        with warnings.catch_warnings():
            warnings.simplefilter("error", RuntimeWarning)
            try:
                assert pidtune(P, kind, 1.0, Ms=2).stable
            except ValueError as error:
                assert "with its crossover at 1 rad/s that" in str(error)


def test_undamped_resonance_in_a_program_without_a_crossover():
    C = pidtune(ct.tf([1], [1, 0, 4]), "PIDF", T=0.01)
    assert C.stable and max(C.Ms, C.Mt) < 1.4035


def test_crossover_where_the_loop_gain_rises():
    # It rises at first above the crossover, so the real one is a hair above.
    C = pidtune(1 / (S + 1) ** 4, "PIDF", 0.45, Ms=1.8, filter_ratio=1)
    assert C.stable and max(C.Ms, C.Mt) < 1.8045


def test_highest_margin():
    highest = most_margin_at(MOTOR, "pidf", 50.0, 2.0)
    assert least_error_at(MOTOR, "pidf", 50.0, 2.0, highest - 0.1)
    assert least_error_at(MOTOR, "pidf", 50.0, 2.0, highest + 0.5) is None


def test_lowest_limit_with_a_loop_gain_that_does_not_fall():
    # A PID's loop gain with 1/(s + 1) ends at Kd, which counts as a peak of 1/(1 - Kd).
    C = least_error_at(1 / (S + 1), "pid", 1.0, 1.4)
    assert C.Kd <= (1 - 1 / 1.4) * (1 + 1e-6)
    P = (S + 20) / (S - 1)
    lowest = least_peak_at(P, "pidf", 11.5)
    assert least_error_at(P, "pidf", 11.5, 1.01 * lowest) and not least_error_at(P, "pidf", 11.5, 0.99 * lowest)


def test_every_crossover_keeps_the_margin():
    P = (S**2 + 0.05 * S + 1) / (S * (S**2 + 0.6 * S + 4))  # its loop gain dips below 1 near 1 rad/s
    for pm in (None, 70.0):
        C = least_error_at(P, "pidf", 3.0, 2.0, pm)
        check = check_loop(C, P, 3.0)
        assert len(check.crossovers) == 3
        assert keeps(C, P, 3.0, 2.0, pm)
        if pm is None:
            assert check.phase_margin < 70 and check.phase_margin_frequency < 1.1


@pytest.mark.parametrize("zeta, kind", [(0.05, "pidf"), (1e-3, "pid")])
def test_resonance_above_the_crossover_stays_down(zeta, kind):
    P = 1 / ((S + 1) * (S**2 / 16 + zeta * S / 2 + 1))
    C = least_error_at(P, kind, 0.3, 1.6)
    near = 4 + np.linspace(-20, 20, 4001) * zeta
    assert np.max(np.abs((C.tf * P)(1j * near[near > 0.6]))) < 0.702
    assert keeps(C, P, 0.3, 1.6)


def test_loop_gain_that_comes_back_up():
    # The load error is less with more loop gain above the crossover. Here it comes back up at 28 times the crossover.
    P = ct.tf(np.poly([-0.0364 + 1.9671j, -0.0364 - 1.9671j]).real,
              np.poly([-0.0234 + 2.0757j, -0.0234 - 2.0757j, -0.7556, -0.2291]).real)
    C = least_error_at(P * 0.2, "pid", 0.0705, 1.5, 69.0)
    assert keeps(C, P * 0.2, 0.0705, 1.5, 69.0)


def test_gain_and_time_scale_do_not_matter():
    P = PLANTS["dtl"][0]
    C = least_error_at(P, "pidf", 0.4, 1.8, 55.0)
    for k, a in ((1e-6, 1e4), (1e5, 1e-3)):
        num, den = (np.atleast_1d(c[0][0]) for c in ct.tfdata(P))
        scaled = ct.tf(k * num * a ** -np.arange(len(num) - 1.0, -1, -1), den * a ** -np.arange(len(den) - 1.0, -1, -1))
        D = least_error_at(scaled, "pidf", 0.4 * a, 1.8, 55.0)
        assert (D.Kp * k, D.Ki * k / a, D.Kd * k * a) == pytest.approx((C.Kp, C.Ki, C.Kd), rel=1e-3)


@pytest.mark.parametrize("name", ["motor", "lag3", "reson", "unst", "dtl", "intdelay"])
@pytest.mark.parametrize("factor", [1e-4, 1e-2, 1e2, 1e4])
def test_crossovers_far_from_the_plants_own(name, factor):
    P, (wc, _) = PLANTS[name]
    wc *= factor
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        for kind in ("pi", "pidf"):
            C = least_error_at(P, kind, wc, 1.8)
            if C is None:
                assert least_peak_at(P, kind, wc) > 1.79
            else:
                assert keeps(C, P, wc, 1.8)


def test_simpler_types():
    assert least_error_at(PLANTS["lag3"][0], "pi", 1e-4, 1.4).kind == "i"
    # A derivative part gives this loop an infinite gain at high frequency.
    assert least_error_at((S + 2) / (S + 1), "pid", 1.0, 2.0).kind == "pi"
