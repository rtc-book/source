"""SIMC and AMIGO: the published settings, and what the rules give on the full plant."""
import doctest
import warnings

import control as ct
import numpy as np
import pytest
from pytest import approx

import rtcbook
from rtcbook import parameters
from rtcbook.tuning import rules
from rtcbook.tuning.margins import check_loop
from rtcbook.tuning.noise import Program
from rtcbook.tuning.rules import _simc_gains, simc

s = ct.tf("s")


def quiet(f, *args, **kwargs):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        return f(*args, **kwargs)


def parallel(Kc, tI, tD=0.0):
    """Series PID settings in the package's parallel form (Skogestad 2003, eqs. 35-38)."""
    return approx((Kc * (tI + tD) / tI, Kc / tI, Kc * tD), rel=1e-2)


@pytest.fixture
def motor():
    p = parameters("T1a", examples=True)
    return ct.tf([p.Ka * p.Km], [p.J, p.B, 0])


def program_peak(C, L, T):
    """The larger peak of S and T of the program."""
    check = check_loop(C, Program(L, T).plant(C.wc), C.wc)
    return max(check.Ms, check.Mt)


# --- SIMC: the published settings ---------------------------------------------

E1 = 1 / ((s + 1) * (0.2 * s + 1))
E2 = (-0.3 * s + 1) * (0.08 * s + 1) / ((2 * s + 1) * (s + 1) * (0.4 * s + 1) * (0.2 * s + 1) * (0.05 * s + 1)**3)
E4 = 1 / (s + 1)**4
E7 = (-2 * s + 1) / (s + 1)**3
E9 = 1 / (s + 1)**2  # with a delay of 1
E10 = 1 / ((20 * s + 1) * (2 * s + 1))  # with a delay of 1
E11 = (-s + 1) / ((6 * s + 1) * (2 * s + 1)**2)  # with a delay of 1

# Skogestad (2003), Table 4, the rows that the note marks clean: the series settings, and Ms computed on the full plant
TABLE_4 = [
    ("E1", E1, 0, "PI", (5.5, 0.8), 1.560),
    ("E2", E2, 0, "PI", (0.850, 2.5), 1.662),
    ("E2", E2, 0, "PID", (1.299, 2, 1.2), 1.724),
    ("E3", 2 * (15 * s + 1) / ((20 * s + 1) * (s + 1) * (0.1 * s + 1)**2), 0, "PI", (2.333, 1.05), 1.550),
    ("E4", E4, 0, "PI", (0.3, 1.5), 1.463),
    ("E4", E4, 0, "PID", (0.5, 1.5, 1), 1.432),
    ("E5", 1 / ((s + 1) * (0.2 * s + 1) * (0.04 * s + 1) * (0.008 * s + 1)), 0, "PI", (3.716, 1.1), 1.593),
    ("E6", (0.17 * s + 1)**2 / (s * (s + 1)**2 * (0.028 * s + 1)), 0, "PID", (1.397, 2.864, 1.33), 1.228),
    ("E7", E7, 0, "PI", (0.214, 1.5), 1.660),
    ("E7", E7, 0, "PID", (0.3, 1.5, 1), 1.851),
    ("E8", 1 / (s * (s + 1)**2), 0, "PI", (1 / 3, 12), 1.771),
    ("E9", E9, 1, "PI", (0.5, 1.5), 1.614),
    ("E9", E9, 1, "PID", (0.5, 1, 1), 1.590),
    ("E10", E10, 1, "PI", (5.25, 16), 1.716),
    ("E10", E10, 1, "PID", (10, 8, 2), 1.651),
    ("E11", E11, 1, "PI", (0.7, 7), 1.626),
    ("E11", E11, 1, "PID", (1, 6, 3), 1.657),
    ("E13", (2 * s + 1) / ((10 * s + 1) * (0.5 * s + 1)), 1, "PI", (2.88, 4.5), 1.737),
    ("E14", (-s + 1) / s, 0, "PI", (0.5, 8), 2.000),
    ("E15", (-s + 1) / (s + 1), 0, "PI", (0.5, 1), 2.000),
]


@pytest.mark.parametrize("name, P, delay, kind, series, Ms", TABLE_4)
def test_simc_reproduces_table_4(name, P, delay, kind, series, Ms):
    C = quiet(simc, P, kind, delay=delay)
    assert (C.Kp, C.Ki, C.Kd) == parallel(*series)
    assert C.Ms == approx(Ms, abs=0.01)


def test_e12_with_tau_c_of_table_4():
    # The half rule has two consistent models for E12; tau_c = theta = 0.3 picks Table 4's.
    E12 = (6 * s + 1) * (3 * s + 1) / ((10 * s + 1) * (8 * s + 1) * (s + 1))
    C = quiet(simc, E12, "PI", tau_c=0.3, delay=0.3)
    assert (C.Kp, C.Ki, C.Kd) == parallel(7.407, 1)
    assert C.Ms == approx(1.657, abs=0.01)


@pytest.mark.parametrize("P, kind, series, Ms", [  # Skogestad (2003), Table 3, tau_c = theta = 1
    (1 / s, "PI", (0.5, 8), 1.704),
    (1 / (s * (4 * s + 1)), "PID", (0.5, 8, 4), 1.704),
    (1 / s**2, "PID", (0.0625, 8, 8), 1.959),
    (1 / (4 * s + 1), "PI", (2, 4), 1.590),
])
def test_simc_special_cases(P, kind, series, Ms):
    C = quiet(simc, P, kind, delay=1.0)
    assert (C.Kp, C.Ki, C.Kd) == parallel(*series)
    assert C.Ms == approx(Ms, abs=0.01)


def test_pure_delay_gets_an_integrator():
    with pytest.warns(UserWarning, match="integrator"):
        C = simc(ct.tf(1, 1), "PI", delay=1.0)
    assert (C.kind, C.Ki, C.Ms) == ("i", approx(0.5), approx(1.590, abs=0.01))


@pytest.mark.parametrize("P, kind, tau_c, series, Ms", [  # Grimholt & Skogestad (2018), Tables 2-4
    (ct.tf(1, 1), "PI", 1.0, (1 / 6, 1 / 3), 1.432),
    (1 / (s + 1), "PI", 1.0, (2 / 3, 4 / 3), 1.683),
    (1 / (8 * s + 1), "PI", 1.0, (25 / 6, 8), 1.626),
    (1 / (s + 1), "PID", 0.5, (2 / 3, 1, 1 / 3), 1.658),
    (1 / (8 * s + 1), "PID", 0.5, (16 / 3, 6, 1 / 3), 1.673),
    (1 / s, "PID", 0.5, (2 / 3, 6, 1 / 3), 1.726),
])
def test_isimc(P, kind, tau_c, series, Ms):
    C = quiet(simc, P, kind, tau_c, delay=1.0, improved=True)
    assert (C.Kp, C.Ki, C.Kd) == parallel(*series)
    assert C.Ms == approx(Ms, abs=0.01)


def test_isimc_pid_on_a_pure_delay_is_a_pi():
    # Grimholt & Skogestad (2018), Table 4: an "ID controller" in series form, which is a PI in parallel form.
    with pytest.warns(UserWarning, match="PI"):
        C = simc(ct.tf(1, 1), "PID", 0.5, delay=1.0, improved=True)
    assert (C.kind, C.Kp, C.Ki) == ("pi", approx(2 / 9), approx(2 / 3))
    assert C.Ms == approx(1.66, abs=0.01)


def test_tau_c_for_a_peak_of_1_59():
    # Grimholt & Skogestad (2018), Table 2: SIMC on e^-s/s with tau_c = 1.24 for Mst = 1.59.
    C = quiet(simc, 1 / s, "PI", 1.24, delay=1.0)
    assert (C.Kp, C.Ki, C.Kd) == parallel(1 / 2.24, 8.96)
    assert max(C.Ms, C.Mt) == approx(1.59, abs=0.01)


# --- SIMC: behavior -----------------------------------------------------------

def test_pid_when_tau2_is_below_theta_is_noted():
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        C = simc(E4, "PID")
    assert any("tau2" in note for note in C.notes)


def test_first_order_model_pid_is_a_pi():
    with pytest.warns(UserWarning, match="PI"):
        C = simc(1 / (s + 1), "PID", delay=1.0)
    assert C.kind == "pi"


def test_report():
    text = simc(E1, "PI").report()
    assert text.startswith("Asked for a PI by SIMC, got a PI.\n")
    assert "Model: k 1, theta 0.1, tau1 1.1 (Skogestad's half rule" in text
    assert "Skogestad (2003)" in text


def test_model_and_rule_are_kept():
    C = simc(E1, "PI")
    assert C.rule == "SIMC" and C.model.theta == approx(0.1)


def test_filter_iteration_settles(motor):
    C = quiet(simc, motor, "PIDF", T=0.005)
    assert C.model.theta == approx(0.0025 + C.Tf / 2, rel=1e-9)
    unfiltered = _simc_gains(C.model, "pid", C.model.theta, False, 0.0)
    assert C.Tf == approx(unfiltered.Kd / unfiltered.Kp / 10, rel=1e-9)
    assert 1.8 < program_peak(C, motor, 0.005) < 2.3


def test_pid_with_T_is_refused(motor):
    with pytest.raises(ValueError, match="PIDF"):
        simc(motor, "PID", T=0.005)


def test_unstable_result_raises_with_the_gains():
    # Grimholt & Skogestad (2018): the iSIMC PID on an all-pass plant goes unstable.
    with pytest.raises(ValueError, match="unstable on the full plant: Kp ="):
        quiet(simc, (-s + 1) / (s + 1), "PID", improved=True)


# --- SIMC: what a user might give it ------------------------------------------

def test_nothing_to_make_theta():
    with pytest.raises(ValueError, match="tau_c, T or delay"):
        simc(1 / (s + 1), "PI")


def test_negative_gain():
    with pytest.raises(ValueError, match="negate"):
        simc(-E1, "PI")


def test_pade_inside_P_warns():
    with pytest.warns(UserWarning, match="delay="):
        simc(E1 * ct.tf(*ct.pade(1.0, 1)), "PI")


def test_pade_with_complex_roots_raises_and_suggests_delay():
    with pytest.raises(ValueError, match="complex.*delay="):
        simc(E1 * ct.tf(*ct.pade(1.0, 3)), "PI")


@pytest.mark.parametrize("P, kind, options", [
    (ct.tf(1, [1, -0.5], 0.1), "PI", {}),
    (ct.tf([[[1], [1]]], [[[1, 1], [1, 2]]]), "PI", {}),
    (E1, "PD", {}),
    (E1, "PIDF", {"N": 0}),
    (E1, "PI", {"tau_c": -1}),
])
def test_wrong_inputs(P, kind, options):
    with pytest.raises(ValueError):
        simc(P, kind, **options)


def test_state_space_gives_the_same_design():
    assert (simc(ct.ss(E1), "PI").Kp, simc(ct.ss(E1), "PI").Ki) == (approx(simc(E1, "PI").Kp), approx(simc(E1, "PI").Ki))


def test_exported():
    assert rtcbook.simc is simc


def test_docstring_examples():
    result = doctest.testmod(rules)
    assert result.failed == 0 and result.attempted > 0

