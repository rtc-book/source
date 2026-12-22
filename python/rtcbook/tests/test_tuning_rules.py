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
from rtcbook.tuning.models import STEP_RULE, Model, step_model
from rtcbook.tuning.rules import _amigo_pi, _amigo_pid, _amigo_sotd, _gains, _simc_gains, amigo, simc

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


# Skogestad (2003), Table 4, the rows the note's section 5 finds misprinted: the rule's values, not the printed ones
TABLE_4_MISPRINTS = [
    ("E3", 2 * (15 * s + 1) / ((20 * s + 1) * (s + 1) * (0.1 * s + 1)**2), "PID", (6.667, 0.4, 0.15), 1.498, 1.47),
    ("E5", 1 / ((s + 1) * (0.2 * s + 1) * (0.04 * s + 1) * (0.008 * s + 1)), "PID", (17.86, 0.224, 0.22), 1.827, 1.58),
    ("E6", (0.17 * s + 1)**2 / (s * (s + 1)**2 * (0.028 * s + 1)), "PI", (0.420, 9.52), 1.742, 1.48),  # printed theta 1.69
    ("E8", 1 / (s * (s + 1)**2), "PID", (1, 4, 1.5), 1.603, 1.79),  # printed Kc 1.5
]


@pytest.mark.parametrize("name, P, kind, series, Ms, printed", TABLE_4_MISPRINTS)
def test_simc_avoids_table_4_misprints(name, P, kind, series, Ms, printed):
    C = quiet(simc, P, kind)
    assert (C.Kp, C.Ki, C.Kd) == parallel(*series)
    assert C.Ms == approx(Ms, abs=0.01) and C.Ms != approx(printed, abs=0.01)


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
    # The motor's tau2 is far above 4 (tau_c + theta), so the rule is the double integrator's, with Ms 1.96 for an exact
    # delay (Table 3). The half of the filter's lag that the half rule adds to tau2 is lost in k'', and the program
    # samples near the crossover, so the program's peak is higher.
    assert C.model.form == "double integrating" and 2.2 < program_peak(C, motor, 0.005) < 2.5


def test_pid_with_T_is_refused(motor):
    with pytest.raises(ValueError, match="PIDF"):
        simc(motor, "PID", T=0.005)


def test_unstable_result_raises_with_the_gains():
    # Grimholt & Skogestad (2018): the iSIMC PID on an all-pass plant goes unstable.
    with pytest.raises(ValueError, match="unstable on the full plant: Kp ="):
        quiet(simc, (-s + 1) / (s + 1), "PID", improved=True)


@pytest.mark.parametrize("P, delay, gain, series", [
    (1 / (500 * s + 1)**2, 1, 1 / 500**2, (15625, 8, 8)),  # Garpinger's P2 with T = 500
    (1 / (s * (10 * s + 1)), 0.1, 0.1, (62.5, 0.8, 0.8)),
])
@pytest.mark.parametrize("improved", [False, True])
def test_simc_pid_on_a_large_tau2_uses_the_double_integrating_rule(P, delay, gain, series, improved):
    # Grimholt & Skogestad (2018), footnote 4: if tau2 > 4 (tau_c + theta), use k'' = k/(tau1 tau2) and Table 1's rule
    C = quiet(simc, P, "PID", delay=delay, improved=improved)
    assert C.model.form == "double integrating" and C.model.gain == approx(gain)
    assert (C.Kp, C.Ki, C.Kd) == parallel(*series)
    assert "footnote 4" in C.citation and rules.REFERENCES["grimholt2018"] in C.references


def test_double_integrating_rule_meets_the_second_order_rule_at_the_switch():
    # At tau2 = 4 (tau_c + theta) both rules give the same controller, so the switch has no jump
    second = _simc_gains(Model("second order", 1.0, 1.0, (20.0, 8.0)), "pid", 1.0, False, 0.0)
    double = _simc_gains(Model("double integrating", 1 / 160, 1.0), "pid", 1.0, False, 0.0)
    assert (double.Kp, double.Ki, double.Kd) == approx((second.Kp, second.Ki, second.Kd))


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


@pytest.mark.parametrize("P, kind, options, message", [
    (ct.tf(1, [1, -0.5], 0.1), "PI", {}, "continuous-time"),
    (ct.tf([[[1], [1]]], [[[1, 1], [1, 2]]]), "PI", {}, "single-input"),
    (E1, "PD", {}, "kind must be one of"),
    (E1, "PIDF", {"N": 0}, "N must be more than 1"),
    (E1, "PIDF", {"N": 0.5}, "N must be more than 1, not 0.5"),
    (E1, "PIDF", {"N": np.inf}, "N must be more than 1 and finite.*no filter"),
    (E1, "PI", {"tau_c": -1}, "tau_c must be"),
])
def test_wrong_inputs(P, kind, options, message):
    with pytest.raises(ValueError, match=message):
        simc(P, kind, **options)


def test_simc_three_integrators_say_when_no_pid_can_stabilize():
    with pytest.raises(ValueError, match="no PID can stabilize") as error:
        simc(1 / s**3, "PIDF")
    assert "can design for such plants" not in str(error.value)


NO_DELAY = 1 / ((s + 1) * (0.5 * s + 1) * (1e-6 * s + 1))


@pytest.mark.parametrize("rule", [simc, amigo])
def test_no_delay_or_T_is_noted(rule):
    # The model's delay is then half the lag of a microsecond, and the gains are as large as that allows.
    C = quiet(rule, NO_DELAY, "PID")
    assert any(note.startswith("Neither delay nor T was given") for note in C.notes)
    assert not any("Neither delay" in note for note in quiet(rule, NO_DELAY, "PIDF", T=0.01).notes)
    assert not any("Neither delay" in note for note in quiet(rule, NO_DELAY, "PID", delay=0.01).notes)


def test_no_delay_or_T_is_not_noted_when_tau_c_sets_the_speed():
    # tau_c, not P's smallest lags, sets the crossover then.
    for P in (1 / (s + 1), NO_DELAY):
        assert not any("Neither delay" in note for note in quiet(simc, P, "PI", tau_c=0.3).notes)


@pytest.mark.parametrize("P", [1 / ((s + 1) * (0.5 * s + 1)), "motor"])
def test_simc_pidf_with_tau_c_and_no_theta(P, motor):
    # theta is 0: the filter's lag is then all of the rule's delay. With tau_c given, the loop's speed is
    # 1/(tau_c + theta), so the filter is weighed against tau_c + theta, not theta.
    P = motor if P == "motor" else P
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        C = simc(P, "PIDF", tau_c=0.3)
    assert C.Tf > 0 and C.stable


def test_simc_filter_slower_than_tau_c_warns():
    # Td = 0.5, and N = 1.1 gives Tf/2 = 0.23 s: about 5.5 times tau_c + theta = 0.05 s.
    with pytest.warns(UserWarning, match=r"makes the rule's tau_c \+ theta"):
        simc(1 / ((s + 1) * (0.5 * s + 1)), "PIDF", tau_c=0.05, N=1.1)


def test_delay_of_a_zero_in_the_right_half_plane_is_not_noted():
    assert not any("Neither delay" in note for note in quiet(simc, E7, "PI").notes)


def test_state_space_gives_the_same_design():
    assert (simc(ct.ss(E1), "PI").Kp, simc(ct.ss(E1), "PI").Ki) == (approx(simc(E1, "PI").Kp), approx(simc(E1, "PI").Ki))


def test_exported():
    assert rtcbook.simc is simc and rtcbook.amigo is amigo


def test_docstring_examples():
    result = doctest.testmod(rules)
    assert result.failed == 0 and result.attempted > 0


@pytest.mark.parametrize("tune", [simc, amigo])
@pytest.mark.parametrize("N", [1, 0.5])
def test_filter_no_faster_than_the_derivative_is_refused(tune, N):
    with pytest.raises(ValueError, match="N must be"):
        tune(1 / (s + 1)**4, "PIDF", N=N)


def test_filter_found_where_plain_iteration_is_slow():
    # SIMC's double-integrating rule has Td = 4 theta, so Tf/2 = 2 theta/N feeds back into theta with a gain of
    # 2/2.05; the filter that fits makes theta = 1/(1 - 2/2.05) = 41 and Tf = 4 theta/N = 80
    C = quiet(simc, 1 / s**2, "PIDF", delay=1, N=2.05)
    assert (C.model.theta, C.Tf) == approx((41, 80))


def test_filter_with_no_consistent_lag_is_refused():
    # SIMC's double-integrating rule has Td = 2 (tau_c + theta) = 4 theta, so Tf/2 = 2 theta/N: with N = 2 theta grows forever
    with pytest.raises(ValueError, match="larger N"):
        simc(1 / s**2, "PIDF", delay=1, N=2)


@pytest.mark.parametrize("tune, N", [(amigo, 6), (simc, 2.5)])
def test_filter_that_sets_the_delay_warns(motor, tune, N):
    with pytest.warns(UserWarning) as record:
        tune(motor, "PIDF", T=0.005, N=N)
    assert any("larger N" in str(w.message) for w in record)


def test_filter_slower_than_the_delay_is_a_note(motor):
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        C = amigo(motor, "PIDF", T=0.005)
    assert any("larger N" in note for note in C.notes)


# --- AMIGO: the formulas, with the book's rounded parameters ------------------

@pytest.mark.parametrize("K, L, T, PI, PID", [
    (1, 0.075, 1.04, (4.13, 0.539), (6.44, 0.361, 0.0367)),  # Example 7.1
    (1, 1.42, 2.90, (0.414, 2.66), (1.12, 2.40, 0.619)),  # Example 7.2
    (1, 1.01, 0.0932, (0.1752, 0.367), (0.242, 0.474, 0.119)),  # Example 7.3; Ti 0.367, not the printed 0.360
    (1, 1, 1000, (349.15, 13.196), None),  # Example 7.5
    (1, 1, 500, None, (225.2, 7.85, 0.50)),  # Garpinger (2009), section 3.1
])
def test_amigo_step_rules(K, L, T, PI, PID):
    model = Model("first order", K, L, (T,), method=STEP_RULE)
    if PI:
        assert _amigo_pi(model) == approx(PI, rel=5e-3)
    if PID:
        assert _amigo_pid(model) == approx(PID, rel=5e-3)


def test_integrating_rules():
    model = Model("integrating", 2.0, 0.5, method=STEP_RULE)
    assert _amigo_pi(model) == approx((0.35 / (2.0 * 0.5), 13.4 * 0.5))  # eq. 7.6
    assert _amigo_pid(model) == approx((0.45 / (2.0 * 0.5), 8 * 0.5, 0.5 * 0.5))  # eq. 7.8, K corrected to 0.45/(Kv L)


@pytest.mark.parametrize("T1, T2, L1, expect", [
    (0.980, 0.108, 0.010, (59.6, 0.127, 0.0523)),  # Example 7.1
    (1.73, 1.73, 1.05, (1.150, 2.273, 1.151)),  # Example 7.2: not the printed Ti 2.17 and Td 1.32
    (0.05, 0.05, 1.0, (0.2175, 0.4518, 0.129)),  # Example 7.3
])
def test_amigo_sotd_rule(T1, T2, L1, expect):
    K, ki, kd = _amigo_sotd(Model("second order", 1.0, L1, (T1, T2)))
    assert (K, K / ki, kd / K) == approx(expect, rel=5e-3)


def test_amigo_sotd_integrating_limit():
    K, ki, kd = _amigo_sotd(Model("integrating with a lag", 2.0, 0.5, (0.25,)))  # eq. 7.15
    assert (K, ki, kd) == approx(((0.37 / 0.5 + 0.02 * 0.25 / 0.25) / 2, (0.03 / 0.25 + 0.0012 * 0.25 / 0.125) / 2,
                                  (0.16 + 0.28 * 0.25 / 0.5) / 2))


# --- AMIGO: on the full plants --------------------------------------------------

EX71 = 1 / ((s + 1) * (0.1 * s + 1) * (0.01 * s + 1) * (0.001 * s + 1))
EX73 = 1 / (0.05 * s + 1)**2  # with a delay of 1


@pytest.mark.parametrize("P, delay, kind, Ms", [
    (EX71, 0, "PI", 1.370),
    (E4, 0, "PI", 1.317),
    (E4, 0, "PID", 1.612),
    (EX73, 1, "PI", 1.455),
    (EX73, 1, "PID", 1.425),
])
def test_amigo_robustness_on_the_full_plant(P, delay, kind, Ms):
    C = quiet(amigo, P, kind, delay=delay)
    assert C.Ms == approx(Ms, abs=0.01) and C.rule == "AMIGO"


def test_pid_between_0_3_and_0_5_warns():
    with pytest.warns(UserWarning, match="15%"):
        amigo(E4, "PID")


def test_motor_gets_a_usable_pid(motor):
    C = quiet(amigo, motor, "PIDF", T=0.005)
    assert C.filter == "measurement" and C.Ki > 1 and "eq. 7.15" in C.citation
    assert 1.4 < program_peak(C, motor, 0.005) < 1.9


def test_sotd_rule_below_0_3():
    C = quiet(amigo, EX71, "PID")
    assert "eqs. 7.13-7.14" in C.citation and C.model.method == "Skogestad's half rule"


def test_complex_poles_fall_back_to_7_7():
    P9 = 1 / ((s + 1) * ((0.1 * s)**2 + 1.4 * 0.1 * s + 1))
    with pytest.warns(UserWarning, match="conservative"):
        C = amigo(P9, "PID")
    assert "eq. 7.7" in C.citation


def test_no_delay_in_the_half_rule_model_falls_back_to_7_7():
    # A plant of second order is its own half-rule model, with L1 = 0, where eqs. 7.13-7.15 divide by L1.
    with pytest.warns(UserWarning, match="conservative"):
        C = amigo(E1, "PID")
    assert "eq. 7.7" in C.citation
    with pytest.warns(UserWarning, match="conservative"):
        assert "eq. 7.8" in amigo(1 / (s * (s + 1)), "PIDF").citation


@pytest.mark.parametrize("P, delay, equation", [(EX73, 1.0, "eq. 7.7"), (1 / (s * (s + 1)), 0.0, "eq. 7.8")])
def test_amigo_pidf_by_the_step_rules_counts_half_the_filter(P, delay, equation):
    # At the fixed point, Tf = Td/N, and L is the 63% rule's L plus Tf/2 (p. 252).
    C = quiet(amigo, P, "PIDF", delay=delay)
    assert (C.kind, C.filter, equation in C.citation) == ("pidf", "measurement", True)
    assert C.model.L == approx(step_model(P, delay).L + C.Tf / 2, rel=1e-9)
    assert C.Tf == approx(_amigo_pid(C.model)[2] / 10, rel=1e-9)
    assert (C.Kp, C.Ki, C.Kd) == approx(_gains(_amigo_pid)(C.model), rel=1e-12)


def test_amigo_pid_on_a_pure_delay_states_the_pid_rule():
    with pytest.warns(UserWarning, match="Td = 0"):
        C = amigo(ct.tf(1, 1), "PID", delay=1.0)
    assert (C.kind, "eq. 7.7" in C.citation) == ("pi", True)
    assert C.method.startswith("AMIGO's PID rule") and "Td = 0.5 L T/(0.3 L + T)" in C.method


def test_not_monotone_is_refused():
    with pytest.raises(ValueError, match="pidtune"):
        amigo(1 / (s**2 + 0.2 * s + 1), "PI")


def test_pi_ti_long_below_0_1_warns():
    with pytest.warns(UserWarning, match="Ti is too long"):
        amigo(1 / (1000 * s + 1), "PI", delay=1.0)


def test_setpoint_weight_is_noted():
    C = quiet(amigo, EX73, "PID", delay=1.0)
    assert any("b = 1" in note and "isn't applied" in note for note in C.notes)


def test_amigo_filter_iteration_settles(motor):
    C = quiet(amigo, motor, "PIDF", T=0.005)
    unfiltered = _amigo_sotd(C.model)
    assert C.Tf == approx(unfiltered[2] / unfiltered[0] / 10, rel=1e-9)


def test_amigo_report():
    text = quiet(amigo, E4, "PI").report()
    assert text.startswith("Asked for a PI by AMIGO, got a PI.\n")
    assert "Model: K 1, L 1.43, T 2.93, tau 0.33 (Åström and Hägglund's 63% rule" in text


# --- AMIGO: what a user might give it -------------------------------------------

def test_amigo_needs_a_delay():
    with pytest.raises(ValueError, match="T or delay"):
        amigo(1 / (s + 1), "PI")


def test_amigo_negative_gain():
    with pytest.raises(ValueError, match="negate"):
        amigo(-E1, "PI", delay=0.1)


@pytest.mark.parametrize("P, kind, options, message", [
    (ct.tf(1, [1, -0.5], 0.1), "PI", {}, "continuous-time"),
    (ct.tf([[[1], [1]]], [[[1, 1], [1, 2]]]), "PI", {}, "single-input"),
    (E1, "PD", {"delay": 0.1}, "kind must be one of"),
    (E1, "PIDF", {"delay": 0.1, "N": 0}, "N must be more than 1"),
    (1 / (s - 1), "PI", {"delay": 0.1}, "unstable"),
    (E1, "PID", {"T": 0.01}, "Ask for a PIDF"),
])
def test_amigo_wrong_inputs(P, kind, options, message):
    with pytest.raises(ValueError, match=message):
        amigo(P, kind, **options)


def test_amigo_three_integrators_say_when_no_pid_can_stabilize():
    with pytest.raises(ValueError, match="no PID can stabilize") as error:
        amigo(1 / s**3, "PIDF", delay=0.1)
    assert "can design for such plants" not in str(error.value)


def test_amigo_state_space_gives_the_same_design():
    a, b = amigo(ct.ss(E4), "PI"), amigo(E4, "PI")
    assert (a.Kp, a.Ki) == (approx(b.Kp), approx(b.Ki))


def test_amigo_warns_about_a_pade_factor():
    with pytest.warns(UserWarning, match="delay="):
        amigo(1 / ((s + 1) * (0.2 * s + 1)) * ct.tf(*ct.pade(0.05, 1)), "PID")


def test_amigo_cites_the_papers_its_rules_come_from():
    C = quiet(amigo, 1 / (s + 1)**4, "PI")
    assert {rules.REFERENCES["hagglund2002"], rules.REFERENCES["astrom2004step"]} <= set(C.references)


def test_reference_keys_are_unique():
    # A repeated key in the REFERENCES literal silently replaces the earlier entry
    import re
    from pathlib import Path
    text = Path(rules.__file__).with_name("references.py").read_text()
    keys = re.findall(r'^    "([a-z0-9]+)": Reference\(', text, flags=re.M)
    assert len(keys) == len(set(keys)), sorted(k for k in set(keys) if keys.count(k) > 1)
