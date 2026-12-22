"""The simple models the tuning rules assume, and how they are found."""
import control as ct
import numpy as np
import pytest
from pytest import approx

from rtcbook.tuning.models import Model, half_rule, step_model

s = ct.tf("s")

# Plants of Skogestad (2003), Table 4
E1 = 1 / ((s + 1) * (0.2 * s + 1))
E2 = (-0.3 * s + 1) * (0.08 * s + 1) / ((2 * s + 1) * (s + 1) * (0.4 * s + 1) * (0.2 * s + 1) * (0.05 * s + 1)**3)
E3 = 2 * (15 * s + 1) / ((20 * s + 1) * (s + 1) * (0.1 * s + 1)**2)
E6 = (0.17 * s + 1)**2 / (s * (s + 1)**2 * (0.028 * s + 1))
E8 = 1 / (s * (s + 1)**2)
E13 = (2 * s + 1) / ((10 * s + 1) * (0.5 * s + 1))  # with a delay of 1


# --- the half rule ----------------------------------------------------------

@pytest.mark.parametrize("P, order, delay, expect", [
    (E1, 1, 0, ("first order", 1, 0.1, (1.1,))),
    (E2, 1, 0, ("first order", 1, 1.47, (2.5,))),
    (E2, 2, 0, ("second order", 1, 0.77, (2, 1.2))),
    (E3, 1, 0, ("first order", 1.5, 0.15, (1.05,))),
    (E3, 2, 0, ("second order", 1.5, 0.05, (1, 0.15))),
    (1 / (s + 1)**4, 2, 0, ("second order", 1, 1.5, (1.5, 1))),  # E4: the larger lag first
    (E6, 1, 0, ("integrating", 1, 1.188, ())),
    (E6, 2, 0, ("integrating with a lag", 1, 0.358, (1.33,))),
    ((-2 * s + 1) / (s + 1)**3, 2, 0, ("second order", 1, 2.5, (1.5, 1))),  # E7
    (E8, 1, 0, ("integrating", 1, 1.5, ())),
    (E8, 2, 0, ("integrating with a lag", 1, 0.5, (1.5,))),
    (1 / ((20 * s + 1) * (2 * s + 1)), 1, 1.0, ("first order", 1, 2, (21,))),  # E10
    ((-s + 1) / ((6 * s + 1) * (2 * s + 1)**2), 2, 1.0, ("second order", 1, 3, (6, 3))),  # E11
    (E13, 1, 1.0, ("first order", 0.625, 1.25, (4.5,))),  # rule T3
    ((-s + 1) / s, 1, 0, ("integrating", 1, 1, ())),  # E14
    ((-s + 1) / (s + 1), 1, 0, ("first order", 1, 1, (1,))),  # E15
    (1 / s**2, 2, 1.0, ("double integrating", 1, 1, ())),
    (ct.tf(1, 1), 1, 1.0, ("delay", 1, 1, ())),
])
def test_half_rule_reproduces_skogestads_reductions(P, order, delay, expect):
    model = half_rule(P, order, delay=delay)
    form, gain, theta, lags = expect
    assert model.form == form
    assert model.gain == approx(gain, rel=1e-9)
    assert model.theta == approx(theta, rel=1e-9)
    assert model.lags == approx(lags, rel=1e-9)


def test_two_consistent_reductions_take_the_larger_delay():
    # Rules T1 to T3 depend on theta, so the iteration can have two answers. For E12 they are 0.3, which Table 4
    # gives, and 0.8. The iteration starts from the model without the zeros' approximations and finds the larger,
    # as Table 4 does for E6. Giving tau_c fixes the rules, and tau_c = theta = 0.3 gives Table 4's model.
    E12 = (6 * s + 1) * (3 * s + 1) / ((10 * s + 1) * (8 * s + 1) * (s + 1))
    model = half_rule(E12, 1, delay=0.3)
    assert (model.gain, model.theta, model.lags) == (approx(0.3), approx(0.8), approx((1.5,)))
    model = half_rule(E12, 1, tau_c=0.3, delay=0.3)
    assert (model.gain, model.theta, model.lags) == (approx(0.225), approx(0.3), approx((1,)))


def test_sample_period_adds_half_a_sample():
    assert half_rule(E1, 1, T=0.02).theta == approx(0.11, rel=1e-12)


def test_tau_c_enters_rules_T1_to_T3():
    # T0 = 2 is at least 5 tau_c = 1, so rule T2 applies instead of T3: (2s + 1)/(10s + 1) ~ 0.2.
    model = half_rule(E13, 1, tau_c=0.2, delay=1.0)
    assert (model.gain, model.theta, model.lags) == (approx(0.2), approx(1.0), approx((0.5,)))


def test_state_space_is_reduced_like_its_transfer_function():
    assert half_rule(ct.ss(E2), 2).theta == approx(0.77, rel=1e-9)


def test_repeated_poles_from_polynomial_roots():
    # The roots of (s + 1)^8 come back slightly complex.
    model = half_rule(1 / (s + 1)**8, 2)
    assert (model.form, model.theta, model.lags) == ("second order", approx(5.5, rel=1e-6), approx((1.5, 1), rel=1e-6))


@pytest.mark.parametrize("m", [2, 3, 5, 8, 9, 10])
def test_repeated_lag_between_other_lags(m):
    # np.roots scatters the m copies of the lag 1 by about eps^(1/m): 10% for m = 10. The half rule keeps 10 and
    # one copy of 1, adds half the next copy to it, and the rest goes to theta: 0.5 + (m - 2) + 0.1.
    model = half_rule(1 / ((10 * s + 1) * (s + 1)**m * (0.1 * s + 1)), 2)
    assert (model.theta, model.lags) == (approx(m - 1.4, rel=1e-6), approx((10, 1.5), rel=1e-6))


def test_distinct_lags_a_few_percent_apart_stay_distinct():
    # Not one repeated lag of 0.99: theta = 0.02 + 0.98/2 and tau1 = 1 + 0.98/2.
    model = half_rule(1 / ((s + 1) * (0.98 * s + 1)), 1, delay=0.02)
    assert (model.theta, model.lags) == (approx(0.51, rel=1e-9), approx((1.49,), rel=1e-9))


def test_close_distinct_lags_stay_distinct_in_a_group_of_any_size():
    # Nine lags 0.8, 0.85, ..., 1.2 scatter by less than eps^(1/9) allows for nine copies of one root, but they are
    # distinct. The half rule: tau1 = 1.2 + 1.15/2, theta = 1.15/2 + (0.8 + ... + 1.1).
    P = 1
    for tau in np.linspace(0.8, 1.2, 9):
        P = P / (tau * s + 1)
    model = half_rule(P, 1)
    assert (model.theta, model.lags) == (approx(7.225, rel=1e-6), approx((1.775,), rel=1e-6))


def test_repeated_root_beside_a_close_distinct_root():
    # A triple root and a root 3% away are too wide for four copies of one. The group is cut, and the parts are
    # tried again: the triple root is one, at its mean, and the other stays.
    from rtcbook.tuning.models import _clustered
    roots = [-1, -1, -1, -1 / 1.03]
    z = _clustered(np.roots(np.poly(roots)))
    for r in set(roots):
        assert np.sum(np.abs(z - r) < 1e-7) == roots.count(r)


def test_cycle_of_theta_takes_its_largest():
    # With theta for tau_c in rules T1 to T3 there is no consistent theta here. At 0.5, the zero 2 meets the lag 10
    # by rule T3 and leaves a lag of 0.5, and the zero 1 meets the lag 20 and leaves 1.5: lags 1.5, 0.5 and 0.2,
    # so theta = 0.5 + 0.2/2 = 0.6. At 0.6, the zero 2 leaves a lag of 1, which the zero 1 cancels: lags 20 and
    # 0.2, so theta = 0.5. The larger is the conservative choice.
    P = (s + 1) * (2 * s + 1) / ((20 * s + 1) * (10 * s + 1) * (0.2 * s + 1))
    assert half_rule(P, 2, delay=0.5).theta == approx(0.6, rel=1e-12)


def test_zero_with_no_lag_to_pair_suggests_pidtune():
    with pytest.raises(ValueError, match="no lag for the half rule.*pidtune"):
        half_rule((s + 1) / s, 1)


@pytest.mark.parametrize("f", [lambda P: half_rule(P, 2), step_model])
def test_three_integrators_say_when_no_pid_can_stabilize(f):
    with pytest.raises(ValueError, match="three or more integrators.*Without zeros in P, no PID can stabilize") as error:
        f(1 / s**3)
    assert "can design for such plants" not in str(error.value)


@pytest.mark.parametrize("P, order, message", [
    (1 / ((s - 1) * (s + 2)), 1, "unstable"),
    (1 / (s**2 + 0.2 * s + 1), 1, "complex poles"),
    ((s**2 + s + 1) / (s + 1)**3, 1, "complex zeros"),
    (s / (s + 1)**2, 1, "zero at s = 0"),
    ((s + 1)**2 / (s + 2), 1, "more zeros than poles"),
    (1 / s**3, 2, "three"),
    (1 / s**2, 1, "two"),
])
def test_refusals(P, order, message):
    with pytest.raises(ValueError, match=message):
        half_rule(P, order)


@pytest.mark.parametrize("arguments", [{"tau_c": -1.0}, {"delay": -1.0}, {"T": 0.0}, {"order": 3}])
def test_arguments_are_checked(arguments):
    order = arguments.pop("order", 1)
    with pytest.raises(ValueError):
        half_rule(E1, order, **arguments)


def test_str():
    assert str(half_rule(E1, 1)) == "k 1, theta 0.1, tau1 1.1"
    assert str(half_rule(E8, 2)) == "k' 1, theta 0.5, tau2 1.5"


def test_names_of_the_parameters():
    model = half_rule(E2, 2)
    assert (model.k, model.theta, model.tau1, model.tau2, model.integrators) == (model.gain, model.delay, approx(2), approx(1.2), 0)
    assert isinstance(model, Model) and "Skogestad (2003)" in model.citation


# --- the 63% rule -----------------------------------------------------------

@pytest.mark.parametrize("P, delay, L, T", [
    (1 / ((s + 1) * (0.1 * s + 1) * (0.01 * s + 1) * (0.001 * s + 1)), 0, 0.0752, 1.0412),  # Example 7.1
    (1 / (s + 1)**4, 0, 1.4254, 2.9266),  # Example 7.2
    (1 / (0.05 * s + 1)**2, 1.0, 1.0141, 0.0932),  # Example 7.3
])
def test_63_percent_rule_matches_the_computed_fits(P, delay, L, T):
    model = step_model(P, delay=delay)
    assert (model.form, model.K, model.L, model.T) == ("first order", approx(1), approx(L, rel=5e-3), approx(T, rel=5e-3))
    assert model.alpha == approx(1, abs=1e-6)


def test_63_percent_rule_on_a_known_response():
    # 1/(s + 1)^4: the steepest slope is at t = 3, where y = 1 - 13 e^-3 and the slope is 4.5 e^-3.
    model = step_model(1 / (s + 1)**4)
    assert model.L == approx(3 - (np.exp(3) - 13) / 4.5, rel=1e-9)


def test_integrating_plant():
    model = step_model(1 / (s * (0.7 * s + 1)), delay=0.3)
    assert (model.form, model.Kv, model.L, model.tau) == ("integrating", approx(1), approx(1.0, rel=1e-9), 0.0)


def test_sample_period_shifts_the_response():
    model, later = step_model(1 / (s + 1)**4), step_model(1 / (s + 1)**4, T=0.1)
    assert (later.L - model.L, later.T) == (approx(0.05, rel=1e-6), approx(model.T, rel=1e-9))


def test_monotonicity_index():
    assert step_model(1 / (s**2 + 0.2 * s + 1)).alpha < 0.8
    assert step_model(1 / ((s + 1) * ((0.5 * s)**2 + 0.7 * s + 1))).alpha >= 0.8  # family P9 of the test batch


def test_str_of_a_step_model():
    assert str(step_model(1 / (s + 1)**4)) == "K 1, L 1.43, T 2.93, tau 0.33"


@pytest.mark.parametrize("P, message", [(1 / (s - 1), "unstable"), (1 / s**2, "two"), (s / (s + 1)**2, "zero at s = 0")])
def test_step_model_refusals(P, message):
    with pytest.raises(ValueError, match=message):
        step_model(P)


def test_negative_gain_keeps_its_sign():
    model = step_model(-1 / (s + 1)**4)
    assert (model.K, model.L, model.T) == (approx(-1), approx(1.4254, rel=5e-3), approx(2.9266, rel=5e-3))
    assert step_model(-1 / (s * (0.7 * s + 1)), delay=0.3).Kv == approx(-1)


def test_pure_integrator():
    model = step_model(2 / s, delay=0.5)
    assert (model.form, model.Kv, model.L) == ("integrating", approx(2), approx(0.5))


def test_integrator_with_a_jump_is_refused():
    # (-s + 1)/s jumps to -1 at once and then ramps, so the 63% rule has no model for it.
    with pytest.raises(ValueError, match="jumps"):
        step_model((-s + 1) / s)


def test_rule_errors_suggest_pidtune():
    with pytest.raises(ValueError, match="pidtune"):
        half_rule(1 / ((s + 1) * (s**2 + 0.2 * s + 1)), 1)


def test_step_model_runs_on_numpy_1(monkeypatch):
    # NumPy 1.x has no np.trapezoid
    expected = step_model(1 / (s + 1)**4).alpha
    monkeypatch.delattr(np, "trapezoid", raising=False)
    assert step_model(1 / (s + 1)**4).alpha == approx(expected)
