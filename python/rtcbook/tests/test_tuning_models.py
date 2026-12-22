"""The simple models the tuning rules assume, and how they are found."""
import control as ct
import pytest
from pytest import approx

from rtcbook.tuning.models import Model, half_rule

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
