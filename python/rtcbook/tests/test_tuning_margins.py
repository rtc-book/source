"""The loop analysis, against python-control and against closed-loop poles."""
import warnings

import control as ct
import numpy as np
import pytest
from plants import CASES, PLANTS

from rtcbook.tuning.controllers import PID
from rtcbook.tuning.designs import equal_zeros, integrator, phase_needed, pi
from rtcbook.tuning.margins import as_tf, check_loop


def design(L, wc, kind="pidf", pm=60.0):
    P = complex(np.squeeze(L(1j * wc)))
    theta = phase_needed(P, pm)
    first = equal_zeros(P, wc, theta, 3.0 if kind == "pidf" else None)
    return first or pi(P, wc, theta) or integrator(P, wc, theta)


def poles(C, L, gain=1.0):
    return ct.poles(ct.feedback(gain * C.tf * L, 1))


STABLE = [(n, L, wc, k) for n, L, wc in CASES for k in ("pidf", "pid")
          if (C := design(L, wc, k)) is not None and np.all(poles(C, L).real < 0)]


def test_enough_cases():
    assert len(STABLE) == 60  # all but reson at 0.5 and osc at 2, for each kind


@pytest.mark.parametrize("name, L, wc, kind", STABLE, ids=lambda v: str(v) if isinstance(v, (str, float)) else "")
def test_gain_limits_are_where_the_closed_loop_goes_unstable(name, L, wc, kind):
    C = design(L, wc, kind)
    check = check_loop(C, L, wc)
    assert check.stable
    assert check.gain_down < 1 < check.gain_up
    for limit, inside, outside in [(check.gain_up, 0.999, 1.001), (check.gain_down, 1.001, 0.999)]:
        if np.isfinite(limit) and limit > 0:
            assert np.all(poles(C, L, limit * inside).real < 0)
            assert np.any(poles(C, L, limit * outside).real > 0)
    if not np.isfinite(check.gain_up):
        assert np.all(poles(C, L, 1e3).real < 0)


@pytest.mark.parametrize("name, L, wc, kind", STABLE, ids=lambda v: str(v) if isinstance(v, (str, float)) else "")
def test_peaks_agree_with_a_dense_grid(name, L, wc, kind):
    C = design(L, wc, kind)
    check = check_loop(C, L, wc)
    loop = (C.tf * L)(1j * wc * np.logspace(-4, 5, 200001))
    assert check.Ms == pytest.approx(np.max(np.abs(1 / (1 + loop))), rel=1e-4)
    assert check.Mt == pytest.approx(np.max(np.abs(loop / (1 + loop))), rel=1e-4)


@pytest.mark.parametrize("name, L, wc", CASES, ids=lambda v: str(v) if isinstance(v, (str, float)) else "")
def test_ms_agrees_with_python_control_when_the_loop_rolls_off(name, L, wc):
    C = design(L, wc)
    if C is None or not check_loop(C, L, wc).stable:
        pytest.skip("no stable design here")
    sm = ct.stability_margins(C.tf * L)[2]
    assert check_loop(C, L, wc).Ms == pytest.approx(max(1.0, 1 / sm), rel=1e-5)


def test_infinite_frequency_counts():
    """An unfiltered PID on a plant with relative degree 1 has a loop gain
    that levels off. python-control's margins leave that limit out."""
    L = PLANTS["nmp"][0]
    C = design(L, 0.5, "pid")
    check = check_loop(C, L, 0.5)
    assert ct.stability_margins(C.tf * L)[0] == np.inf
    assert check.gain_up == pytest.approx(2.53, abs=0.01)
    assert check.high_frequency_gain == pytest.approx(1 / check.gain_up)
    check = check_loop(design(L, 1.0, "pid"), L, 1.0)
    assert check.gain_up == pytest.approx(1.12, abs=0.01)
    assert check.Ms == pytest.approx(9.1, abs=0.1)


def test_improper_loop():
    L = ct.tf([1, 2], [1, 1])  # direct feedthrough
    check = check_loop(PID(1.0, 1.0, 1.0, 0.0, "pid"), L, 1.0)
    assert check.high_frequency_gain == np.inf


def test_narrow_resonance_is_found():
    w0, zeta = 37.0, 1e-4
    L = ct.tf([1], [1, 0]) * ct.tf([w0**2], [1, 2 * zeta * w0, w0**2])
    C = PID(0.005, 1e-5, 0.0, 0.0, "pi")
    near = (C.tf * L)(1j * w0 * (1 + np.linspace(-0.01, 0.01, 400001)))
    check = check_loop(C, L, 0.005)
    assert check.Ms == pytest.approx(np.max(np.abs(1 / (1 + near))), rel=1e-6)
    assert check.Ms > 1.5


def test_crossovers_are_listed_in_order():
    L = ct.tf([1], [1, 0.2, 1])
    C = PID(0.5, 0.05, 0.0, 0.0, "pi")
    check = check_loop(C, L, 1.0)
    w = [f for f, _ in check.crossovers]
    assert len(w) == 3 and w == sorted(w)
    for f, pm in check.crossovers:
        value = complex(np.squeeze((C.tf * L)(1j * f)))
        assert abs(value) == pytest.approx(1, rel=1e-6)
        assert pm == pytest.approx(np.remainder(np.degrees(np.angle(value)), 360) - 180, abs=1e-5)
    assert abs(check.phase_margin) == min(abs(pm) for _, pm in check.crossovers)
    assert (check.phase_margin_frequency, check.phase_margin) in check.crossovers


@pytest.mark.parametrize("scale", [1e-5, 1e5])
def test_frequency_scale_does_not_matter(scale):
    base, wc = PLANTS["fourpole"]
    num, den = (np.atleast_1d(c[0][0]) for c in ct.tfdata(base))
    fast = ct.tf(num / scale ** np.arange(len(num))[::-1], den / scale ** np.arange(len(den))[::-1])
    a, b = check_loop(design(base, 1.0), base, 1.0), check_loop(design(fast, scale), fast, scale)
    assert (b.Ms, b.Mt, b.gain_up) == pytest.approx((a.Ms, a.Mt, a.gain_up), rel=1e-6)
    assert b.phase_margin_frequency == pytest.approx(scale * a.phase_margin_frequency)


@pytest.mark.parametrize("name", ["motor", "lag8", "dtl", "fourpole"])
def test_state_space_conversion_leaves_no_false_zeros(name):
    L, (wc, _) = PLANTS[name]
    clean = as_tf(ct.tf2ss(L), wc)
    num, den = (np.atleast_1d(c[0][0]) for c in ct.tfdata(clean))
    num0, den0 = (np.atleast_1d(c[0][0]) for c in ct.tfdata(L))
    assert len(num) == len(num0) and len(den) == len(den0)
    C = design(L, wc, "pid")
    assert check_loop(C, clean, wc).high_frequency_gain == pytest.approx(check_loop(C, L, wc).high_frequency_gain)


def test_no_warnings_leak():
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        for name, L, wc, kind in STABLE:
            check_loop(design(L, wc, kind), L, wc)
