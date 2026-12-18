import control as ct
import numpy as np
import pytest

from rtcbook import PID, parameters, pidtune


def margins(C, L):
    _gm, pm, _sm, _wcg, wcp, _wsm = ct.stability_margins(C.tf * L)
    return wcp, pm


@pytest.fixture
def position_loop():
    """8.5's plant: motor position from armature voltage, example T1a set."""
    p = parameters("T1a", examples=True)
    return ct.tf([p.Ka * p.Km], [p.J, p.B, 0])


@pytest.mark.parametrize("pm", [55.0, 60.0, 64.5])
def test_pidf_crosses_over_at_wc_with_the_margin(position_loop, pm):
    C = pidtune(position_loop, "PIDF", 50.0, pm)
    wcp, got = margins(C, position_loop)
    assert wcp == pytest.approx(50.0, rel=1e-6)
    assert got == pytest.approx(pm, abs=1e-6)
    assert C.kind == "pidf" and C.Tf == pytest.approx(1 / 150)


def test_pidf_places_the_integral_zero_and_filter_pole_by_ratio(position_loop):
    C = pidtune(position_loop, "PIDF", 50.0, placement="fixed-ratios", integral_ratio=20.0, filter_ratio=2.7)
    zeros = np.sort(np.real(ct.zeros(C.tf)))
    poles = np.sort(np.real(ct.poles(C.tf)))
    assert np.min(np.abs(zeros + 50.0 / 20.0)) < 1e-9
    assert poles == pytest.approx([-2.7 * 50.0, 0.0], abs=1e-9)


def test_matches_matlab_8_5_design_rise_time_and_initial_effort(position_loop):
    # MATLAB's pidtune for 8.5 crosses over at 50 rad/s with a 64.5 degree
    # margin and its filter pole at 135.3 rad/s; its step response has a
    # 25.9 ms rise time and u(0+) = 18.8 V per rad of reference.
    C = pidtune(position_loop, "PIDF", 50.0, 64.5, filter_ratio=135.3 / 50.0)
    t = np.linspace(0, 0.5, 20001)
    T = ct.feedback(C.tf * position_loop, 1)
    U = ct.feedback(C.tf, position_loop)
    info = ct.step_info(T, T=t, RiseTimeLimits=(0.1, 0.9))
    assert info["RiseTime"] == pytest.approx(0.0259, abs=0.0005)
    assert ct.step_response(U, t).outputs[1] == pytest.approx(18.8, abs=0.2)


def test_parallel_gains_are_the_transfer_function(position_loop):
    C = pidtune(position_loop, "pidf", 50.0)
    s = ct.tf("s")
    by_gains = C.Kp + C.Ki / s + C.Kd * s / (C.Tf * s + 1)
    w = np.array([0.1, 5.0, 50.0, 500.0])
    assert C.tf(1j * w) == pytest.approx(by_gains(1j * w))


def test_pi_on_a_first_order_plant():
    L = ct.tf([2.0], [0.1, 1.0])
    C = pidtune(L, "PI", 20.0, 60.0)
    wcp, pm = margins(C, L)
    assert (wcp, pm) == (pytest.approx(20.0, rel=1e-6), pytest.approx(60.0, abs=1e-6))
    assert C.Kd == 0 and C.Tf == 0 and str(C).startswith("PI: ")


def test_pid_without_filter(position_loop):
    C = pidtune(position_loop, "PID", 50.0)
    wcp, pm = margins(C, position_loop)
    assert (wcp, pm) == (pytest.approx(50.0, rel=1e-6), pytest.approx(60.0, abs=1e-6))
    assert C.Tf == 0 and "Tf" not in str(C)


def test_impossible_margin_is_an_error(position_loop):
    with pytest.raises(ValueError, match="a PIDF can add 56.3° at most"):
        pidtune(position_loop, "PIDF", 50.0, 89.0, filter_ratio=1.5)
    with pytest.raises(ValueError, match="PI controller.*Ask for a PIDF"):
        pidtune(position_loop, "PI", 50.0)  # a double integrator-like plant


@pytest.mark.parametrize("bad", [{"kind": "lead"}, {"kind": None}, {"pm": 0.0}, {"pm": 95.0},
                                 {"wc": np.nan}, {"wc": np.inf}, {"wc": -1.0},
                                 {"placement": "fixed-ratios", "integral_ratio": 0.0}, {"placement": "best"},
                                 {"filter_ratio": 0.0}, {"filter_ratio": -3.0}])
def test_bad_arguments(position_loop, bad):
    kw = {"kind": "PIDF", "wc": 50.0} | bad
    with pytest.raises(ValueError):
        pidtune(position_loop, **kw)


def test_discrete_loop_is_refused(position_loop):
    with pytest.raises(ValueError, match="continuous"):
        pidtune(ct.c2d(position_loop, 0.005), "PIDF", 50.0)


def test_pid_is_exported():
    assert PID.__name__ == "PID"


def test_loop_phase_below_minus_180_at_low_frequency():
    # 1/(s^2 (s + 1)): the phase is below -180 degrees at every frequency;
    # the design exists (a PID adds enough phase at 0.1 rad/s).
    L = ct.tf([1], [1, 1, 0, 0])
    C = pidtune(L, "PID", 0.1, 60.0)
    wcp, pm = margins(C, L)
    assert (wcp, pm) == (pytest.approx(0.1, rel=1e-6), pytest.approx(60.0, abs=1e-6))


def test_state_space_loop(position_loop):
    C = pidtune(ct.tf2ss(position_loop), "PIDF", 50.0)
    assert margins(C, position_loop)[1] == pytest.approx(60.0, abs=1e-6)


@pytest.mark.parametrize("L", [ct.tf([1, 0, 100], [1, 3, 2, 5]), ct.tf([1], [1, 0, 100])])
def test_pole_or_zero_at_jwc(L):
    with pytest.raises(ValueError, match="pole or a zero"):
        pidtune(L, "PIDF", 10.0)


@pytest.mark.parametrize("L", [2.0, ct.tf([[[1]], [[1]]], [[[1, 1]], [[1, 2]]])])
def test_not_a_siso_system(L):
    with pytest.raises(ValueError, match="single-input"):
        pidtune(L, "PI", 1.0)


def test_unstable_closed_loop_is_an_error():
    # A lightly damped resonance above wc: the PI design's loop is unstable.
    L = ct.tf([1], [1, 0]) * ct.tf([1e4], [1, 0.5, 1e4])
    with pytest.raises(ValueError, match="unstable"):
        pidtune(L, "PI", 3.0, 60.0)


@pytest.mark.parametrize("kind, expect", [("pi", ([1.0, 2.0], [1.0, 0.0])),
                                          ("PID", ([3.0, 1.0, 2.0], [1.0, 0.0]))])
def test_pid_tf_by_kind(kind, expect):
    C = PID(1.0, 2.0, 3.0, 0.0, kind)
    num, den = ct.tfdata(C.tf)
    assert np.allclose(np.trim_zeros(num[0][0], "f"), expect[0])
    assert np.allclose(den[0][0], expect[1])
    assert C.kind == kind.lower()


def test_pid_kind_is_checked():
    with pytest.raises(ValueError):
        PID(1.0, 2.0, 3.0, 0.1, "lead")
