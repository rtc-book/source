"""pidtune as a whole: which type it returns, what it promises, what it says."""
import doctest
import re
import warnings

import control as ct
import numpy as np
import pytest
from plants import CASES, PLANTS

import rtcbook
from rtcbook import PID, parameters, pidtune
from rtcbook.tuning import TunedPID, check_loop, load_error, tune
from rtcbook.tuning.noise import Program


def quiet(*args, **kwargs):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        return pidtune(*args, **kwargs)


def attempt(*args, **kwargs):
    try:
        return quiet(*args, **kwargs)
    except ValueError:
        return None


@pytest.fixture
def motor():
    p = parameters("T1a", examples=True)
    return ct.tf([p.Ka * p.Km], [p.J, p.B, 0])


# --- which type comes back ------------------------------------------------

@pytest.mark.parametrize("kind, simpler", [
    ("PIDF", {("lag1", 1.0): "pi", ("lag4", 0.2): "pi", ("lag8", 0.1): "pi", ("nmp2", 0.1): "i"}),
    ("PID", {("nmp2", 0.1): "i"}),
])
def test_types_returned_for_the_16_plants(kind, simpler):
    refused = {("reson", 0.5), ("osc", 0.3), ("osc", 2.0)}
    for name, L, wc in CASES:
        C = attempt(L, kind, wc)
        expect = None if (name, wc) in refused else simpler.get((name, wc), kind.lower())
        assert (C and C.kind) == expect, (name, wc)


def test_pi_request_never_becomes_a_pid(motor):
    for name, L, wc in CASES:
        C = attempt(L, "PI", wc)
        assert C is None or C.kind in ("pi", "i"), (name, wc)


def test_integrator_has_more_margin_than_asked():
    C = quiet(PLANTS["nmp2"][0], "PIDF", 0.1)
    assert C.kind == "i" and C.phase_margin == pytest.approx(61.6, abs=0.05)
    assert C.citation == "Åström & Murray (2004), eq. 8.13"
    assert any("above the 60° asked for" in note for note in C.notes)


# --- what every design promises -------------------------------------------

def random_plant(rng):
    """A proper plant with one to five poles: lags, integrators, unstable
    poles and resonances, and zeros in either half plane."""
    poles, zeros = [], []
    for _ in range(rng.integers(1, 4)):
        what = rng.choice(["lag", "lag", "integrator", "unstable", "resonance"])
        w = 10 ** rng.uniform(-1, 1)
        if what == "resonance":
            z = 10 ** rng.uniform(-2, 0)
            poles += [complex(-z * w, w * np.sqrt(1 - z * z)), complex(-z * w, -w * np.sqrt(1 - z * z))]
        else:
            poles.append({"lag": -w, "integrator": 0.0, "unstable": w}[what])
    if poles.count(0.0) > 2:
        poles = [p for p in poles if p != 0.0] + [0.0, 0.0]
    for _ in range(rng.integers(0, len(poles))):
        zeros.append(10 ** rng.uniform(-1, 1.5) * rng.choice([-1, -1, 1]))
    num = np.real(np.poly(zeros)) if zeros else np.array([1.0])
    if num[-1] < 0:
        num = -num
    return ct.tf(10 ** rng.uniform(-1, 1) * np.atleast_1d(num), np.real(np.poly(poles)))


@pytest.mark.parametrize("kind", ["PI", "PID", "PIDF"])
@pytest.mark.parametrize("placement", ["equal-zeros", "fixed-ratios"])
def test_promises_on_random_plants(kind, placement):
    """Checked without the tuner's own analysis: poles from a feedback
    connection, and crossovers from a dense frequency grid."""
    rng = np.random.default_rng(1083)
    designs = 0
    for _ in range(300):
        L, wc, pm = random_plant(rng), 10 ** rng.uniform(-1.5, 1.5), rng.uniform(30, 75)
        C = attempt(L, kind, wc, pm, placement=placement)
        if C is None:
            continue
        designs += 1
        loop = C.tf * L
        at_wc = complex(np.squeeze(loop(1j * wc)))
        assert abs(at_wc) == pytest.approx(1, rel=1e-6)
        margin = np.degrees(np.angle(-at_wc))
        if C.kind == "i":
            assert margin >= pm - 1e-6
        else:
            assert margin == pytest.approx(pm, abs=1e-5)
            # Feedback Systems, exercise 12.18
            assert abs(1 / (1 + at_wc)) == pytest.approx(1 / (2 * np.sin(np.radians(pm) / 2)), rel=1e-5)
        assert np.all(ct.poles(ct.feedback(loop, 1)).real < 0)
        w = wc * np.logspace(-4, 4, 40001)
        h = loop(1j * w)
        for i in np.flatnonzero(np.diff(np.sign(np.abs(h) - 1))):
            assert abs(np.degrees(np.angle(-h[i]))) > pm - 1.0
        assert abs(h[-1]) < 1
        # Garpinger (2015), p. 64: the margins that Ms guarantees
        assert C.gain_up == np.inf or C.gain_up * (C.Ms - 1) >= C.Ms * (1 - 1e-6)
        assert abs(C.phase_margin) >= 2 * np.degrees(np.arcsin(1 / (2 * C.Ms))) - 1e-6
    assert designs >= 60


def load_error(C, L):
    """The integrated absolute error after a unit load step."""
    G = ct.feedback(L, C.tf)
    slowest = np.min(np.abs(ct.poles(G).real))
    t = np.linspace(0, 12 / slowest, 20001)
    return np.trapezoid(np.abs(ct.step_response(G, t).outputs), t)


def test_pidf_rejects_loads_at_least_as_well_as_a_pi():
    compared = 0
    for name, L, wc in CASES:
        F, I = attempt(L, "PIDF", wc), attempt(L, "PI", wc)
        if F and I and (F.kind, I.kind) == ("pidf", "pi") and F.Ms <= 2:
            compared += 1
            assert load_error(F, L) <= 1.005 * load_error(I, L), (name, wc)
    assert compared >= 15


@pytest.mark.parametrize("scale", [1e-4, 1e5])
def test_frequency_scale(scale):
    slow = quiet(PLANTS["fourpole"][0], "PIDF", 1.0)
    num, den = (np.atleast_1d(c[0][0]) for c in ct.tfdata(PLANTS["fourpole"][0]))
    L = ct.tf(num, den / scale ** np.arange(len(den))[::-1])
    C = quiet(L, "PIDF", scale)
    assert (C.Kp, C.Ki, C.Kd, C.Tf) == pytest.approx((slow.Kp, slow.Ki * scale, slow.Kd / scale, slow.Tf / scale))


@pytest.mark.parametrize("kind", ["PI", "PID", "PIDF"])
def test_state_space_gives_the_same_design(kind):
    for name, L, wc in CASES:
        a, b = attempt(L, kind, wc), attempt(ct.tf2ss(L), kind, wc)
        assert (a and a.kind) == (b and b.kind), (name, wc)
        if a:
            assert (b.Kp, b.Ki, b.Kd, b.Tf) == pytest.approx((a.Kp, a.Ki, a.Kd, a.Tf), rel=1e-5, abs=1e-12)
            assert b.Ms == pytest.approx(a.Ms, rel=1e-5)


# --- warnings and notes ---------------------------------------------------

def test_the_books_designs_raise_no_warning(motor):
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        for wc, pm in [(50.0, 60.0), (2 * np.pi * 10, 60.0), (40.0, 60.0), (50.0, 64.5)]:
            C = pidtune(motor, "PIDF", wc, pm)
            assert C.kind == "pidf" and C.Ms < 1.3
            assert len(C.notes) == 1 and "Åström (2002)" in C.notes[0]


def test_simpler_type_warns():
    with pytest.warns(UserWarning, match="a PIDF can't lag by more than 71.6°, so this is a PI") as record:
        C = pidtune(PLANTS["lag1"][0], "PIDF", 1.0)
    assert len(record) == 1 and record[0].filename == __file__
    assert C.kind == "pi" and C.requested == "pidf" and str(C).startswith("PI: ")
    assert "Asked for a PIDF, got a PI" in C.report()


def test_high_ms_warns():
    with pytest.warns(UserWarning, match=r"Ms is 2\.\d\d.*Garpinger \(2015\)") as record:
        C = pidtune(PLANTS["lag8"][0], "PIDF", 0.2)
    assert len(record) == 1 and C.Ms > 2 and C.kind == "pidf"


def test_ms_just_above_the_limit_warns():
    with pytest.warns(UserWarning, match=r"Ms is 2\.08"):
        pidtune(PLANTS["lag8"][0], "PIDF", 0.15)


def test_high_mt_is_noted():
    """Garpinger's range is for both peaks. Mt alone gets a note."""
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        C = pidtune(PLANTS["unst"][0], "PID", 1.32)
    assert C.Ms < 2 < C.Mt
    assert any(note.startswith("Mt is 2.82; Garpinger (2015)") for note in C.notes)


def test_note_when_a_pi_would_do(motor):
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        C = pidtune(PLANTS["intlag"][0], "PIDF", 20.0)
    assert [n for n in C.notes if n.startswith("a PI would also meet the margin")]
    assert not [n for n in pidtune(motor, "PIDF", 50.0).notes if "PI would" in n]


def test_note_is_true_about_noise():
    """The PIDF's gain at high frequency is never below the PI's."""
    for name, L, wc in CASES:
        F, I = attempt(L, "PIDF", wc), attempt(L, "PI", wc)
        if F and I and (F.kind, I.kind) == ("pidf", "pi"):
            assert F.Kp + F.Kd / F.Tf >= I.Kp, (name, wc)


# --- errors ---------------------------------------------------------------

def test_errors_explain_themselves(motor):
    with pytest.raises(ValueError, match="integral_ratio applies only to"):
        pidtune(motor, "PIDF", 50.0, integral_ratio=10.0)
    with pytest.raises(ValueError, match="a PIDF can add 71.6° at most"):
        pidtune(PLANTS["osc"][0], "PIDF", 2.0)
    with pytest.raises(ValueError, match="an integrator gives an unstable closed loop"):
        pidtune(PLANTS["reson"][0], "PIDF", 0.5)
    with pytest.raises(ValueError, match=r"an integrator has only a 11.2° margin at its other crossover"):
        pidtune(PLANTS["osc"][0], "PIDF", 0.3)


def test_lag_that_no_type_has():
    with pytest.raises(ValueError, match="the controller must lag by 112.4°: a PI can't lag by more than 90.0°"):
        pidtune(PLANTS["reson"][0], "PI", 0.5)


def test_margin_has_no_slack():
    """The integrator's other crossover has an 11.2° margin."""
    with pytest.raises(ValueError, match="an integrator has only a 11.2° margin"):
        pidtune(PLANTS["osc"][0], "PI", 0.3, 12.0)
    assert quiet(PLANTS["osc"][0], "PI", 0.3, 11.0).kind == "i"


def test_pole_or_zero_at_the_crossover():
    """Rounding must not turn a pole at j wc into a plant with a huge gain."""
    for w in np.arange(1, 100) / 10:
        for L in (ct.tf([1], [1, 0, round(w * w, 4)]), ct.tf([1, 0, round(w * w, 4)], [1, 2, 1])):
            for kind in ("PI", "PID", "PIDF"):
                with pytest.raises(ValueError, match="L has a pole or a zero at j"):
                    pidtune(L, kind, w)
    s = ct.tf("s")
    with pytest.raises(ValueError, match="L has a pole or a zero at j1;"):
        pidtune((s + 2) / ((s + 1) * (s**2 + 1) * (s**2 + 0.2 * s + 1)), "PID", 1.0)


@pytest.mark.parametrize("L, pole", [
    (ct.tf([1], [1, 0, 4]) * ct.tf([1, 0, 4], [1, 4, 4]), "undamped pole at s = ±2j"),
    (ct.ss([[0, 1, 0], [-4, 0, 0], [0, 0, -1]], [[0], [0], [1]], [[1, 0, 1]], [[0]]), "undamped pole at s = ±2j"),
    (ct.tf([1, 0, 1], np.polymul(np.polymul([1, 0, 1], [1, 0, 1]), [1, 0, 9])), "undamped pole at s = ±1j"),
    (ct.tf([1, 0, 4], np.polymul(np.polymul([1, 0, 4], [1, 0, 4]), [1, 0, 4])), "undamped pole at s = ±2j"),
    (ct.tf([1, -3], [1, -2, -3]), "unstable pole at s = 3"),
    (ct.tf([1, -2, 5], np.polymul([1, -2, 5], [1, 1])), "unstable pole at s = 1 ± 2j"),
], ids=["notch", "hidden oscillator", "double", "triple", "unstable", "unstable pair"])
def test_hidden_mode_that_is_not_stable(L, pole):
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        for wc in (0.5, 1.0, 1.5):
            with pytest.raises(ValueError, match=f"L has a zero that cancels its {pole}"):
                pidtune(L, "PI", wc)


def test_slow_zeros_do_not_cancel_integral_action():
    s = ct.tf("s")
    for wc in (1e3, 1e4, 1e5):
        assert quiet((s + 1)**3 / (s * (s + 10)**3), "PI", wc).stable
    assert quiet(ct.tf([1, 1e-5], [1, 1, 0]), "PI", 1.0).stable


def test_fixed_ratios_must_leave_the_integral_zero_below_the_filter():
    s = ct.tf("s")
    L = 1 / ((s + 1) * (0.1 * s + 1))
    with pytest.raises(ValueError, match="integral_ratio \\* filter_ratio must be above 1"):
        pidtune(L, "PIDF", 5.0, placement="fixed-ratios", integral_ratio=0.2)
    for ratio in (0.4, 1.0, 10.0):
        C = attempt(L, "PIDF", 5.0, placement="fixed-ratios", integral_ratio=ratio)
        assert C is None or C.Kd >= 0
    assert quiet(L, "PID", 5.0, placement="fixed-ratios", integral_ratio=0.2).Kd > 0


def test_plant_that_cancels_integral_action():
    for L in (ct.tf([1, 0], [1, 2, 1]), ct.tf2ss(ct.tf([1, 0], [1, 2, 1])), ct.tf([1, 0], [1, 1, 0])):
        with pytest.raises(ValueError, match="cancels the controller's integral action"):
            pidtune(L, "PI", 0.5)


def test_negative_gain_is_pointed_out(motor):
    with pytest.raises(ValueError, match="tune -L and negate the gains"):
        pidtune(-motor, "PIDF", 50.0)
    with pytest.raises(ValueError) as error:
        pidtune(PLANTS["osc"][0], "PIDF", 2.0)
    assert "negate" not in str(error.value)


def test_loop_gain_must_end_below_one():
    """On a plant with direct feedthrough, an unfiltered PID's loop gain grows
    without limit. The tuner falls back to a PI there."""
    L = ct.tf([0.1, 1], [1, 1])
    with pytest.warns(UserWarning, match="a PID has a loop gain of 1 or more at high frequency.*so this is a PI"):
        C = pidtune(L, "PID", 2.0)
    assert C.kind == "pi" and C.check.high_frequency_gain < 1
    # A finite gain above 1 is as bad, though this loop is stable with every margin above 45°.
    with pytest.raises(ValueError, match="a PI has a loop gain of 1 or more at high frequency, so any extra delay"):
        pidtune(ct.tf([2.4, 0.336, 1.32], [1, 1.46, 0.16]), "PI", 0.5, 45.0)


def test_advice_to_add_a_filter_only_where_there_is_none():
    for kind, advice in [("PID", True), ("PIDF", False)]:
        with pytest.raises(ValueError) as error:
            pidtune(ct.tf([-1], [1]), kind, 1.0)
        assert ("a PIDF's filter can prevent this" in str(error.value)) == advice


def test_plants_that_cannot_be_tuned(motor):
    data, two = ct.frd(motor, np.logspace(0, 3, 50)), ct.ss(-np.eye(2), np.eye(2), np.eye(2), np.zeros((2, 2)))
    for L in (data, two):
        with pytest.raises(ValueError, match="single-output transfer function or state-space model"):
            pidtune(L, "PI", 50.0)
    for zero in (ct.tf([0], [1]), ct.ss([[-1]], [[1]], [[0]], [[0]], remove_useless_states=False)):
        with pytest.raises(ValueError, match="L is zero"):
            pidtune(zero, "PI", 1.0)


# --- the result -----------------------------------------------------------

def test_report(motor):
    C = pidtune(motor, "PIDF", 50)
    assert C.report() == """\
Asked for a PIDF, got a PIDF: the controller must add 59.4° at 50 rad/s.
Crossover 50 rad/s, phase margin 60.0°, Ms 1.25, Mt 1.19, stable
The loop goes unstable if its gain falls by a factor of 22.2.
Fast noise: a sudden measurement error of 1 moves the output by 20.5 (Mn)
Note: Åström (2002) gives about 50° as the most lead to expect from derivative action, \
and this needs 59.4°; watch the measurement noise
Method: two equal zeros (Ti = 4 Td), filter pole at 3 wc
Sources: Åström & Hägglund (1984), eqs. 9-12; Ziegler & Nichols (1942)"""


def test_report_lists_other_crossovers():
    L = ct.tf([1, 0.1, 25], [1, 1]) * ct.tf([1], [1, 0.4, 100]) * ct.tf([8], [1, 0])
    for wc in (0.2, 0.5, 1.0, 2.0):
        C = attempt(L, "PI", wc, 45)
        if C and len(C.crossovers) > 1:
            assert "Other crossovers: " in C.report()
            return
    pytest.fail("no design with several crossovers; pick another plant")


def test_result_is_a_pid_and_carries_its_sources(motor):
    C = pidtune(motor, "PIDF", 50)
    assert isinstance(C, TunedPID) and isinstance(C, PID)
    assert (C.requested, C.wc, C.target_margin, C.placement) == ("pidf", 50.0, 60.0, "equal-zeros")
    assert C.stable and C.crossovers == ((pytest.approx(50), pytest.approx(60)),)
    assert [r.year for r in C.references] == [1984, 1942]
    assert repr(C).startswith("TunedPID(Kp=1.42") and len(repr(C)) < 130


def test_020_design_is_still_available(motor):
    C = pidtune(motor, "PIDF", 50, placement="fixed-ratios")
    assert str(C) == "PIDF: Kp = 1.42781, Ki = 3.84495, Kd = 0.127371, Tf = 0.00666667"
    assert C.method == "integral zero at wc/10, filter pole at 3 wc"


def test_docstring_example():
    result = doctest.testmod(tune)
    assert result.failed == 0 and result.attempted > 0
    assert rtcbook.__version__ == "0.6.0"


# --- without a crossover --------------------------------------------------

@pytest.fixture
def delayed_motor(motor):
    """With the half sample that holding the output adds, for the 5 ms period
    of section 8.5."""
    return motor * ct.tf(*ct.pade(0.0025, 3))


def test_least_load_error(delayed_motor):
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        C = pidtune(delayed_motor, "PIDF")
        fast = pidtune(delayed_motor, "pidf", Ms=1.7)
    assert (C.kind, C.requested, C.Ms_limit, fast.Ms_limit) == ("pidf", "pidf", 1.4, 1.7)
    assert C.target_margin is None and C.placement is None and C.phase_needed is None
    assert max(C.Ms, C.Mt) == pytest.approx(1.4, rel=5e-3) and C.stable
    assert C.wc == C.crossovers[-1][0] == pytest.approx(1 / (3 * C.Tf), rel=1e-4)
    assert fast.iae < C.iae and fast.wc > C.wc
    assert [r.year for r in C.references] == [2008, 2009, 1998] and C.notes == ()


def test_load_error_in_both_modes():
    """So that a design for a chosen crossover can be compared with the best."""
    L = PLANTS["lag4"][0]
    best = pidtune(L, "PI", Ms=1.68)
    chosen = quiet(L, "PI", 0.3)
    assert chosen.Ms_limit is None and chosen.Ms == pytest.approx(1.68, abs=0.005)
    assert best.iae < chosen.iae < 1.5 * best.iae


def test_half_a_sample_stands_for_the_sampled_loop(motor, delayed_motor):
    """The peaks of the loop as it runs: the controller by Tustin's method, the
    plant with its input held."""
    T = 0.005
    z = np.exp(1j * T * np.geomspace(0.01, 0.999 * np.pi / T, 20_000))
    C = pidtune(delayed_motor, "PIDF")
    loop = ct.sample_system(C.tf, T, "tustin")(z) * ct.sample_system(motor, T, "zoh")(z)
    assert np.max(np.maximum(1, np.abs(loop)) / np.abs(1 + loop)) == pytest.approx(1.4, rel=0.01)
    # Section 8.5 chooses 50 rad/s, and this comes close, with less load error.
    assert C.wc == pytest.approx(40.5, abs=0.2)
    assert C.iae < 0.85 * load_error(pidtune(motor, "PIDF", 50.0), delayed_motor)


def test_report_without_a_crossover():
    C = pidtune(PLANTS["lag4"][0], "PID")
    assert C.report() == """\
Asked for a PID with peaks of S and T of at most 1.4, got a PID.
Load error (IAE) 2.136, crossover 0.4538 rad/s, phase margin 58.8°, Ms 1.40, Mt 1.11, stable
The loop goes unstable if its gain rises by a factor of 5.91.
Fast noise: without a filter, nothing limits how far it moves the output
Method: least IAE with the Nyquist curve outside the Ms and Mt circles
Sources: Garpinger & Hägglund (2008); Garpinger (2009), chapter 4"""
    assert "Ms circles, filter pole at 3 wc" not in C.report()
    assert pidtune(PLANTS["lag4"][0], "PIDF").method.endswith("circles, filter pole at 3 wc")


def test_simpler_type_without_a_crossover():
    with pytest.warns(UserWarning, match="pidtune: found no PI with less load error than an integrator, "
                                         "so this is an integrator") as caught:
        C = pidtune(PLANTS["osc"][0], "PI")
    assert len(caught) == 1 and caught[0].filename == __file__
    assert C.kind == "i" and C.Ki > 0 and "got an integrator." in C.report()


def test_arguments_of_the_two_modes(motor):
    for options, message in [
        ({"wc": 50.0, "Ms": 1.4, "placement": "equal-zeros"}, "Ms with wc asks for the least load error"),
        ({"wc": 50.0, "Ms": 1.4, "integral_ratio": 5.0}, "integral_ratio applies only to placement='fixed-ratios'"),
        ({"wc": 50.0, "Ms": 2.1}, "Ms must be above 1 and at most 2"),
        ({"wc": 50.0, "Ms": 1.4, "pm": 90.0}, "need a finite wc > 0 and 0 < pm < 90 degrees"),
        ({"wc": 0.0, "Ms": 1.4}, "need a finite wc > 0 and 0 < pm < 90 degrees"),
        ({"placement": "least-error"}, "placement applies only to"),
        ({"wc": 50.0, "placement": "best"}, "placement must be one of"),
        ({"pm": 60.0}, "pm applies only to a design for a given crossover"),
        ({"placement": "equal-zeros"}, "placement applies only to"),
        ({"integral_ratio": 10.0}, "integral_ratio applies only to"),
        ({"Ms": 1.0}, "Ms must be above 1 and at most 2"),
        ({"Ms": 2.1}, "Ms must be above 1 and at most 2"),
        ({"Ms": np.nan}, "Ms must be above 1 and at most 2"),
        ({"filter_ratio": 0}, "filter_ratio must be a finite number > 0"),
        ({"wc": 50.0, "Mn": 10.0}, "Mn applies only without wc"),
        ({"Mn": 10.0, "filter_ratio": 5.0}, "With Mn, the search finds the filter, so leave out filter_ratio"),
        ({"Mn": 0.0}, "Mn must be a finite number > 0"),
        ({"Mn": -1.0}, "Mn must be a finite number > 0"),
        ({"Mn": np.inf}, "Mn must be a finite number > 0"),
        ({"Mn": np.nan}, "Mn must be a finite number > 0"),
    ]:
        with pytest.raises(ValueError, match=message):
            pidtune(motor, "PIDF", **options)


def test_least_load_error_at_a_crossover(motor):
    simple = pidtune(motor, "PIDF", 50.0, T=0.005)
    C = pidtune(motor, "PIDF", 50.0, T=0.005, Ms=1.4)
    assert (C.wc, C.Ms_limit, C.target_margin, C.placement, C.phase_needed, C.T) == (50.0, 1.4, None, "least-error", None, 0.005)
    assert max(C.Ms, C.Mt) < 1.402 and C.iae < 0.3 * simple.iae
    program = check_loop(C, Program(motor, 0.005).plant(50.0), 50.0)
    assert max(program.Ms, program.Mt) == pytest.approx(1.4, abs=0.003)
    assert C.references[0].short == "Karimi et al. (2007)"
    # With a margin: the limit on the peaks is 2 unless it is given, and the margin 60 degrees.
    D = pidtune(motor, "PIDF", 50.0, placement="least-error")
    assert (D.Ms_limit, D.target_margin) == (2.0, 60.0) and D.phase_margin == pytest.approx(60, abs=0.01)
    E = pidtune(motor, "PIDF", 50.0, pm=55, placement="least-error", Ms=1.4)
    assert (E.Ms_limit, E.target_margin) == (1.4, 55.0) and E.phase_margin > 54.99
    assert pidtune(motor, "PIDF", 50.0, Ms=1.4, placement="least-error") == pidtune(motor, "PIDF", 50.0, Ms=1.4)


def test_report_of_the_least_load_error_at_a_crossover(motor):
    text = pidtune(motor, "PIDF", 50.0, Ms=1.4).report()
    assert text.startswith("Asked for a PIDF with a crossover at 50 rad/s and peaks of S and T of at most 1.4, got a PIDF.\nLoad error (IAE) ")
    assert "Method: least IAE at the given crossover with the Nyquist curve outside the Ms and Mt circles, filter pole at 3 wc\n" in text
    assert text.endswith("Sources: Karimi et al. (2007), section 3; Garpinger & Hägglund (2008)")
    text = pidtune(motor, "PIDF", 50.0, 60, Ms=1.4).report()
    assert "with a crossover at 50 rad/s, peaks of S and T of at most 1.4 and a phase margin of at least 60°, got" in text
    assert "outside the Ms and Mt circles and a phase margin of at least 60°, filter pole" in text


def test_note_when_the_limit_costs_much():
    L = PLANTS["lag4"][0]
    C = pidtune(L, "PIDF", 0.4, pm=60, Ms=1.7)
    simple = pidtune(L, "PIDF", 0.4)
    assert simple.iae < 0.3 * C.iae and max(simple.Ms, simple.Mt) > 1.7
    assert any(f"with equal zeros it is {simple.iae:.4g}, and the highest peak {simple.Ms:.2f}" in note for note in C.notes)
    assert not any("costs much" in note for note in pidtune(L, "PIDF", 0.4, pm=60, Ms=2).notes)


def test_no_design_at_a_crossover(motor):
    L = PLANTS["lag4"][0]
    for plant, kind, options, message in [
        (motor, "PIDF", {"wc": 80, "T": 0.005, "Ms": 1.4}, "lowest limit that works there is 1.50, so try Ms=1.53 or more, another wc, or give only Ms"),
        (motor, "PIDF", {"wc": 50, "T": 0.005, "Ms": 1.4, "pm": 70}, r"The highest margin found there is 65\.0°, so try pm=6[45] or less, another wc, or give only Ms"),
        (motor, "PIDF", {"wc": 300, "T": 0.005, "Ms": 1.4}, "and the highest allowed is 2. Try another wc"),
        (motor, "PIDF", {"wc": 1000, "T": 0.005, "Ms": 1.4}, "T = 0.005 s is too long for this crossover"),
        (motor, "PI", {"wc": 50, "Ms": 1.4}, "Ask for a PIDF, or try another wc"),
        (-motor, "PIDF", {"wc": 50, "Ms": 1.4}, "tune -L and negate the gains"),
        (L, "PI", {"wc": 1.5, "Ms": 1.4}, "A PIDF can, so ask for that"),
        (L, "PI", {"wc": 0.3, "Ms": 1.4}, "so try Ms=1.63 or more"),
    ]:
        with pytest.raises(ValueError, match="with its crossover at .*" + message):
            quiet(plant, kind, **options)
    # What the messages suggest works.
    quiet(motor, "PIDF", 80, T=0.005, Ms=1.53)
    quiet(motor, "PIDF", 50, 64, T=0.005, Ms=1.4)
    quiet(L, "PI", 0.3, Ms=1.63)
    # Without a delay the search for the crossover has no answer, so it isn't suggested.
    with pytest.raises(ValueError) as info:
        pidtune(motor, "PIDF", 50, 80, Ms=1.4)
    assert "give only Ms" not in str(info.value)


def test_errors_at_a_crossover_suggest_what_works(motor):
    """Each error gives the real reason, and a number in it works."""
    s = ct.tf("s")
    light = 100 / ((s**2 + 0.2 * s + 100) * (s + 1))
    ends_high = (s + 20) / (s - 1)  # its loop gain doesn't fall to zero
    late = ct.tf(*ct.pade(0.2, 3)) / (s - 1)
    for plant, kind, wc, options, number, then in [
        (light, "PIDF", 1, {"Ms": 1.4}, r"so try Ms=(\S+) or more", lambda x: {"Ms": x}),
        (ends_high, "PIDF", 11.5, {"Ms": 1.4}, r"so try Ms=(\S+) or more", lambda x: {"Ms": x}),
        (ends_high, "PIDF", 11.5, {"Ms": 1.16}, r"so try Ms=(\S+) or more", lambda x: {"Ms": x}),
        (1 / (s + 1), "PID", 1, {"Ms": 1.0001}, r"so try Ms=(\S+) or more", lambda x: {"Ms": x}),
        (motor, "PIDF", 50, {"pm": 80, "placement": "least-error"}, r"margin found there is 72\.\d°, so try pm=(\S+) or less",
         lambda x: {"pm": x, "placement": "least-error"}),
        (PLANTS["dtl"][0], "PIDF", 0.5, {"pm": 60, "Ms": 1.77}, r"or less, Ms=(\S+) or more", lambda x: {"pm": 60, "Ms": x}),
        (PLANTS["dtl"][0], "PIDF", 0.5, {"pm": 60, "Ms": 1.77}, r"so try pm=(\S+) or less", lambda x: {"pm": x, "Ms": 1.77}),
        (late, "PI", 2, {"Ms": 1.6, "pm": 50}, r"so try a lower pm with Ms=(\S+) or more", lambda x: {"Ms": x}),
    ]:
        with pytest.raises(ValueError, match=number) as error:
            pidtune(plant, kind, wc, **options)
        assert quiet(plant, kind, wc, **then(float(re.search(number, str(error.value))[1]))).stable


def test_crossover_that_cannot_be_the_highest():
    s = ct.tf("s")
    notch = (s**2 + 0.02 * s + 1) / (s * (s + 1) * (s**2 / 4 + 0.02 * s + 1))
    assert quiet(notch, "PIDF", 0.3, 30).stable
    with pytest.raises(ValueError, match="crossover at 0.3 rad/s that is the highest one and leaves the loop gain 3 dB down from 0.6 "):
        pidtune(notch, "PIDF", 0.3, Ms=2)


def test_simpler_type_at_a_crossover():
    L = ct.tf([1, 2], [1, 1])
    with pytest.warns(UserWarning, match="found no PID with less load error at this crossover than a PI, so this is a PI"):
        C = pidtune(L, "PID", 1.0, Ms=2)
    assert C.kind == "pi" and C.requested == "pid"


def test_state_space_plant_at_a_crossover(motor):
    C, D = (pidtune(plant, "PIDF", 50, 55, Ms=1.4, T=0.005) for plant in (motor, ct.ss(motor)))
    assert (D.Kp, D.Ki, D.Kd) == pytest.approx((C.Kp, C.Ki, C.Kd), rel=1e-3)


def test_motor_needs_its_delay(motor):
    for kind, options in (("PID", "a wc"), ("PIDF", "an Mn or a wc")):
        advice = "Include that in L, for example" if kind == "PID" else "Give the sample period T to include that"
        with pytest.raises(ValueError, match=f"L doesn't limit the gain of a {kind}: .*delay of its sampling. {advice}.*"
                                             f"Otherwise, give {options}, or ask for a PI"):
            pidtune(motor, kind)
    assert pidtune(motor, "PI").kind == "pi"
    with pytest.raises(ValueError, match=r"give an Mn or a wc\.$"):
        pidtune(PLANTS["lag1"][0], "PI")
    with pytest.raises(ValueError, match=r"Otherwise, give a wc\.$"):  # as many zeros as poles
        pidtune(ct.tf([1, 2], [1, 1]), "PIDF")


def test_negative_gain_without_a_crossover(motor):
    for L, kind in ((ct.tf([-1], [1, 1]), "PI"), (ct.tf([-1], [1, 2, 1]), "PID"), (-motor, "PIDF")):
        with pytest.raises(ValueError, match="tune -L and negate the gains"):
            pidtune(L, kind)


def test_no_robust_design():
    L = PLANTS["unst"][0] * ct.tf(*ct.pade(0.1, 3))
    with pytest.raises(ValueError, match="found no PI controller that keeps the peaks of S and T at or below 1.4. The "
                                         r"lowest peak found is 1\.\d\d, so try Ms=1\.\d+ or more") as error:
        pidtune(L, "PI")
    advice = float(str(error.value).split("Ms=")[1].split()[0])
    assert pidtune(L, "PI", Ms=advice).stable  # the advice works, and isn't too careful
    with pytest.raises(ValueError, match="found no PI"):
        pidtune(L, "PI", Ms=0.96 * advice)
    with pytest.raises(ValueError, match="and the highest limit allowed is 2. If L has a delay"):
        pidtune(PLANTS["unst"][0] * ct.tf(*ct.pade(0.5, 4)), "PI")
    with pytest.raises(ValueError, match="tune -L and negate the gains"):
        pidtune(-PLANTS["lag3"][0], "PI")
    with pytest.raises(ValueError, match="A PIDF can, so ask for that"):  # a PI can't stabilize a double integrator
        pidtune(ct.tf([1], [1, 0, 0]) * ct.tf(*ct.pade(0.1, 3)), "PI")


def test_plants_refused_in_both_modes(motor):
    for L, message in [
        (ct.tf([1, 0], [1, 2, 1]), "cancels the controller's integral action"),
        (ct.tf([1, -3], [1, -2, -3]), "unstable pole at s = 3"),
        (ct.tf([1], [1, 0.5], 0.1), "L is discrete"),
        (ct.tf([0], [1]), "L is zero"),
    ]:
        with pytest.raises(ValueError, match=message):
            pidtune(L, "PI")


def test_state_space_plant_without_a_crossover(delayed_motor):
    """Nothing says which frequencies matter, and the gain is low."""
    for gain in (1.0, 1e-8):
        L = gain * delayed_motor
        C, D = pidtune(L, "PID"), pidtune(ct.tf2ss(L), "PID")
        assert (C.Kp, C.Ki, C.Kd) == pytest.approx((D.Kp, D.Ki, D.Kd), rel=5e-3)
        assert C.iae == pytest.approx(D.iae, rel=1e-4)


# --- with a limit on the noise --------------------------------------------

def test_report_with_a_noise_limit(delayed_motor):
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        C = pidtune(delayed_motor, "PIDF", Mn=14.1)
    assert (C.kind, C.Mn_limit, C.Ms_limit) == ("pidf", 14.1, 1.4)
    assert C.Mn == C.Kp + C.Kd / C.Tf == pytest.approx(14.1)
    assert C.notes == () and [r.year for r in C.references] == [2008, 2009, 1998, 2012, 2015]
    lines = C.report().splitlines()
    assert lines[0] == "Asked for a PIDF with peaks of S and T of at most 1.4 and an Mn of at most 14.1, got a PIDF."
    assert lines[1].startswith("Load error (IAE) 0.1353, crossover 38.")
    assert lines[3] == "Fast noise: a sudden measurement error of 1 moves the output by 14.1 (Mn)"
    assert lines[4] == ("Method: least IAE with the Nyquist curve outside the Ms and Mt circles and Kp + Kd/Tf at most 14.1, "
                        "filter found by the search")
    assert lines[5] == ("Sources: Garpinger & Hägglund (2008); Garpinger (2009), chapter 4; Šekara & Mataušek (2012), eq. 4; "
                        "Garpinger (2015), eq. 3.12")


@pytest.mark.parametrize("name, kind, options, gains", [
    ("motor", "PIDF", {"wc": 50.0, "pm": 60.0}, (1.42771919, 3.85785724, 0.127376694, 0.00666666667)),
    ("lag4", "PI", {"wc": 0.2, "pm": 60.0}, (0.28430751, 0.20871299, 0, 0)),
    ("lag3", "PID", {"wc": 0.8, "pm": 60.0}, (2.09505596, 0.898992551, 1.22060508, 0)),
    ("lag4", "PIDF", {"Ms": 1.4}, (0.447819379, 0.311401921, 0.875877192, 1.29992962)),
    ("lag4", "PID", {"Ms": 1.8}, (1.98575404, 0.823234852, 2.48269821, 0)),
    ("unst", "PIDF", {"Ms": 1.8}, (5.14232238, 9.96087672, 0.165649006, 0.0615305768)),
    ("osc", "PIDF", {"Ms": 1.8}, (0.000442734369, 0.301500764, 0.642368757, 0.30827709)),
    ("intlag", "PI", {"Ms": 1.4}, (2.73293822, 3.37167456, 0, 0)),
])
def test_designs_without_a_noise_limit_are_those_of_040(name, kind, options, gains):
    C = quiet(PLANTS[name][0] * (ct.tf(*ct.pade(0.1, 3)) if options.get("Ms") else 1), kind, **options)
    assert (C.Kp, C.Ki, C.Kd, C.Tf) == pytest.approx(gains, rel=1e-6)


def test_every_design_tells_its_noise_gain(motor, delayed_motor):
    C = pidtune(motor, "PIDF", 50)
    assert C.Mn == pytest.approx(20.534, abs=0.001) and C.Mn_limit is None
    assert pidtune(delayed_motor, "PIDF").Mn == pytest.approx(14.147, abs=0.01)
    C = quiet(PLANTS["lag4"][0], "PI", 0.3)
    assert C.Mn == C.Kp and "moves the output by 0.712 (Mn)" in C.report()
    C = quiet(PLANTS["osc"][0], "PI")
    assert C.kind == "i" and C.Mn == 0 and "Fast noise: an integrator doesn't pass it on (Mn is 0)" in C.report()


def test_noise_limit_that_only_a_simpler_type_needs():
    L = PLANTS["lag4"][0]
    with pytest.warns(UserWarning, match="found no PIDF with less load error than a PI, so this is a PI") as caught:
        C = pidtune(L, "PIDF", Mn=0.1)
    assert len(caught) == 1 and C.kind == "pi" and C.Mn <= 0.1 * (1 + 1e-9)
    assert C.method.endswith("circles and Kp at most 0.1")


def test_noise_limit_and_an_unfiltered_pid():
    with pytest.raises(ValueError, match="Mn can't limit a PID without a filter. Ask for a PIDF"):
        pidtune(PLANTS["lag4"][0], "PID", Mn=5.0)


def test_noise_limit_on_a_plant_that_does_not_limit_the_gain(motor, delayed_motor):
    """There is a best design, but the real loop has a delay."""
    C = pidtune(motor, "PIDF", Mn=14.1)
    assert len(C.notes) == 1 and "L itself doesn't limit the gain" in C.notes[0] and "Give the sample period T" in C.notes[0]
    real = check_loop(C, delayed_motor, C.wc)
    assert max(real.Ms, real.Mt) > 1.1 * 1.4  # so the note is deserved
    with pytest.raises(ValueError, match="as many zeros as poles"):
        pidtune(ct.tf([1, 2], [1, 1]), "PIDF", Mn=5.0)
    # At a strict limit a filter at 3 times the crossover would limit the gain, but here the filter is free.
    assert len(pidtune(motor, "PIDF", Ms=1.2, Mn=56.0).notes) == 1
    assert pidtune(delayed_motor, "PIDF", Ms=1.2, Mn=56.0).notes == ()


def test_noise_limit_too_low_for_an_unstable_plant():
    L = PLANTS["unst"][0] * ct.tf(*ct.pade(0.1, 4))
    with pytest.raises(ValueError, match="found no PIDF controller that keeps the peaks of S and T at or below 1.7 with an Mn "
                                         r"of at most 1. The lowest Mn found is 2\.\d+, so try Mn=2\.\d+ or more") as error:
        pidtune(L, "PIDF", Ms=1.7, Mn=1.0)
    advice = float(str(error.value).split("try Mn=")[1].split()[0])
    assert quiet(L, "PIDF", Ms=1.7, Mn=advice).stable
    with pytest.raises(ValueError, match="found no PIDF"):
        pidtune(L, "PIDF", Ms=1.7, Mn=0.95 * advice)
    # Where no Mn helps, the error is about the peaks.
    with pytest.raises(ValueError, match="The lowest peak found is 2.35, and the highest limit allowed is 2"):
        pidtune(PLANTS["unst"][0] * ct.tf(*ct.pade(0.5, 4)), "PIDF", Mn=5.0)
    # With the filter at 3 times the crossover the lowest peak here is 2.02, but with a free one it is below 2.
    L = PLANTS["unst"][0] * ct.tf(*ct.pade(0.3, 4))
    with pytest.raises(ValueError, match=r"so try Ms=1\.\d+ or more") as error:
        pidtune(L, "PIDF", Mn=20.0)
    assert quiet(L, "PIDF", Ms=float(str(error.value).split("try Ms=")[1].split()[0]), Mn=100.0).stable
    with pytest.raises(ValueError, match="tune -L and negate the gains"):
        pidtune(-PLANTS["lag3"][0], "PIDF", Mn=5.0)


def test_advice_where_both_limits_are_too_strict():
    """With Mn the filter is free, and then a lower peak is possible than with
    the filter at 3 times the crossover. Following the advice leads to a design."""
    s = ct.tf("s")
    L = ct.tf(*ct.pade(0.1, 3)) / ((s / 0.92094 - 1) * (s / 7.84693 + 1))
    with pytest.raises(ValueError, match=r"The lowest peak found is 1\.(39|4\d), so try Ms=1\.4\d or more") as error:
        pidtune(L, "PIDF", Ms=1.2, Mn=3.0)
    Ms = float(str(error.value).split("try Ms=")[1].split()[0])
    with pytest.raises(ValueError, match="so try Mn=") as error:
        pidtune(L, "PIDF", Ms=Ms, Mn=3.0)
    Mn = float(str(error.value).split("try Mn=")[1].split()[0])
    C = quiet(L, "PIDF", Ms=Ms, Mn=Mn)
    assert C.stable and C.Mn <= Mn * (1 + 1e-9) and max(C.Ms, C.Mt) <= 1.005 * Ms


def test_sampled_loop_moves_as_the_noise_gain_predicts(motor, delayed_motor):
    """The controller by Tustin's method at 5 ms, with its output held, on a
    motor whose encoder reports steps of 1/2048 of a turn."""
    T, step = 0.005, 2 * np.pi / 2048
    C = pidtune(delayed_motor, "PIDF", Mn=14.1)
    D = ct.sample_system(C.tf, T, "tustin")
    G = ct.sample_system(motor, T, "zoh")
    Q = ct.feedback(D, G)  # from the measurement noise to the output, but for the sign
    t = np.arange(4000) * T
    noise = np.random.default_rng(2).normal(0, step, len(t))
    u = ct.forced_response(Q, t, noise).outputs[200:]
    assert 0.8 < np.std(u) / (C.Mn * step) < 1.0
    jump = ct.forced_response(Q, t[:400], np.full(400, step)).outputs
    assert 0.7 < np.max(np.abs(jump)) / (C.Mn * step) < 1.1


# --- as a program, and with a limit on random noise -----------------------

T5 = 0.005  # the sample period of section 8.5, in seconds


def same_gains(C, D):
    return (C.Kp, C.Ki, C.Kd, C.Tf) == (D.Kp, D.Ki, D.Kd, D.Tf)


def test_sample_period_gives_the_design_of_the_delay_in_the_plant(motor, delayed_motor):
    """With a given crossover, it is the same. Without one, the program's peaks
    count as well, so it can have a little more load error."""
    C, D = quiet(motor, "PIDF", 40.0, T=T5), quiet(delayed_motor, "PIDF", 40.0)
    assert same_gains(C, D) and (C.iae, C.check, C.notes) == (D.iae, D.check, D.notes)
    assert C.T == T5 and D.T is None and D.noise is None and 0 < C.noise < np.inf
    # The report has one line more, and another number for the jump.
    ours, theirs = C.report().splitlines(), D.report().splitlines()
    assert [a for a in ours if a not in theirs] == ours[3:5] and len(ours) == len(theirs) + 1
    assert ours[3].startswith("Fast noise") and ours[4].startswith("Random noise")
    for args, options in ((("PIDF",), {}), (("PI",), {"Ms": 1.7}), (("PIDF",), {"Mn": 7.0})):
        C, D = quiet(motor, *args, T=T5, **options), quiet(delayed_motor, *args, **options)
        assert C.kind == D.kind and 0.999 * D.iae < C.iae < 1.1 * D.iae and C.notes == D.notes


def test_report_of_a_program(motor):
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        C = pidtune(motor, "PIDF", T=T5)
    assert C.report().splitlines()[3:5] == [
        "Fast noise: a sudden measurement error of 1 moves the output by 10.1 (Mn is 12.9)",
        "Random noise: its rms in the output is 12 times that in the measurement, at T = 0.005 s"]
    assert C.noise == pytest.approx(12.0, abs=0.02) and C.noise_limit is None and C.H2 == np.inf
    assert C.jump == pytest.approx(C.Kp + C.Ki * T5 / 2 + C.Kd / (C.Tf + T5 / 2), rel=1e-9) and C.notes == ()


def test_reports_with_a_limit_on_random_noise(motor):
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        C = pidtune(motor, "PIDF", T=T5, noise=6)
        D = pidtune(motor, "PIDF", T=T5, noise=6, filter="measurement")
    for design in (C, D):
        assert design.noise == pytest.approx(6, rel=1e-3) and design.noise_limit == 6.0 and design.notes == ()
        assert max(design.Ms, design.Mt) <= 1.4 * 1.005 and design.stable
    assert (C.filter, D.filter) == ("derivative", "measurement") and D.iae < 0.9 * C.iae
    assert [r.year for r in C.references] == [2008, 2009, 1998, 2017]
    assert [r.year for r in D.references] == [2008, 2009, 1998, 2017, 2015, 2014]
    lines = D.report().splitlines()
    assert lines[0] == ("Asked for a PIDF with peaks of S and T of at most 1.4 and random noise of at most 6 times the "
                        "measurement's, got a PIDF with the filter on the measurement.")
    assert lines[3].startswith("Fast noise: a sudden measurement error of 1 moves the output by ") and "Mn" not in lines[3]
    assert lines[4] == "Random noise: its rms in the output is 6 times that in the measurement, at T = 0.005 s"
    assert lines[5] == ("Method: least IAE with the Nyquist curve outside the Ms and Mt circles and random noise at most 6 "
                        "times the measurement's, filter found by the search")
    assert lines[6] == ("Sources: Garpinger & Hägglund (2008); Garpinger (2009), chapter 4; Soltesz et al. (2017), section "
                        "4.2; Garpinger (2015), paper IV, eq. 4; Romero Segovia et al. (2014), eq. 3")
    assert str(D).startswith("PIDF, filter on the measurement: Kp = ")


def test_report_with_a_limit_on_the_norm():
    C = pidtune(PLANTS["lag4"][0], "PIDF", H2=1.6, filter="measurement")
    assert C.H2 == pytest.approx(1.6, rel=1e-3) and C.H2_limit == 1.6 and C.noise is None and C.T is None
    lines = C.report().splitlines()
    assert lines[0] == ("Asked for a PIDF with peaks of S and T of at most 1.4 and an H2 norm of C S of at most 1.6, got a "
                        "PIDF with the filter on the measurement.")
    assert lines[4] == "H2 norm of C S: 1.6"
    assert lines[5].endswith("circles and the H2 norm of C S at most 1.6, filter found by the search")
    assert lines[6].endswith("Garpinger (2015), paper IV, eqs. 4 and 13; Romero Segovia et al. (2014), eq. 3")
    D = pidtune(PLANTS["lag4"][0], "PIDF", H2=1.6, filter="measurement", T=0.01)
    assert D.noise < np.sqrt(0.01) * D.H2 < 1.02 * D.noise and len(D.report().splitlines()) == 8


def test_combinations_that_are_refused(motor):
    measurement = {"filter": "measurement"}
    for kind, options, message in [
        ("PID", {"T": T5}, "can't run as a program: Tustin's method gives it a pole at z = -1.*Ask for a PIDF"),
        ("PIDF", {"T": 0.0}, "T must be a finite number > 0"),
        ("PIDF", {"T": T5, "noise": np.nan}, "noise must be a finite number > 0"),
        ("PIDF", {"H2": -1, **measurement}, "H2 must be a finite number > 0"),
        ("PIDF", {"noise": 6}, "noise needs the sample period T too"),
        ("PIDF", {"T": T5, "noise": 6, "wc": 50}, "noise applies only without wc; .* C.noise tells what came out"),
        ("PIDF", {"H2": 6, "wc": 50, **measurement}, "H2 applies only without wc"),
        ("PIDF", {"wc": 50, **measurement}, "filter='measurement' applies only without wc"),
        ("PIDF", {"T": T5, "noise": 6, "Mn": 7}, "only one limit on the noise"),
        ("PIDF", {"T": T5, "noise": 6, "H2": 7, **measurement}, "only one limit on the noise"),
        ("PIDF", {"T": T5, "noise": 6, "filter_ratio": 5}, "With noise, the search finds the filter"),
        ("PIDF", {"H2": 6, "filter_ratio": 5, **measurement}, "With H2, the search finds the filter"),
        ("PIDF", {"H2": 6}, "H2 needs a PIDF with filter='measurement'"),
        ("PI", {"H2": 6}, "H2 needs a PIDF with filter='measurement'"),
        ("PI", {"T": T5, "noise": 6, **measurement}, "only a PIDF has a filter on the measurement"),
        ("PIDF", {"Mn": 7, **measurement}, "Mn can't limit a PIDF with the filter on the measurement"),
        ("PIDF", {"T": T5, **measurement}, "needs a limit on the random noise"),
        ("PIDF", {"filter": "output"}, "filter must be one of"),
    ]:
        with pytest.raises(ValueError, match=message):
            pidtune(motor, kind, **options)
    assert quiet(motor, "PIDF", 50.0, filter="derivative", T=T5).noise > 10


def test_limit_on_random_noise_that_only_a_simpler_type_needs():
    with pytest.warns(UserWarning, match="found no PIDF with less load error than an integrator, so this is an integrator"):
        C = pidtune(PLANTS["osc"][0], "PIDF", T=0.1, noise=0.02)
    assert C.kind == "i" and C.filter is None and C.noise <= 0.02002 and f"moves the output by {C.Ki * 0.05:.3g}" in C.report()
    assert C.iae > quiet(PLANTS["osc"][0], "PIDF", T=0.1, noise=0.02, filter="measurement").iae
    assert pidtune(PLANTS["lag4"][0], "PI", T=0.5, noise=0.3).noise <= 0.3003


def test_random_noise_too_low_for_an_unstable_plant():
    """The advice in the error works, and isn't too careful."""
    L = PLANTS["unst"][0]
    for options, name in (({"T": 0.1}, "noise"), ({"T": 0.1, "filter": "measurement"}, "H2")):
        with pytest.raises(ValueError, match=f"with an? {name} of at most 0.1. The lowest {name} found is") as error:
            pidtune(L, "PIDF", Ms=1.6, **options, **{name: 0.1})
        advice = float(str(error.value).split(f"try {name}=")[1].split()[0])
        assert quiet(L, "PIDF", Ms=1.6, **options, **{name: advice}).stable
        with pytest.raises(ValueError, match="found no PIDF"):
            pidtune(L, "PIDF", Ms=1.6, **options, **{name: 0.95 * advice})
    with pytest.raises(ValueError, match="and the highest limit allowed is 2. A shorter T would help"):
        pidtune(L, "PIDF", T=1.5, noise=20)


def program_peak(C, L, T):
    z = np.exp(1j * np.linspace(1e-3, np.pi, 100_000)[:-1])
    loop = ct.sample_system(C.tf, T, "tustin")(z) * ct.sample_system(L, T, "zoh")(z)
    return np.max(np.maximum(1, np.abs(loop)) / np.abs(1 + loop))


def test_peaks_of_a_program_are_within_the_limit(motor):
    """Also for first-order plants, whose gain stays high up to half the sample
    rate, with every kind of limit on the noise."""
    p = parameters("T1a", examples=True)
    speed, lag = ct.tf([p.Ka * p.Km], [p.J, p.B]), PLANTS["lag1"][0]
    for L, T, Ms, options in ((lag, 0.002, 2.0, {}), (lag, 0.1, 1.8, {}), (lag, 0.5, 1.4, {"Mn": 200.0}), (speed, T5, 1.4, {}),
                              (speed, T5, 1.7, {}), (motor, T5, 1.4, {"H2": 300.0, "filter": "measurement"}),
                              (PLANTS["unst"][0], 0.1, 1.8, {}), (PLANTS["osc"][0], 1.0, 1.8, {})):
        C = quiet(L, "PIDF", T=T, Ms=Ms, **options)
        assert C.stable and max(C.Ms, C.Mt, program_peak(C, L, T)) <= 1.005 * Ms
        assert check_loop(C, Program(L, T).plant(C.wc), C.wc).stable
        assert not any("program" in n for n in C.notes)


def test_program_that_is_less_robust_than_the_design():
    """With a given crossover, a note or a warning says so, and its advice works."""
    L = PLANTS["lag1"][0]
    C = quiet(L, "PIDF", 1.0, T=0.8)
    peak = program_peak(C, L, 0.8)
    assert peak > 1.1 * max(C.Ms, C.Mt)
    text = ("the program is less robust than the design: at T = {:g} s its highest peak of S and T is {:.2f} instead of {:.2f}. "
            "A shorter T or a lower wc brings them together")
    assert C.notes[-1] == text.format(0.8, peak, C.Ms)
    assert not any("less robust" in n for n in quiet(L, "PIDF", 1.0, T=0.4).notes + quiet(L, "PIDF", 0.5, T=0.8).notes)
    L = PLANTS["unst"][0]
    with pytest.warns(UserWarning, match="pidtune: the program is less robust than the design"):
        C = pidtune(L, "PIDF", 3.0, T=0.26)
    peak = program_peak(C, L, 0.26)
    assert peak > 10 and C.notes[0] == text.format(0.26, peak, max(C.Ms, C.Mt))


def test_slow_plants_with_a_short_sample_period():
    """The filter is more than 10,000 sample periods slow, or the plant's gain
    at the sample rate is lost in rounding."""
    heater = ct.tf([2], [36000, 660, 1])
    C = quiet(heater, "PIDF", 0.005, T=0.005)
    assert C.Tf > 1e4 * C.T and C.jump == pytest.approx(C.Mn, rel=1e-3) and "Fast noise" in C.report()
    C = quiet(heater, "PIDF", T=0.001, noise=0.1, filter="measurement")
    assert C.Tf > 1e4 * C.T and C.noise == pytest.approx(0.1, rel=1e-3) and "Fast noise" in C.report()
    L = PLANTS["lag4"][0]
    for T in (1e-4, 1e-6):
        C = quiet(L, "PI", T=T, noise=0.5)
        assert C.noise <= 0.5005 and C.iae == pytest.approx(quiet(L, "PI").iae, rel=0.01)


def test_plants_with_as_many_zeros_as_poles():
    s = ct.tf("s")
    for options, name in (({}, "H2"), ({"T": 0.1}, "noise")):
        with pytest.raises(ValueError, match=f"The lowest {name} found is") as error:
            pidtune((s + 2) / (s - 1), "PIDF", filter="measurement", **options, **{name: 0.1})
        advice = float(str(error.value).split(f"try {name}=")[1].split()[0])
        assert quiet((s + 2) / (s - 1), "PIDF", filter="measurement", **options, **{name: advice}).stable
    with pytest.raises(ValueError, match="tune -L and negate the gains"):
        pidtune(-(s + 2) / (s + 1), "PIDF", H2=1, filter="measurement")
    C = quiet((s + 2) / (s + 1), "PI", T=0.1)
    assert C.jump == pytest.approx(C.Kp + C.Ki * 0.05) and f"moves the output by {C.jump:.3g} (Mn is {C.Mn:.3g})" in C.report()


@pytest.mark.parametrize("kind, options", [("PI", {}), ("PI", {"Mn": 0.1}), ("PIDF", {}), ("PIDF", {"noise": 0.3}),
                                           ("PIDF", {"noise": 0.3, "filter": "measurement"})])
def test_delay_without_any_lag_as_a_program(kind, options):
    """The program sees the plant's direct path without the delay of half a
    sample, so its loop differs from the continuous one at all frequencies."""
    for L in (ct.tf(*ct.pade(1, 3)), ct.tf([3, 1], [1, 1]) * ct.tf(*ct.pade(0.5, 3))):
        C = quiet(L, kind, T=0.05, **options)
        check = check_loop(C, Program(L, 0.05).plant(1.0), 1.0)
        assert check.stable and max(check.Ms, check.Mt) <= 1.4 * 1.005


def test_messages_for_a_sample_period_that_is_too_long():
    L = ct.tf([1], [1, -1])
    for kind, T, options in (("PI", 3.33, {"noise": 0.95}), ("PIDF", 5.0, {})):
        with pytest.raises(ValueError, match=f"makes the closed loop stable. T = {T:g} s is too long for this plant. Try a shorter one"):
            pidtune(L, kind, T=T, **options)
    for T, help in ((1e-3, "If L has a delay, a smaller one would help"), (0.5, "A shorter T would help")):
        L = ct.tf([1], [1, -1]) * ct.tf(*ct.pade(0.8 if T < 0.1 else 0.1, 3))
        with pytest.raises(ValueError, match=f"highest limit allowed is 2. {help}"):
            pidtune(L, "PI", T=T)
    L = ct.tf([0.08306], [0.0043839, 0.0733228, 0.1773787, -1])
    with pytest.raises(ValueError, match="so try Ms=1.8 or more. Then noise may have to be higher too"):
        pidtune(L, "PIDF", T=0.0562, Ms=1.2, noise=76.4, filter="measurement")


def test_design_that_is_unstable_as_a_program():
    """With a given crossover, only the delay of half a sample is in the design."""
    L = PLANTS["unst"][0]
    with pytest.raises(ValueError, match="stable, but not as a program with T = 0.28 s. Try a shorter T or a lower wc"):
        quiet(L, "PIDF", 3.0, T=0.28)
    assert quiet(L, "PIDF", 3.0, T=0.14).stable


def test_plants_without_a_limit_of_their_own(motor):
    """T adds one. With the norm alone, the report says that a real loop has a delay."""
    assert pidtune(motor, "PIDF", T=T5).notes == ()
    C = pidtune(motor, "PIDF", H2=100, filter="measurement")
    assert len(C.notes) == 1 and "only H2 does" in C.notes[0] and "Give the sample period T" in C.notes[0]
    assert pidtune(motor, "PIDF", H2=100, filter="measurement", T=T5).notes == ()
    with pytest.raises(ValueError, match="Give the sample period T to include that. Otherwise, give an Mn or a wc"):
        pidtune(motor, "PIDF")


def test_program_of_a_state_space_plant(motor):
    C, D = (pidtune(L, "PIDF", T=T5, noise=6) for L in (motor, ct.tf2ss(motor)))
    assert C.iae == pytest.approx(D.iae, rel=1e-3) and C.noise == pytest.approx(D.noise, rel=1e-3)


def test_simulated_program_is_as_noisy_as_the_report_says(motor):
    n = np.random.default_rng(3).normal(0, 1, 40_000)
    for filter in ("derivative", "measurement"):
        C = pidtune(motor, "PIDF", T=T5, noise=6, filter=filter)
        Q = ct.feedback(ct.ss(ct.sample_system(C.tf, T5, "tustin")), ct.sample_system(ct.ss(motor), T5, "zoh"))
        u = ct.forced_response(Q, np.arange(len(n)) * T5, n).outputs[2000:]
        assert np.std(u) == pytest.approx(6, rel=0.04)
