"""Each design method against the paper it comes from."""
import math

import control as ct
import numpy as np
import pytest

from rtcbook import parameters
from rtcbook.tuning import REFERENCES, designs
from rtcbook.tuning.designs import equal_zeros, fixed_ratios, integrator, phase_needed, pi
from rtcbook.tuning.margins import check_loop

FOUR_LAGS = ct.tf([1], [1, 4, 6, 4, 1])  # 1/(s + 1)^4


def at(L, w):
    return complex(np.squeeze(L(1j * w)))


def motor():
    """Section 8.5's plant: motor position from amplifier voltage."""
    p = parameters("T1a", examples=True)
    return ct.tf([p.Ka * p.Km], [p.J, p.B, 0])


# --- published examples ---------------------------------------------------

@pytest.mark.parametrize("wc, k, ki", [(0.3, 0.71, 0.29), (0.36, 0.96, 0.30)])
def test_pi_astrom_murray_2004_example(wc, k, ki):
    """Åström & Murray's 2004 draft, p. 213: 1/(s + 1)^4 with a 60° margin."""
    P = at(FOUR_LAGS, wc)
    C = pi(P, wc, phase_needed(P, 60))
    assert C.Kp == pytest.approx(k, abs=0.01)
    assert C.Ki == pytest.approx(ki, abs=0.01)


def test_pi_range_astrom_murray_2004():
    """Their eq. 8.13 for the same plant: tan(pi/24) < wc < tan(pi/6)."""
    for wc, ok in [(math.tan(math.pi / 24) * 0.999, False), (math.tan(math.pi / 24) * 1.001, True),
                   (math.tan(math.pi / 6) * 0.999, True), (math.tan(math.pi / 6) * 1.001, False)]:
        P = at(FOUR_LAGS, wc)
        assert (pi(P, wc, phase_needed(P, 60)) is not None) is ok


def test_equal_zeros_astrom_hagglund_1984_equations():
    """Their eqs. 10-12 with alpha = 4. 1/(s + 1)^4 has phase -180° and gain
    1/4 at 1 rad/s, which is the paper's case: a known point on the negative
    real axis."""
    P, pm, alpha = at(FOUR_LAGS, 1.0), math.radians(60), 4
    Td = (math.tan(pm) + math.sqrt(4 / alpha + math.tan(pm) ** 2)) / 2
    k = math.cos(pm) / abs(P)
    assert (k, Td) == (pytest.approx(2.0), pytest.approx(1.8660, abs=1e-4))
    C = equal_zeros(P, 1.0, phase_needed(P, 60))
    assert C.kind == "pid" and C.Tf == 0
    assert C.Kp == pytest.approx(k)
    assert C.Kp / C.Ki == pytest.approx(alpha * Td)
    assert C.Kd / C.Kp == pytest.approx(Td)


@pytest.mark.parametrize("beta, pm", [(4, 36.87), (9, 53.13), (16, 61.93)])
def test_pi_extended_symmetric_optimum(beta, pm):
    """Preitl et al. (2012), eqs. 11 and 13: for k/(s (1 + s T)) the PI has
    Ti = beta T and Ki = 1/(beta sqrt(beta) k T^2), and crosses over at
    1/(sqrt(beta) T)."""
    k, T = 3.0, 0.02
    margin = math.degrees(math.atan((beta - 1) / (2 * math.sqrt(beta))))
    assert margin == pytest.approx(pm, abs=0.01)
    wc = 1 / (math.sqrt(beta) * T)
    P = at(ct.tf([k], [T, 1, 0]), wc)
    C = pi(P, wc, phase_needed(P, margin))
    assert C.Kp / C.Ki == pytest.approx(beta * T)
    assert C.Ki == pytest.approx(1 / (beta * math.sqrt(beta) * k * T**2))


# --- the book's example ---------------------------------------------------

def test_book_example_gains():
    P = at(motor(), 50.0)
    theta = phase_needed(P, 60)
    assert theta == pytest.approx(59.44, abs=0.01)
    C = equal_zeros(P, 50.0, theta, 3.0)
    assert str(C) == "PIDF: Kp = 1.42772, Ki = 3.85786, Kd = 0.127377, Tf = 0.00666667"
    C = fixed_ratios(P, 50.0, theta, 3.0)  # rtcbook 0.2.0's design
    assert str(C) == "PIDF: Kp = 1.42781, Ki = 3.84495, Kd = 0.127371, Tf = 0.00666667"


# --- the crossover equations, over each method's whole range --------------

PHI_F = math.degrees(math.atan(1 / 3))
ZI = math.degrees(math.atan(10))
METHODS = [
    (pi, (), -90, 0),
    (equal_zeros, (), -90, 90),
    (equal_zeros, (3.0,), PHI_F - 90, 90 - PHI_F),
    (fixed_ratios, (), ZI - 90 - 0, ZI),
    (fixed_ratios, (3.0,), ZI - 90, ZI - PHI_F),
]


@pytest.mark.parametrize("method, args, lo, hi", METHODS)
def test_gain_and_phase_at_the_crossover(method, args, lo, hi):
    wc, r = 7.0, 0.3
    for theta in np.linspace(lo, hi, 41)[1:-1]:
        C = method(r * np.exp(0.4j), wc, theta, *args)
        c = at(C.tf, wc)
        assert abs(c) * r == pytest.approx(1, rel=1e-9)
        assert math.degrees(np.angle(c)) == pytest.approx(theta, abs=1e-9)
        assert C.Kd >= 0 and C.Ki > 0


@pytest.mark.parametrize("method, args, lo, hi", METHODS)
def test_no_design_outside_the_range(method, args, lo, hi):
    for theta in (lo - 1e-6, hi + 1e-6, -179.0, 179.0):
        assert method(1.0, 1.0, theta, *args) is None


def test_integrator():
    C = integrator(0.5j, 4.0, -100.0)
    assert (C.kind, C.Kp, C.Ki, C.Kd, C.Tf) == ("i", 0.0, 8.0, 0.0, 0.0)
    assert str(C) == "I: Ki = 8"
    assert at(C.tf, 4.0) == pytest.approx(-2j)
    assert integrator(0.5j, 4.0, -90.0) is not None and integrator(0.5j, 4.0, -89.9) is None


@pytest.mark.parametrize("P, pm, theta", [(1.0, 60, -120), (-1.0, 60, 60), (1j, 60, 150), (-1j, 60, -30), (-1, 180, 180)])
def test_phase_needed(P, pm, theta):
    assert phase_needed(P, pm) == pytest.approx(theta)


# --- the literature itself ------------------------------------------------

def test_every_method_names_its_source():
    shorts = [ref.short for ref in REFERENCES.values()]
    for f in (pi, integrator, equal_zeros, fixed_ratios):
        doc = " ".join(f.__doc__.split())
        assert any(s in doc for s in shorts), f.__name__
    assert designs.__doc__


def test_references_are_complete():
    for key, ref in REFERENCES.items():
        assert ref.authors and ref.title and ref.where and ref.link.startswith("https://")
        assert str(ref.year) in key and str(ref.year) in ref.short
    assert REFERENCES["astrom1984"].short == "Åström & Hägglund (1984)"
    assert str(REFERENCES["astrom1984"]) == (
        "Åström, K. J. & Hägglund, T. (1984). Automatic tuning of simple regulators with "
        "specifications on phase and amplitude margins. Automatica 20(5), 645-651. "
        "https://doi.org/10.1016/0005-1098(84)90014-1")


def test_stability_margins_of_the_2004_draft():
    """The draft's page 213 gives a stability margin 1/Ms of 0.55 at 0.36 rad/s.
    The 0.67 it gives at 0.3 rad/s is the largest one, near 0.18 rad/s."""
    L = ct.tf([1], [1, 4, 6, 4, 1])

    def margin(wc):
        P = complex(np.squeeze(L(1j * wc)))
        return 1 / check_loop(pi(P, wc, phase_needed(P, 60.0)), L, wc).Ms

    assert margin(0.36) == pytest.approx(0.55, abs=0.005)
    assert margin(0.18) == pytest.approx(0.67, abs=0.005)
    assert max(margin(wc) for wc in np.arange(0.14, 0.5, 0.01)) == pytest.approx(0.67, abs=0.005)
    assert margin(0.30) == pytest.approx(0.60, abs=0.005)
