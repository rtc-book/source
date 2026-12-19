"""Random measurement noise in the controller's output, and the sampled program."""
import warnings

import control as ct
import numpy as np
import pytest
from plants import PLANTS
from scipy.linalg import solve_discrete_lyapunov

from rtcbook import sos2header, tf2sos
from rtcbook.tuning import PID, check_loop, load_error
from rtcbook.tuning.noise import Program, h2_norm, hold_delay, noise_ratio, program_jump

S = ct.tf("s")
MOTOR = PLANTS["motor"][0]
# The motor's designs at 5 ms with a ratio of 6 for the random noise, and a PI and an integrator for a lag.
DERIVATIVE = PID(0.63238, 3.1237, 0.068487, 0.012038, "pidf")
MEASUREMENT = PID(0.76993, 3.5091, 0.076832, 0.0083743, "pidf", filter="measurement")
LOOPS = [(DERIVATIVE, MOTOR, 5e-3), (MEASUREMENT, MOTOR, 5e-3),
         (PID(0.4, 0.15, 0, 0, "pi"), PLANTS["lag4"][0], 0.5), (PID(0, 0.2, 0, 0, "i"), PLANTS["lag4"][0], 0.5)]
# Loops that are so slow for the sample period that most of the noise is far above their own frequencies
SLOW = [(PID(0, 0.05, 0, 0, "i"), ct.tf([2], [1]), 1e-4), (PID(0, 0.05, 0, 0, "i"), ct.tf([2], [1]), 0.01),
        (PID(1.263, 2.254, 0.2317, 0.4993, "pidf", filter="measurement"), (S + 2) / (S + 1), 1e-4)]


# --- the two forms --------------------------------------------------------

def test_which_filter_a_controller_has():
    assert (DERIVATIVE.filter, MEASUREMENT.filter) == ("derivative", "measurement")
    assert PID(1, 1, 0, 0, "pi").filter is None and PID(1, 1, 1, 0, "pid").filter is None
    with pytest.raises(ValueError, match="only a PIDF has a filter on the measurement"):
        PID(1, 1, 0, 0, "pi", filter="measurement")
    with pytest.raises(ValueError, match="filter must be 'derivative' or 'measurement', not 'both'"):
        PID(1, 1, 1, 1, "pidf", filter="both")


def test_transfer_function_and_text_of_the_second_form():
    C = PID(2.0, 3.0, 0.5, 0.1, "pidf", filter="measurement")
    s = 1j * np.geomspace(0.01, 1e3, 50)
    assert C.tf(s) == pytest.approx((2 + 3 / s + 0.5 * s) / (0.005 * s**2 + 0.1 * s + 1), rel=1e-12)
    assert str(C) == "PIDF, filter on the measurement: Kp = 2, Ki = 3, Kd = 0.5, Tf = 0.1"
    assert str(PID(2.0, 3.0, 0.5, 0.1, "pidf")) == "PIDF: Kp = 2, Ki = 3, Kd = 0.5, Tf = 0.1"
    assert repr(C) == "PID(Kp=2.0, Ki=3.0, Kd=0.5, Tf=0.1, kind='pidf', filter='measurement')"
    assert repr(PID(2.0, 3.0, 0.5, 0.1, "PIDF")) == "PID(Kp=2.0, Ki=3.0, Kd=0.5, Tf=0.1, kind='pidf')"
    assert eval(repr(C)) == C != PID(2.0, 3.0, 0.5, 0.1, "pidf")


def test_analysis_of_a_loop_with_the_second_form():
    P = MOTOR * hold_delay(5e-3)
    check = check_loop(MEASUREMENT, P, 40.0)
    s = 1j * np.geomspace(0.01, 1e5, 100_000)
    loop = MEASUREMENT.tf(s) * P(s)
    assert check.stable and check.high_frequency_gain == 0
    assert check.Ms == pytest.approx(np.max(1 / np.abs(1 + loop)), rel=1e-6)
    assert check.Mt == pytest.approx(np.max(np.abs(loop / (1 + loop))), rel=1e-6)


@pytest.mark.parametrize("Ti, Td, Tf, K, error, norm", [
    (2.32, 1.36, 0.50, 0.84, 3.47, 3.31), (2.39, 1.43, 0.78, 0.72, 4.10, 1.61), (2.59, 1.75, 1.50, 0.59, 5.40, 0.70)])
def test_published_designs_with_the_second_form(Ti, Td, Tf, K, error, norm):
    """PID1 to PID3 in table 1 of Garpinger (2015), paper IV, for the limit 1.4."""
    C, P = PID(K, K / Ti, K * Td, Tf, "pidf", filter="measurement"), PLANTS["lag4"][0]
    check = check_loop(C, P, 0.5)
    assert load_error(C, P) == pytest.approx(error, rel=5e-3)
    assert h2_norm(C, P, 0.5) == pytest.approx(norm, rel=0.01)
    assert max(check.Ms, check.Mt) == pytest.approx(1.4, abs=0.005)


def test_largest_output_after_a_jump():
    t = np.linspace(0, 1, 20_001)
    for Kp, Kd, Tf in ((2, 0.5, 0.1), (2, 0.1, 0.1), (2, 1e-3, 0.1), (0.1, 3, 0.02), (2, -0.5, 0.1), (-2, -0.5, 0.1)):
        C = PID(Kp, 0, Kd, Tf, "pidf", filter="measurement")
        y = ct.step_response(ct.tf([Kd, Kp], [Tf**2 / 2, Tf, 1]), t).outputs
        assert C.jump == pytest.approx(np.max(np.abs(y)), rel=1e-4) and C.Mn == 0
    for C in (DERIVATIVE, PID(2.0, 1, 0, 0, "pi"), PID(0, 1, 0, 0, "i"), PID(1, 1, 1, 0, "pid")):
        assert C.jump == C.Mn


@pytest.mark.parametrize("filter", ["derivative", "measurement"])
@pytest.mark.parametrize("Tf", [1e-4, 1e-3, 5e-3, 0.1, 2.0])
def test_largest_output_of_a_program_after_a_jump(filter, Tf):
    """The integral part counts up to the sample where the others are highest."""
    T, C = 5e-3, PID(0.8, 0, 0.08, Tf, "pidf", filter=filter)
    y, with_integral = (ct.step_response(ct.sample_system(D.tf, T, "tustin"), np.arange(4000) * T).outputs
                        for D in (C, PID(0.8, 20, 0.08, Tf, "pidf", filter=filter)))
    assert program_jump(C, T) == pytest.approx(np.max(np.abs(y)), rel=1e-6)
    assert program_jump(C, T) < 1.001 * C.jump and program_jump(C, 1e-4 * Tf) == pytest.approx(C.jump, rel=1e-3)
    jump = program_jump(PID(0.8, 20, 0.08, Tf, "pidf", filter=filter), T)
    assert jump == pytest.approx(with_integral[np.argmax(np.abs(y))], rel=1e-6) and jump > program_jump(C, T)


def test_largest_output_of_other_programs_after_a_jump():
    assert program_jump(PID(0.8, 3, 0, 0, "pi"), 0.1) == pytest.approx(0.95)
    assert program_jump(PID(0, 3, 0, 0, "i"), 0.1) == pytest.approx(0.15)


def test_largest_output_with_a_filter_that_is_very_slow_for_the_program():
    """The integral counts until the filtered measurement has risen."""
    C = PID(1, 5, 1, 1.0, "pidf", filter="measurement")
    at = [program_jump(C, T) for T in (1e-3, 1.0001e-4, 0.9999e-4, 1e-7)]
    assert at == pytest.approx([at[0]] * 4, rel=2e-3) and at[0] > 3 * C.jump


@pytest.mark.parametrize("T", [5e-3, 0.5])
def test_largest_output_of_a_pi_with_a_filtered_measurement(T):
    C = PID(2, 0.3, 0, 1.0, "pidf", filter="measurement")
    y = ct.step_response(ct.sample_system(C.tf, T, "tustin"), np.arange(int(8 / T)) * T).outputs
    proportional = ct.step_response(ct.sample_system(ct.tf([2], [0.5, 1, 1]), T, "tustin"), np.arange(int(8 / T)) * T).outputs
    assert program_jump(C, T) == pytest.approx(y[np.argmax(proportional)], rel=1e-6)
    assert C.jump == pytest.approx(np.max(proportional), rel=0.01)


def test_second_form_in_a_header(tmp_path):
    """It has one more pole, so it takes two biquads."""
    D = ct.sample_system(MEASUREMENT.tf, 5e-3, "tustin")
    sos = tf2sos(D)
    z = np.exp(1j * np.linspace(0.01, 3, 40))
    cascade = np.prod([np.polyval(row[:3], z) / np.polyval(row[3:], z) for row in sos], axis=0)
    assert len(sos) == 2 and cascade == pytest.approx(D(z), rel=1e-9)
    sos2header(tmp_path / "c.h", sos, "PIDF", 5e-3, "test")
    assert "int PIDF_ns = 2;" in (tmp_path / "c.h").read_text()


# --- the plant as the program sees it -------------------------------------

@pytest.mark.parametrize("h", [1e-6, 1e-3, 0.1, 1.0, 5.0])
def test_held_and_sampled_plants(h):
    """Their transfer functions in z are in every table."""
    w = np.geomspace(1e-3, 1e3, 60) / h
    z = (1 + 0.5j * w * h) / (1 - 0.5j * w * h)
    less = 1j * w * h / (1 - 0.5j * w * h)  # z - 1, without loss of digits
    for P, exact in ((1 / S, h / less), (1 / S**2, h**2 * (z + 1) / (2 * less**2)),
                     (1 / (S + 1), -np.expm1(-h) / (less - np.expm1(-h))),
                     ((S + 2) / (S + 1), 1 - np.expm1(-h) / (less - np.expm1(-h)))):
        for L in (P, ct.tf2ss(P)):
            program = Program(L, h)
            assert program.response(w) == pytest.approx(exact, rel=1e-9)
            near = (w > 1e-2 / h) & (w < 1e2 / h)
            assert program.plant(1 / h)(1j * w[near]) == pytest.approx(exact[near], rel=1e-5)


def test_plants_whose_frequencies_are_far_apart():
    """No warning from the matrix exponential, and a conversion at some scale."""
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        Program(1 / (S + 1)**8, 1e-4)
    L, w = ct.tf(*ct.pade(0.16, 5)) * 51.7 / (S * (S - 0.25) * (S + 1.39) * (S + 75)), np.geomspace(0.1, 100, 30)
    for T in (1e-5, 9.54e-5, 1e-3):
        program = Program(L, T)
        assert program.plant()(1j * w) == pytest.approx(program.response(w), rel=1e-3)


def test_plants_that_cannot_be_sampled():
    with pytest.raises(ValueError, match="more zeros than poles"):
        Program(S, 0.1)
    with pytest.raises(ValueError, match="T = 100 s is far too long"):
        Program(1 / (S - 100), 100.0)
    with pytest.raises(ValueError, match="undamped pole at half the sample rate"):
        Program(1 / (S**2 + (np.pi / 0.1)**2), 0.1)


@pytest.mark.parametrize("C, P, T", LOOPS)
def test_peaks_are_those_of_the_program(C, P, T):
    z = np.exp(1j * np.geomspace(1e-3, 0.9999 * np.pi, 50_000))
    loop = ct.sample_system(C.tf, T, "tustin")(z) * ct.sample_system(P, T, "zoh")(z)
    check = check_loop(C, Program(P, T).plant(1 / T), 1 / T)
    assert check.stable
    assert check.Ms == pytest.approx(np.max(1 / np.abs(1 + loop)), rel=1e-4)
    assert check.Mt == pytest.approx(np.max(np.abs(loop / (1 + loop))), rel=1e-4)


# --- random noise ---------------------------------------------------------

def from_noise_to_output(C, P, T):
    controller = ct.sample_system(C.tf, T, "tustin")
    if not len(P.poles()):
        return ct.ss(ct.feedback(controller, ct.tf(P.num, P.den, T)))
    return ct.feedback(ct.ss(controller), ct.sample_system(ct.ss(P), T, "zoh"))


@pytest.mark.parametrize("C, P, T", LOOPS + SLOW[:2])
def test_noise_ratio_matches_the_covariance(C, P, T):
    """The variance of the output from a Lyapunov equation, without frequencies."""
    Q = from_noise_to_output(C, P, T)
    X = solve_discrete_lyapunov(Q.A, Q.B @ Q.B.T)
    exact = np.sqrt((Q.C @ X @ Q.C.T + Q.D @ Q.D.T)[0, 0])
    assert noise_ratio(C, Program(P, T), 1 / T) == pytest.approx(exact, rel=2e-4)


@pytest.mark.parametrize("C, P, T", LOOPS + SLOW)
def test_noise_ratio_at_any_frequency_scale(C, P, T):
    """The scale may be far below the sample rate, as the crossover often is."""
    program = Program(P, T)
    for wc in (0.1, 1.0, 30.0):
        assert noise_ratio(C, program, wc) == pytest.approx(noise_ratio(C, program, 1 / T), rel=1e-3)


@pytest.mark.parametrize("C, P, T", LOOPS)
def test_noise_ratio_matches_a_simulation(C, P, T):
    n = np.random.default_rng(6).normal(0, 1, 60_000)
    u = ct.forced_response(from_noise_to_output(C, P, T), np.arange(len(n)) * T, n).outputs
    assert np.std(u[2000:]) == pytest.approx(noise_ratio(C, Program(P, T), 1 / T), rel=0.05)


def test_noise_without_a_bound():
    assert noise_ratio(PID(1, 1, 1, 0, "pid"), Program(PLANTS["lag4"][0], 0.1), 1.0) == np.inf
    assert h2_norm(DERIVATIVE, MOTOR, 40.0) == np.inf and h2_norm(PID(1, 1, 0, 0, "pi"), PLANTS["lag1"][0], 1.0) == np.inf
    unstable = PID(100, 100, 0, 0, "pi")
    assert noise_ratio(unstable, Program(PLANTS["lag4"][0], 0.1), 1.0) == np.inf


def test_h2_norm_of_a_simple_loop():
    """An integrator k/s on the plant 1: C S is k/(s + k), whose norm is sqrt(k/2)."""
    assert h2_norm(PID(0, 3.0, 0, 0, "i"), ct.tf([1], [1]), 1.0) == pytest.approx(np.sqrt(1.5), rel=1e-4)


def test_the_norm_and_the_ratio_meet_at_a_short_period():
    for T, tolerance in ((1e-3, 0.06), (1e-4, 0.006)):
        P = MOTOR * hold_delay(T)
        ratio = noise_ratio(MEASUREMENT, Program(MOTOR, T), 1 / T)
        assert ratio < np.sqrt(T) * h2_norm(MEASUREMENT, P, 40.0) < (1 + tolerance) * ratio
