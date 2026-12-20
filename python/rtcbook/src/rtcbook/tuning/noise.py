"""Random measurement noise in the controller's output.

Noise in the measurement reaches the controller's output through ``C S``, with
``S = 1/(1 + C L)``. This module has two measures of how much does:

- :func:`noise_ratio`: the rms of the output over the rms of the measurement's
  noise, for a program that runs once every sample period and noise that is
  independent from sample to sample. Soltesz, Grimholt & Skogestad (2017) limit
  this ratio. They note that half the sample rate bounds the frequencies.
- :func:`h2_norm`: the H2 norm of ``C S``. It is the rms of the output for
  continuous noise without any limit in frequency, and the measure that most
  papers use, such as Garpinger (2015). It needs a controller whose gain falls
  to zero at high frequency.

Both are integrals of ``|C S|^2`` over the frequency and differ only in the
weights (:func:`weights`). For a short sample period T, the ratio is nearly
``sqrt(T)`` times the norm.

The program is the controller converted with Tustin's method, with its output
held for a sample. In the variable ``w = (2/T) (z - 1)/(z + 1)`` such a
controller is ``C(w)``, the same function as before, and the plant is another
continuous model (:class:`Program`). The frequencies up to half the sample rate
become all the positive ones. So the same functions analyze the continuous loop
and the program.
"""

from __future__ import annotations

import control as ct
import numpy as np
from scipy.linalg import expm, matrix_balance
from scipy.signal import lfilter

from .controllers import PID, polynomials
from .margins import _coefficients, _frequencies, _loop, _scale, as_tf

__all__ = ["Program", "h2_norm", "hold_delay", "noise_ratio", "program_jump", "weights"]


def hold_delay(T: float) -> ct.TransferFunction:
    """The delay of half a sample that holding the output adds on average."""
    return ct.tf(*ct.pade(T / 2, 3))


class Program:
    """The plant ``L`` as a program with the sample period ``T`` sees it: its
    input is held for a sample, and its output is sampled.

    Frequencies are those of ``w = (2/T) (z - 1)/(z + 1)``. The frequency ``f``
    of the program is at ``(2/T) tan(f T/2)``, which is nearly ``f`` far below
    the sample rate, and half the sample rate is at infinity.
    """

    def __init__(self, L: ct.TransferFunction | ct.StateSpace, T: float):
        self.T = T
        A, B, C, D = _state_space(L, T)
        n = len(A)
        if not n:
            self._model = A, B, C, D
            return
        with np.errstate(all="ignore"):
            if np.any(np.abs(np.exp(np.linalg.eigvals(A)) + 1) < 1e-9):
                raise ValueError("L has an undamped pole at half the sample rate; choose another T")
        with np.errstate(all="ignore"):
            A, (scale, _) = matrix_balance(A, permute=False, separate=True)
        B, C = B / scale[:, None], C * scale
        # exp(A) - 1 would lose digits for a short T, so it comes from the integral of exp(A t) over one period.
        with np.errstate(all="ignore"):
            integral = expm(np.block([[A, np.eye(n)], [np.zeros((n, 2 * n))]]))[:n, n:]
        if not np.all(np.isfinite(integral)):
            raise ValueError(f"T = {T:g} s is far too long for L, which is unstable")
        with np.errstate(all="ignore"):  # some versions of numpy warn about products that are fine
            less_one = A @ integral  # the sampled A, minus 1
            plus_one = less_one + 2 * np.eye(n)
            try:
                X = np.linalg.solve(plus_one, integral @ B)
                A = 2 * np.linalg.solve(plus_one, less_one)
            except np.linalg.LinAlgError:
                raise ValueError(f"T = {T:g} s is far too long for L") from None
            self._model = A, 2 * X - A @ X, C, D - C @ X

    def plant(self, wc: float | None = None) -> ct.TransferFunction:
        """The plant in ``w``, as a transfer function that is accurate around
        ``wc``, or else around the plant's own poles."""
        A, B, C, D = self._model
        if not len(A):
            return ct.tf([D[0, 0]], [1.0])
        model = ct.ss(A / self.T, B, C / self.T, D)
        if wc is not None:
            return as_tf(model, wc)
        own = np.abs(np.linalg.eigvals(A)) / self.T
        own = own[own > 1e-9 * np.max(own, initial=0.0)]
        scales = [float(np.exp(np.mean(np.log(own)))), float(np.max(own)), float(np.min(own))] if len(own) else []
        for wc in scales:
            try:
                return as_tf(model, wc)
            except ValueError:  # rounding is too large at this scale
                pass
        return as_tf(model, 1 / self.T)

    def response(self, w: np.ndarray) -> np.ndarray:
        """The plant's frequency response at ``w``."""
        A, B, C, D = self._model
        if not len(A):
            return np.full(len(w), complex(D[0, 0]))
        states = np.linalg.solve(1j * self.T * w[:, None, None] * np.eye(len(A)) - A, np.broadcast_to(B + 0j, (len(w), *B.shape)))
        with np.errstate(all="ignore"):
            return (C @ states)[:, 0, 0] + D[0, 0]


def _state_space(L, T) -> tuple[np.ndarray, ...]:
    """The matrices of ``L`` with time in units of ``T``."""
    if isinstance(L, ct.StateSpace):
        A, B, C, D = (np.asarray(m, dtype=float) for m in (L.A, L.B, L.C, L.D))
        return A * T, B * T, C, D
    num, den = _coefficients(L)
    n = len(den) - 1
    if len(num) > len(den):
        raise ValueError("L has more zeros than poles, so it can't be sampled")
    num = np.concatenate([np.zeros(len(den) - len(num)), num]) / den[0] * T ** np.arange(n + 1.0)
    den = den / den[0] * T ** np.arange(n + 1.0)
    A = np.eye(n, k=-1)
    A[:1] = -den[1:]
    return A, np.eye(n, 1), (num[1:] - den[1:] * num[0])[None], np.array([[num[0]]])


def weights(w: np.ndarray, T: float | None = None) -> np.ndarray:
    """What to multiply ``|C S|^2`` by at the frequencies ``w``, so that the sum
    is the square of the noise ratio for the sample period ``T``, or of the H2
    norm if there is none.

    The ratio is a mean over the program's frequencies up to half the sample
    rate, and the norm is an integral over all of them, divided by pi. Above the
    last of ``w``, ``C S`` is taken as constant for the ratio, and as falling
    with ``1/w`` for the norm.
    """
    x = w / np.pi if T is None else 2 * np.arctan(w * T / 2) / np.pi
    steps = np.diff(x) / 2
    out = np.zeros(len(w))
    out[:-1] += steps
    out[1:] += steps
    out[0] += x[0]
    out[-1] += x[-1] if T is None else 1 - x[-1]
    return out


def program_jump(C: PID, T: float) -> float:
    """How far the program's output moves when the measurement jumps by 1, at
    the sample where the proportional and derivative parts move it most. With a
    filter on the derivative that is the first sample. The integral part counts
    up to there, and goes on from there for as long as the error lasts. A filter
    that is fast for the sample period lets less through than :attr:`PID.jump`.
    """
    if not C.Kd and C.filter != "measurement":
        return abs(C.Kp + C.Ki * T / 2)
    if not C.Tf:
        return 2 * abs(C.Kd) / T + abs(C.Kp) + abs(C.Ki) * T / 2  # Tustin's derivative alternates between +-2 Kd/T
    if C.Tf > 1e4 * T:
        if C.filter != "measurement":
            return PID.jump.fget(C) + abs(C.Ki) * T / 2
        T = C.Tf / 1e4  # a shorter period makes no difference, only more samples
    num, den = (np.trim_zeros(c, "b") for c in polynomials(C.Kp, 0.0, C.Kd, C.Tf, C.filter))
    # p(s) with s = (2/T) (z - 1)/(z + 1), times (z + 1)^n
    n = len(den) - 1
    num, den = (sum(c * (2 / T) ** k * np.real(np.poly([1.0] * k + [-1.0] * (n - k)))
                    for k, c in enumerate(p[::-1])) for p in (num, den))
    samples = int(4 * C.Tf / T) + 10
    output = lfilter(num, den, np.ones(samples))
    k = int(np.argmax(np.abs(output)))
    # The integral part by the trapezoidal rule, of the measurement as it is or as filtered
    seen = np.ones(k + 1)
    if C.filter == "measurement":
        seen = lfilter(np.poly([-1.0] * n), den, seen)
    return float(abs(output[k] + C.Ki * T * (np.sum(seen) - seen[-1] / 2)))


def noise_ratio(C: PID, program: Program, wc: float) -> float:
    """The rms of the program's output over the rms of the measurement's noise,
    if each sample has its own independent error. It is infinite for an
    unstable loop, and for a PID without a filter. ``wc`` only sets the
    frequency scale of the calculation."""
    if C.kind == "pid":
        return np.inf
    return _rms(C, program.plant(wc), wc, program.T, program.response)


def h2_norm(C: PID, P: ct.TransferFunction, wc: float) -> float:
    """The H2 norm of ``C/(1 + C P)``. It is infinite for an unstable loop, and
    for a controller that still has a gain at high frequency: a PI, or a PIDF
    with the filter on its derivative. ``wc`` only sets the frequency scale of
    the calculation."""
    if C.Mn:
        return np.inf
    return _rms(C, P, wc, None, None)


def _rms(C, P, wc, T, response) -> float:
    num, den = (_scale(c, wc) for c in _loop(C, P))
    poles = np.roots(np.polyadd(num, den))
    if np.any(poles.real >= 0):
        return np.inf
    w = _frequencies(num, den, poles)
    if T and w[-1] * wc * T < 1e4:  # up to half the sample rate, which is at infinity here
        w = np.concatenate([w, np.geomspace(w[-1], 1e4 / (wc * T), int(100 * np.log10(1e4 / (w[-1] * wc * T))) + 2)[1:]])
    top, bottom = (np.polyval(_scale(c, wc), 1j * w) for c in polynomials(C.Kp, C.Ki, C.Kd, C.Tf, C.filter))
    if response is None:
        plant = [np.polyval(_scale(c, wc), 1j * w) for c in _coefficients(P)]
        loop = plant[0] / plant[1]
    else:
        loop = response(w * wc)
    return float(np.sqrt(np.sum(weights(w * wc, T) * np.abs(top / (bottom + top * loop)) ** 2)))
