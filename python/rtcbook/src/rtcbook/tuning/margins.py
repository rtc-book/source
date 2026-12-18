"""What a loop does away from its design point.

The design equations fix one point of the Nyquist curve. :func:`check_loop`
looks at all of it: the closed-loop poles, every crossover and its margin, how
far the gain can change, and the peaks of the two sensitivity functions.

``Ms``, the peak of ``|S| = |1/(1 + L)|``, is one over the smallest distance
from the Nyquist curve to -1 (Åström & Murray (2021), section 12.2). It bounds
both classical margins: the gain can rise by at least ``Ms/(Ms - 1)``, and the
phase margin is at least ``2 asin(1/(2 Ms))``. Garpinger (2015, pp. 33 and 64)
gives 1.2 to 2.0 as the range of reasonable values for Ms and for Mt, the peak
of ``|T| = |L/(1 + L)|``. That is why the tuner warns when Ms is above 2.
"""

from __future__ import annotations

import warnings
from dataclasses import dataclass

import control as ct
import numpy as np
from scipy.linalg import eigvals, matrix_balance
from scipy.optimize import minimize_scalar

from .controllers import PID

__all__ = ["LoopCheck", "as_tf", "cancelled_pole", "check_loop", "vanishes"]

_UNDAMPED = 1e-9  # a pole with less damping than this counts as undamped


@dataclass(frozen=True)
class LoopCheck:
    """The analysis of a loop ``L = C P``.

    ``crossovers`` lists every frequency (rad/s) where ``|L| = 1``, with its
    phase margin in degrees. ``gain_up`` and ``gain_down`` are the factors
    by which the loop gain can rise and fall before the closed loop goes
    unstable (``inf`` and ``0`` if it never does). ``high_frequency_gain``
    is ``|L|`` at infinite frequency. The margins, gain limits and peaks mean
    what they say only if ``stable`` is true.
    """

    stable: bool
    crossovers: tuple[tuple[float, float], ...]
    gain_up: float
    gain_down: float
    Ms: float
    Mt: float
    high_frequency_gain: float

    @property
    def phase_margin(self) -> float:
        """The smallest phase margin of all crossovers, in degrees."""
        return self._worst[1]

    @property
    def phase_margin_frequency(self) -> float:
        """The crossover frequency with the smallest phase margin, in rad/s."""
        return self._worst[0]

    @property
    def _worst(self) -> tuple[float, float]:
        return min(self.crossovers, key=lambda c: abs(c[1]), default=(np.nan, np.inf))


def as_tf(L, wc: float) -> ct.TransferFunction:
    """``L`` as a transfer function without false zeros.

    A transfer function that was converted from a state-space model can have
    rounding errors where the numerator's leading coefficients should be zero.
    Near the plant's fastest pole they are negligible, but they change the loop
    at high frequency, so they are dropped here.
    """
    num, den = _coefficients(_from_state_space(L, wc) if isinstance(L, ct.StateSpace) else L)
    if not len(num):
        raise ValueError("L is zero")
    w = max(wc, np.max(np.abs(np.roots(den)), initial=0.0))
    size = np.abs(num) * w ** np.arange(len(num) - 1.0, -1.0, -1.0)
    first = np.argmax(size > 1e-12 * np.max(size))
    return ct.tf(num[first:], den)


def vanishes(c: np.ndarray, s: complex, tolerance: float = 1e-10) -> bool:
    """Whether the polynomial ``c`` is zero at ``s``, but for rounding: its
    terms cancel to less than ``tolerance`` of their size."""
    return bool(abs(np.polyval(c, s)) <= tolerance * np.polyval(np.abs(c), abs(s)))


def cancelled_pole(P: ct.TransferFunction) -> complex | None:
    """A pole of ``P`` on the imaginary axis or to its right that a zero of
    ``P`` cancels. It stays a pole of the closed loop with any controller."""
    num, den = _coefficients(P)
    # The zeros are tried too: a repeated pole is computed less accurately
    # than the single zero that cancels one of its copies.
    for p in np.concatenate([np.roots(den), np.roots(num)]):
        if p.real >= -1e-6 * abs(p) and vanishes(num, p, 1e-9) and vanishes(den, p, 1e-9):
            return complex(p)
    return None


def check_loop(C: PID, P: ct.TransferFunction, wc: float) -> LoopCheck:
    """Analyze the loop of the controller ``C`` and the plant ``P``.

    ``wc`` only sets the frequency scale of the calculation.
    """
    # In the scaled variable s/wc the crossover is at 1, so the polynomials
    # stay well conditioned at any frequency.
    num, den = (_scale(c, wc) for c in _loop(C, P))
    total = np.polyadd(num, den)
    at_infinity = _limit(num, den)
    if not np.isfinite(at_infinity):
        return LoopCheck(False, (), np.nan, np.nan, np.inf, np.inf, np.inf)

    poles = np.roots(total)
    stable = len(total) == len(den) and bool(np.all(poles.real < -_UNDAMPED * np.abs(poles)))
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")  # python-control's remarks on numerical accuracy
        gm, pm, _, _, w_pm, _ = ct.stability_margins(ct.tf(num, den), returnall=True)
        at_wc = np.polyval(num, 1j) / np.polyval(den, 1j)
    crossovers = [(float(f * wc), float(m)) for f, m in zip(w_pm, pm)]
    # Where |L| touches 1 without crossing it, rounding can hide the crossover.
    if abs(abs(at_wc) - 1) < 1e-9 and not any(abs(f - 1) < 1e-6 for f in w_pm):
        crossovers.append((float(wc), float(np.angle(-at_wc, deg=True))))
    limits = [g for g in gm if np.isfinite(g)]
    if at_infinity < 0:
        limits.append(-1.0 / at_infinity)
    w = _frequencies(num, den, poles)

    def peak(top, limit):
        return max(_peak(lambda x: abs(np.polyval(top, 1j * x) / np.polyval(total, 1j * x)), w), limit)

    return LoopCheck(
        stable=stable,
        crossovers=tuple(sorted(crossovers)),
        gain_up=float(min((g for g in limits if g > 1), default=np.inf)),
        gain_down=float(max((g for g in limits if g < 1), default=0.0)),
        Ms=float(peak(den, _size(1.0, 1 + at_infinity))),
        Mt=float(peak(num, _size(at_infinity, 1 + at_infinity))),
        high_frequency_gain=float(abs(at_infinity)),
    )


def _size(a: float, b: float) -> float:
    return abs(a / b) if b else np.inf


def _coefficients(G: ct.TransferFunction) -> tuple[np.ndarray, np.ndarray]:
    num, den = ct.tfdata(G)
    return tuple(np.trim_zeros(np.atleast_1d(np.asarray(c[0][0], dtype=float)), "f") for c in (num, den))


def _from_state_space(L: ct.StateSpace, wc: float) -> ct.TransferFunction:
    """The transfer function of a state-space model, with its hidden modes.

    The usual conversion subtracts two characteristic polynomials, which loses
    a low-gain plant in the rounding errors, or it drops the modes that the
    input can't reach or the output can't see. This one finds the poles and
    zeros, and then uses the fewest zeros that reproduce the model's own
    frequency response: rounding turns zeros at infinity into large false ones.
    """
    A, B, C, D = (np.asarray(m, dtype=float) for m in (L.A, L.B, L.C, L.D))
    n = len(A)
    if n == 0:
        return ct.tf(D[0, 0], 1)
    # Scale the states, and time by the fastest pole, so that A is about 1.
    A, (scale, _) = matrix_balance(A, permute=False, separate=True)
    w = max(wc, np.max(np.abs(np.linalg.eigvals(A))))
    A, B, C = A / w, B / scale[:, None] / w, C * scale

    s = 1.01j * np.logspace(np.log10(wc / w) - 2, 2, 101)
    resolvent = np.linalg.inv(s[:, None, None] * np.eye(n) - A)
    exact = (C @ resolvent @ B + D)[:, 0, 0]
    noise = 1e-13 * (np.abs(C) @ np.abs(resolvent) @ np.abs(B) + np.abs(D))[:, 0, 0]
    if not np.any(exact):
        return ct.tf(0, 1)
    # How well the two must agree. Near the crossover, rounding is no excuse.
    tolerance = 1e-5 * np.abs(exact) + noise
    near = np.abs(np.log10(np.abs(s) * w / wc)) < 1
    tolerance[near] = np.minimum(tolerance, 1e-3 * np.abs(exact))[near]

    # The zeros are where [A - sI, B; C, D] is singular.
    b, c = np.linalg.norm(B) or 1.0, np.linalg.norm(C) or 1.0
    pencil = np.block([[A, B / b], [C / c, D / (b * c)]])
    with np.errstate(all="ignore"):
        zeros = np.divide(*eigvals(pencil, np.diag([1.0] * n + [0.0]), homogeneous_eigvals=True))
    zeros = zeros[np.isfinite(zeros)]
    zeros = zeros[np.argsort(np.abs(zeros))]
    den = np.real(np.poly(np.linalg.eigvals(A)))
    best = np.argmin(noise / np.maximum(np.abs(exact), noise))
    for m in range(min(len(zeros), n) + 1):
        num = np.atleast_1d(np.real(np.poly(zeros[:m])))
        shape = np.polyval(num, s) / np.polyval(den, s)
        gain = np.real(exact[best] / shape[best])
        if np.all(np.abs(gain * shape - exact) <= tolerance):
            return ct.tf(gain * num * w ** (n - np.arange(m, -1.0, -1.0)), den * w ** np.arange(n + 1.0))
    raise ValueError("this state-space model can't be converted to a transfer function accurately; "
                     "give L as a transfer function")


def _loop(C: PID, P: ct.TransferFunction) -> tuple[np.ndarray, np.ndarray]:
    """The numerator and denominator of ``C P``, with nothing cancelled."""
    num = np.trim_zeros(np.array([C.Kd + C.Kp * C.Tf, C.Kp + C.Ki * C.Tf, C.Ki]), "f")
    den = np.trim_zeros(np.array([C.Tf, 1.0, 0.0]), "f")
    plant_num, plant_den = _coefficients(P)
    return np.polymul(num, plant_num), np.polymul(den, plant_den)


def _scale(c: np.ndarray, wc: float) -> np.ndarray:
    return c * wc ** np.arange(len(c) - 1.0, -1.0, -1.0)


def _limit(num: np.ndarray, den: np.ndarray) -> float:
    """``num/den`` at infinite frequency."""
    if len(num) > len(den):
        return np.inf
    return float(num[0] / den[0]) if len(num) == len(den) else 0.0


def _frequencies(num, den, poles) -> np.ndarray:
    """A grid that covers every feature of the loop, dense around each
    closed-loop pole, where the narrow peaks are."""
    corners = np.abs(np.concatenate([np.roots(num), np.roots(den), poles, [1.0]]))
    corners = corners[corners > 0]
    lo, hi = np.log10(corners.min()) - 2, np.log10(corners.max()) + 2
    grid = [np.logspace(lo, hi, int(100 * (hi - lo)) + 1)]
    for p in poles:
        for center in (abs(p), abs(p.imag)):
            grid.append(center + abs(p.real) * np.linspace(-4, 4, 41))
    w = np.unique(np.concatenate(grid))
    return w[w > 0]


def _peak(f, w: np.ndarray) -> float:
    """The largest value of ``f`` near the grid ``w``."""
    with np.errstate(all="ignore"):
        y = f(w)
        if not np.all(np.isfinite(y)):
            return np.inf  # a closed-loop pole on the imaginary axis
        best = float(np.max(y))
        inner = np.flatnonzero((y[1:-1] >= y[:-2]) & (y[1:-1] >= y[2:]) & (y[1:-1] > 0.9 * best)) + 1
        for i in inner:
            found = minimize_scalar(lambda x: -f(x), bounds=(w[i - 1], w[i + 1]), method="bounded",
                                    options={"xatol": 1e-9 * w[i]})
            best = max(best, -float(found.fun))
    return best if np.isfinite(best) else np.inf
