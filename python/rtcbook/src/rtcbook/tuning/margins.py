"""What a loop does away from its design point.

The design equations fix one point of the Nyquist curve. :func:`check_loop`
looks at all of it: the closed-loop poles, every crossover and its margin, how
far the gain can change, and the peaks of the two sensitivity functions.

``Ms``, the peak of ``|S| = |1/(1 + L)|``, is one over the smallest distance
from the Nyquist curve to -1 (Åström & Murray (2021), section 12.2). It bounds
both classical margins: the gain can rise by at least ``Ms/(Ms - 1)``, and the
phase margin is at least ``2 asin(1/(2 Ms))``. Garpinger (2015) calls 1.2 to
2.0 the range of reasonable values, which is why the tuner warns above 2.
"""

from __future__ import annotations

import warnings
from dataclasses import dataclass

import control as ct
import numpy as np
from scipy.optimize import minimize_scalar

from .controllers import PID

__all__ = ["LoopCheck", "as_tf", "check_loop"]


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

    Converting a state-space model leaves rounding errors where the
    numerator's leading coefficients should be zero. Near the plant's fastest
    pole they are negligible, but they change the loop at high frequency.
    """
    num, den = _coefficients(ct.tf(L))
    w = max(wc, np.max(np.abs(np.roots(den)), initial=0.0))
    size = np.abs(num) * w ** np.arange(len(num) - 1.0, -1.0, -1.0)
    first = np.argmax(size > 1e-12 * np.max(size))
    return ct.tf(num[first:], den)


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
    stable = len(total) == len(den) and bool(np.all(poles.real < 0))
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")  # python-control's remarks on numerical accuracy
        gm, pm, _, _, w_pm, _ = ct.stability_margins(ct.tf(num, den), returnall=True)
    limits = [g for g in gm if np.isfinite(g)]
    if at_infinity < 0:
        limits.append(-1.0 / at_infinity)
    w = _frequencies(num, den, poles)

    def peak(top, limit):
        return max(_peak(lambda x: abs(np.polyval(top, 1j * x) / np.polyval(total, 1j * x)), w), limit)

    return LoopCheck(
        stable=stable,
        crossovers=tuple((float(f * wc), float(m)) for f, m in sorted(zip(w_pm, pm))),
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
    y = f(w)
    best = float(np.max(y))
    inner = np.flatnonzero((y[1:-1] >= y[:-2]) & (y[1:-1] >= y[2:]) & (y[1:-1] > 0.9 * best)) + 1
    for i in inner:
        found = minimize_scalar(lambda x: -f(x), bounds=(w[i - 1], w[i + 1]), method="bounded",
                                options={"xatol": 1e-9 * w[i]})
        best = max(best, -float(found.fun))
    return best
