"""The controller with the least load error that is still robust.

The designs in :mod:`rtcbook.tuning.designs` need a crossover frequency. This
module needs none. It looks for the controller that rejects load disturbances
best, among those that keep the loop robust:

- **Load error:** the integrated absolute error (IAE) after a unit step at the
  plant's input (:func:`load_error`).
- **Robust:** the peaks of ``|S| = |1/(1 + C P)|`` and ``|T| = |C P/(1 + C P)|``
  are both at most ``Ms``. Seen in the Nyquist plot, the curve of ``C P`` stays
  outside two circles near -1 (:func:`allowed_gains`).
- **Quiet,** if asked: the measurement noise in the controller's output is
  limited too, by one of three measures. ``Mn`` is the controller's gain at high
  frequency, which multiplies fast noise. The other two are for random noise:
  its rms in the output of a program, and the H2 norm
  (:mod:`rtcbook.tuning.noise`).

Åström, Panagopoulos & Hägglund (1998) design PI controllers under such
circles, for the most integral gain. The method here is that of Garpinger & Hägglund (2008),
described in detail in Garpinger (2009), chapter 4: search over the integral
and derivative times, and for each pair find the best gain that the circles
allow. The problem isn't convex, so no search of this kind can promise the
best design of all. This one starts from a wide scan, and the package's tests
compare it with published optima (Garpinger (2015), TFRT-7645).

With a limit on the noise, the filter is a third time to search over, and the
gain is also kept below what the limit allows. Šekara & Mataušek (2012) use
``Mn``. Garpinger (2015, eq. 3.12) states the problem with the H2 norm, for a
controller with a second-order filter on the measurement. Soltesz, Grimholt &
Skogestad (2017) limit the rms, also with that filter.

If a program runs the controller, its own peaks are kept within ``Ms`` too. If the
gain is still high near half the sample rate, the program can be unstable
although the continuous loop, with the delay of half a sample, is robust.

It differs from the published search in four ways:

- It also looks for the best gain inside an allowed range, not only where the
  curve touches a circle. Garpinger (2015, p. 42) says that touching is
  optimal for limits below about 1.8. With a lightly damped plant it can stop
  being so at a lower limit.
- It starts from a scan instead of the AMIGO rule, which needs a plant that
  looks like a first-order lag with a delay.
- A PIDF's filter acts on the derivative only, and its pole is tied to the
  crossover that results, as in the designs for a given crossover, unless
  the noise is limited. The filter is part of the loop that is optimized.
- The IAE comes from the closed loop's poles and residues, not from a
  simulation.
"""

from __future__ import annotations

from collections.abc import Callable
from dataclasses import dataclass

import control as ct
import numpy as np
from scipy.optimize import brentq, minimize, minimize_scalar

from .controllers import PID, polynomials
from .margins import _coefficients, _frequencies, _scale
from .noise import Program, weights

__all__ = ["RandomNoise", "allowed_gains", "least_error", "least_noise", "least_peak", "limits_gain", "load_error"]

_NO_BETTER = 1e-3  # a simpler type is returned unless the error falls by more than this fraction
_RATIOS = (0.03, 0.1, 0.25, 0.7, 2.0, 6.0, 30.0, 300.0)  # Td/Ti in the scan; the high ones are for resonant plants
_LOW_RATIOS = (0.003, 0.01)  # more of them if the noise is limited; they are for unstable plants
_FILTERS = (0.03, 0.1, 0.3, 1.0, 4.0, 15.0, 60.0, 300.0, 3000.0)  # Td/Tf in the scan, if the noise is limited
_PROGRAM_DIFFERS = 1e-3  # the frequency times T from which a program is looked at apart from the continuous loop
_STARTS = 3  # how many of the ratios to search from
_FILTER_STARTS = 6  # the same if the noise is limited, each with another Td/Tf
_SLOW_FILTERS = ((2.0, 1.5), (2.5, 2.5))  # Td and Tf times the frequency of a light resonance, for a filter on the measurement
_SAME = 0.005  # two starts with the same times Ti and Td and load errors this close lead to the same design
_TOP_PEAK = 2.0  # the unit of the peaks when the limit is being looked for
_MAX_STEPS = 50_000  # in one stretch of time of a load error
_ROUNDS = 6  # how often the search may be repeated with more frequencies


# --- the load error -------------------------------------------------------

def load_error(C: PID, P: ct.TransferFunction) -> float:
    """The integrated absolute error after a unit step at the input of ``P``.

    It is infinite if the closed loop is unstable. It is never below
    ``1/C.Ki``, the integral of the error itself, and equals that if the
    error doesn't change sign.
    """
    return _error(*_coefficients(P), (C.Kp, C.Ki, C.Kd), C.Tf, C.filter)


def _error(num: np.ndarray, den: np.ndarray, gains: tuple[float, float, float], Tf: float, filter=None) -> float:
    top, bottom = polynomials(*gains, Tf, filter)
    closed = np.polyadd(np.polymul(num, top), np.polymul(den, bottom))
    return _integral_of_size(np.polymul(num, bottom[:-1]), np.trim_zeros(closed, "f"))


def _integral_of_size(b: np.ndarray, a: np.ndarray) -> float:
    """The integral of ``|e(t)|`` over all time for the transform ``b/a``.

    With the poles ``p`` and residues ``r``, ``e`` is a sum of modes
    ``r exp(p t)``. Time is cut into stretches, each ending when a mode has
    died out, so that a fast mode needs a fine grid only while it lasts. All
    modes stay in the sum, because those of nearly equal poles are large and
    cancel each other.
    """
    if a[-1] / a[0] <= 0:
        return np.inf  # a pole at zero or to its right
    w = (a[-1] / a[0]) ** (1.0 / (len(a) - 1))  # makes the poles about 1; the integral stays the same
    b, a = _scale(b, w), _scale(a, w)
    p = np.roots(a)
    if np.max(p.real) >= 0:
        return np.inf
    gaps = _gaps(p)
    if np.min(np.abs(gaps) / np.abs(p)) < 1e-7:  # a repeated pole, which has no simple residues
        p = p * (1 + 1e-6 * np.arange(len(p)))
        gaps = _gaps(p)
    top = np.polyval(b, p) / a[0]
    r = top / np.prod(gaps, axis=1)

    # When each mode has died out, the longest-lived last. The size here leaves out
    # what nearly equal poles add to their residues, since that cancels in the sum.
    apart = np.maximum(np.abs(gaps), np.abs(p)[:, None])
    np.fill_diagonal(apart, 1.0)
    size = np.abs(top) / np.prod(apart, axis=1)
    end = np.log(np.maximum(size / (1e-7 * np.max(size)), 1.0)) / -p.real
    order = np.argsort(end)
    p, r, end = p[order], r[order], end[order]
    # A last mode without oscillation, or a last pair that does oscillate, has a closed form.
    single = abs(p[-1].imag) <= 1e-9 * abs(p[-1])
    pair = (len(p) > 1 and abs(p[-1].imag) > 0.1 * abs(p[-1])
            and abs(p[-2] - p[-1].conjugate()) < 1e-4 * abs(p[-1]))
    last = 1 if single else 2 if pair else 0

    total, start = 0.0, 0.0
    for i in range(len(p) - last):
        if end[i] > start:
            total += _size_between(p, r, start, end[i], np.max(np.abs(p[i:])))
            start = end[i]
    if single:
        total += abs(_sum_of_modes(p, r / p, np.array([start]))[0])
    elif pair:  # each half period repeats the one before it, smaller
        half = np.pi / abs(p[-1].imag)
        total += _size_between(p, r, start, start + half, abs(p[-1])) / -np.expm1(p[-1].real * half)
    return float(total)


def _size_between(p, r, start, stop, fastest) -> float:
    """The integral of ``|e|`` from ``start`` to ``stop``, where no mode faster
    than ``fastest`` is still alive.

    The integral of ``e`` is the sum of ``r/p exp(p t)``, so only the times
    where ``e`` changes sign are needed.
    """
    steps = int(np.ceil((stop - start) * fastest / 0.3))
    if steps > _MAX_STEPS:
        # Too many periods to find every change of sign. The samples are
        # spread unevenly, so that they can't keep step with the oscillation.
        i = np.arange(_MAX_STEPS)
        t = start + (stop - start) / _MAX_STEPS * (i + i * 0.6180339887 % 1)
        return float(np.mean(np.abs(_sum_of_modes(p, r, t))) * (stop - start))
    t, e = _on_even_grid(p, r, start, stop, steps)
    i = np.flatnonzero(e[:-1] * e[1:] < 0)
    if len(i):
        change = t[i] - e[i] * (t[i + 1] - t[i]) / (e[i + 1] - e[i])
        modes = r * np.exp(np.outer(change, p))
        at_change = np.sum(modes / p, axis=1).real
        value, slope = np.sum(modes, axis=1).real, np.sum(modes * p, axis=1).real
        # A step of Newton's method moves the change by -value/slope, and the integral there by this.
        with np.errstate(divide="ignore", invalid="ignore"):
            better = change - value / slope
            step = -0.5 * value**2 / slope
        at_change += np.where((better > t[i]) & (better < t[i + 1]), step, 0.0)
    else:
        at_change = np.empty(0)
    first, last = _sum_of_modes(p, r / p, np.array([start, stop]))
    return float(np.sum(np.abs(np.diff(np.concatenate([[first], at_change, [last]])))))


def _sum_of_modes(p, r, t) -> np.ndarray:
    return np.sum(r * np.exp(np.outer(t, p)), axis=1).real


def _on_even_grid(p, r, start, stop, steps) -> tuple[np.ndarray, np.ndarray]:
    """The times and the sum of modes at ``steps + 1`` even steps. With
    ``t = t1 + t2``, two short tables of exponentials give all of it."""
    h = (stop - start) / steps
    n = int(np.sqrt(steps)) + 1
    short, long = h * np.arange(n), start + h * n * np.arange(steps // n + 1)
    with np.errstate(all="ignore"):  # NumPy 2.2 raises false warnings for matrix products on macOS
        e = (r * np.exp(np.outer(long, p))) @ np.exp(np.outer(p, short))
    return start + h * np.arange(steps + 1), e.real.ravel()[:steps + 1]


def _gaps(p: np.ndarray) -> np.ndarray:
    gaps = p[:, None] - p
    np.fill_diagonal(gaps, 1.0)
    return gaps


# --- the limit on the peaks -----------------------------------------------

def allowed_gains(G: np.ndarray, Ms: float) -> list[tuple[float, float]]:
    """The ranges of ``K > 0`` that keep the peaks of S and T of the loop
    ``K G`` at ``Ms`` or less, for the frequency response ``G``.

    At one frequency, with ``x`` the real part of ``G`` and ``m = |G|^2``, the
    two conditions are quadratic in ``K`` (Garpinger (2009), chapter 4)::

        |1 + K G| >= 1/Ms         K^2 m + 2 K x + 1 - 1/Ms^2 >= 0
        |K G| <= Ms |1 + K G|     K^2 m (1 - 1/Ms^2) + 2 K x + 1 >= 0

    Each forbids the gains between its two roots. What no frequency forbids is
    allowed. The last range has no upper end. The closed loop is stable for
    all gains in a range or for none, which must be checked separately.
    """
    x, m = G.real, np.abs(G) ** 2
    q = 1.0 - 1.0 / Ms**2
    low, high = [], []
    for a, c in ((m, q), (m * q, 1.0)):
        square = x * x - a * c
        i = (square > 0) & (x < 0)
        root = np.sqrt(square[i]) - x[i]
        low.append(c / root)
        high.append(root / a[i])
    low, high = np.concatenate(low), np.concatenate(high)
    if not len(low):
        return [(0.0, np.inf)]
    order = np.argsort(low)
    low, high = low[order], np.maximum.accumulate(high[order])
    gaps = np.flatnonzero(low[1:] > high[:-1] * (1 + 1e-9))
    return [(0.0, float(low[0])), *((float(high[i]), float(low[i + 1])) for i in gaps), (float(high[-1]), np.inf)]


def limits_gain(P: ct.TransferFunction, kind: str, Ms: float, filter_ratio: float = 3.0,
                Mn: float | None = None, random: RandomNoise | None = None) -> bool:
    """Whether the plant limits the gain of a controller of this ``kind``.

    If it doesn't, a higher gain is always better and there is no least
    error. That happens if all zeros of ``P`` are in the left half-plane and
    the controller can turn the loop into an integrator at high frequency:
    with at most one more pole than zeros for a PI, and two for a PID. A real
    loop always has a limit, such as the delay of its sampling, so the answer
    is to put that into ``P``.

    A PIDF on a plant with two more poles than zeros gives the loop
    ``k/(s (s/filter_ratio + 1))`` at best, in units of the crossover. With a
    low ``filter_ratio`` its peaks can be above ``Ms``, and then the plant
    does limit the gain.

    A limit on ``Mn`` bounds the proportional and derivative parts for any
    plant. Then only the integral gain is left, which the peaks bound if the
    plant has more poles than zeros. A limit on the H2 norm is enough for any
    plant: below the crossover ``C S`` is about ``1/P``, so the norm bounds the
    crossover. A limit on the noise of a program isn't, because that has no
    frequencies above half the sample rate.
    """
    if random is not None and random.program is None:
        return True
    num, den = _coefficients(P)
    zeros = np.roots(num)
    if np.any(zeros.real >= -1e-6 * np.abs(zeros)):
        return True
    more_poles = len(den) - len(num)
    if Mn is not None:
        return more_poles > 0
    if kind != "pidf" or more_poles != 2:
        return more_poles > {"i": 0, "pi": 1, "pid": 2, "pidf": 2}[kind]
    s = 1j * np.geomspace(1e-3, 1e3 * max(1.0, filter_ratio), 2000)
    loop = np.hypot(1.0, 1.0 / filter_ratio) / (s * (s / filter_ratio + 1))
    return bool(np.max(np.maximum(1.0, np.abs(loop)) / np.abs(1 + loop)) > Ms)


# --- the search -----------------------------------------------------------

@dataclass(frozen=True)
class RandomNoise:
    """A limit on the random noise in the controller's output.

    ``most`` is the highest :func:`~rtcbook.tuning.noise.noise_ratio` for the
    ``program``, or the highest :func:`~rtcbook.tuning.noise.h2_norm` if there
    is none.
    """

    most: float
    program: Program | None = None


@dataclass(frozen=True)
class _ScaledNoise:
    """The limit in the search's units. Without a sample period ``T`` it is on
    the H2 norm."""

    most: float
    T: float | None


@dataclass(frozen=True)
class _ScaledProgram:
    """The plant as the program sees it, in the search's units, as a frequency
    response and as polynomials."""

    T: float
    response: Callable[[np.ndarray], np.ndarray]
    plant: tuple[np.ndarray, np.ndarray]


def _scaled_limits(random: RandomNoise | None, program: Program | None, unit: float, gain: float) -> dict:
    """The limit on random noise and the program in the search's units."""
    limits = {"random": None, "program": None}
    program = program or (random and random.program)
    if random is not None:
        limits["random"] = (_ScaledNoise(random.most * gain, random.program.T * unit) if random.program else
                            _ScaledNoise(random.most * gain / np.sqrt(unit), None))
    if program:
        num, den = (_scale(c, unit) for c in _coefficients(program.plant()))
        limits["program"] = _ScaledProgram(program.T * unit, lambda w: program.response(w * unit) / gain,
                                           (num / den[0] / gain, den / den[0]))
    return limits


@dataclass(frozen=True)
class _Found:
    """A design in the search's units: its load error, and its gains."""

    error: float
    kind: str
    gains: tuple[float, float, float]
    Tf: float = 0.0


def least_error(P: ct.TransferFunction, kind: str, Ms: float, filter_ratio: float = 3.0,
                Mn: float | None = None, *, random: RandomNoise | None = None, program: Program | None = None,
                filter: str = "derivative") -> PID | None:
    """The controller of this ``kind`` ("pi", "pid" or "pidf") with the least
    :func:`load_error` for ``P``, with the peaks of S and T at most ``Ms``.

    ``filter_ratio`` is the PIDF's filter pole over the highest crossover. If
    ``Mn`` is given, it is the most that the controller's gain at high frequency
    may be (:attr:`PID.Mn`), the search finds the filter, and ``filter_ratio``
    isn't used. A "pid" has no such limit, so it is never returned then.
    ``random`` is a limit on random noise instead, and works alike. Only with
    it can a PIDF have its ``filter`` on the ``"measurement"``. With a
    ``program``, or one in ``random``, its peaks of S and T are at most ``Ms`` as
    well, and it is stable.

    A simpler type is returned if the one asked for isn't better by more than
    0.1%. The result is ``None`` if no design meets the limits. ``P`` must
    limit the gain (:func:`limits_gain`).
    """
    if filter == "measurement" and random is None:
        raise ValueError("a filter on the measurement needs a limit on the random noise")
    num, den, unit, gain = _scaled(P)
    limits = {"Mn": np.inf if Mn is None else Mn * gain, "filter": filter, **_scaled_limits(random, program, unit, gain)}
    program = limits["program"]
    found, extra, starts = None, np.empty(0), {}
    for _ in range(_ROUNDS):
        found = _simplest(num, den, kind, Ms, filter_ratio, limits, extra, starts)
        if found is None:
            return None
        # The search's frequencies can miss a narrow peak. Then repeat it with more of them there.
        missed = _above(num, den, found, filter, 1.002 * Ms)
        if program:
            more = _above(*program.plant, found, filter, 1.002 * Ms)
            missed = np.concatenate([missed, more[more > _PROGRAM_DIFFERS / program.T]])
        if not len(missed):
            break
        extra = np.concatenate([extra, missed])
    Kp, Ki, Kd = (K / gain for K in found.gains)
    return PID(Kp, Ki * unit, Kd / unit, found.Tf / unit, found.kind, filter=filter if found.kind == "pidf" else None)


def least_peak(P: ct.TransferFunction, kind: str, filter_ratio: float | None = 3.0, *, random: RandomNoise | None = None,
               program: Program | None = None, filter: str = "derivative") -> float:
    """The lowest limit on the peaks of S and T that a controller of this
    ``kind`` was found to meet, or infinity if none was found that gives a
    stable loop. It tells how robust a loop with ``P`` can be. With a
    ``filter_ratio`` of ``None``, a PIDF may have any filter. A ``program`` must
    be as robust. The noise may be as high as it likes."""
    num, den, unit, gain = _scaled(P)
    limits = _scaled_limits(random, program, unit, gain)
    if random is not None:
        search = _Search(num, den, _TOP_PEAK, filter=filter, **limits)
    elif kind == "pidf" and filter_ratio is None:
        search = _Search(num, den, _TOP_PEAK, Mn=1.0, filter=filter, **limits)  # see least_noise
    else:
        search = _Search(num, den, _TOP_PEAK, filter_ratio if kind == "pidf" else None, **limits)
    return search.most_robust(kind)[0] * _TOP_PEAK


def least_noise(P: ct.TransferFunction, kind: str, Ms: float, *, random: RandomNoise | None = None,
                program: Program | None = None, filter: str = "derivative") -> float:
    """The lowest ``Mn`` of a "pi" or "pidf" that was found to keep the peaks of
    S and T at ``Ms`` or less, or infinity if none was. With ``random``, it is
    the lowest value of that measure instead. It is zero, unless the loop needs
    a controller of some strength to be stable."""
    num, den, unit, gain = _scaled(P)
    limits = _scaled_limits(random, program, unit, gain)
    if random is not None:
        return _Search(num, den, Ms, filter=filter, **limits).quietest(kind)[0] * random.most / limits["random"].most
    # The limit of the search only marks the frequencies that matter, and that the filter is free.
    return _Search(num, den, Ms, Mn=1.0, **limits).quietest(kind)[0] / gain


def _scaled(P) -> tuple[np.ndarray, np.ndarray, float, float]:
    """The plant in the search's units of frequency and gain, and the units."""
    num, den = _coefficients(P)
    corners = _sizes(np.concatenate([np.roots(num), np.roots(den)]))
    unit = float(np.exp(np.mean(np.log(corners))))
    num, den = _scale(num, unit), _scale(den, unit)
    num, den = num / den[0], den / den[0]
    gain = float(np.max(np.abs(num)))
    return num / gain, den, unit, gain


def _simplest(num, den, kind, Ms, filter_ratio, limits, extra, starts) -> _Found | None:
    """The best design, or a simpler one that is as good. ``starts`` keeps the
    points to search from for the next round."""
    search = _Search(num, den, Ms, extra=extra, **limits)
    best = search.integrator()
    # The H2 norm of a loop with a PI is infinite.
    pi = None if search.random and search.random.T is None else search.times("pi", starts)
    if pi and not (best and best.error <= (1 + _NO_BETTER) * pi.error):
        best = pi
    if kind != "pi":
        if kind == "pidf" and not search.free:
            search = _Search(num, den, Ms, filter_ratio, extra, program=limits["program"])
        pid = search.times(kind, starts, pi)
        if pid and not (best and best.error <= (1 + _NO_BETTER) * pid.error):
            best = pid
    return best


def _sizes(roots: np.ndarray) -> np.ndarray:
    """The frequencies of poles and zeros, without those at zero."""
    size = np.abs(roots)
    size = size[size > 1e-9 * np.max(size, initial=0.0)]
    return size if len(size) else np.ones(1)


def _resonances(roots: np.ndarray) -> list[tuple[float, float]]:
    """The light resonances (or notches) among the poles (or zeros), as
    (frequency, width). An undamped one is moved by a billionth, because a
    response has no value at the pole itself."""
    return [(x.imag * (1 + 1e-9) if abs(x.real) < 1e-9 * abs(x) else x.imag, max(abs(x.real), 1e-4 * abs(x)))
            for x in roots if x.imag > 0 and abs(x.real) < 0.2 * abs(x)]


def _above(num, den, found: _Found, filter: str, limit: float) -> np.ndarray:
    """Frequencies where the peaks of S or T are above ``limit``."""
    controller = polynomials(*found.gains, found.Tf, filter)
    top, bottom = (np.polymul(a, np.trim_zeros(b, "f")) for a, b in zip((num, den), controller))
    w = _frequencies(top, bottom, np.roots(np.polyadd(top, bottom)))
    loop = np.polyval(top, 1j * w) / np.polyval(bottom, 1j * w)
    return w[np.maximum(1.0, np.abs(loop)) > limit * np.abs(1 + loop)]


class _Search:
    """The search for one plant and one limit.

    A controller is a gain ``K`` times a shape ``(p, i, d, Tf)``, which stands
    for ``p + i/s + d s/(Tf s + 1)``, or for the same parts with a filter on the
    measurement. The search finds the shape, and then the best ``K`` in the
    ranges allowed for it.

    With a ``filter_ratio``, the shape has no ``Tf``. The crossover ``wc`` sets
    both the filter, ``Tf = 1/(filter_ratio wc)``, and the gain, ``|K ... P| = 1``
    at ``wc``. Then the allowed ranges are ranges of ``wc``. Below, ``x`` is
    either ``K`` or ``wc``.

    ``also`` has other frequencies that matter, besides the plant's corners.
    """

    def __init__(self, num, den, Ms, filter_ratio=None, extra=(), Mn=np.inf, random=None, program=None, filter="derivative",
                 also=()):
        self.num, self.den, self.Ms, self.ratio, self.Mn = num, den, Ms, filter_ratio, Mn
        self.random, self.program, self.filter = random, program, filter
        self.free = Mn < np.inf or random is not None  # whether the filter is a time to search over
        zeros, poles = np.roots(num), np.roots(den)
        corners = np.concatenate([_sizes(np.concatenate([zeros, poles])), also])
        # Resonances and notches, as (frequency, width). A light resonance can
        # force the crossover down by as much as its width, so that counts as a
        # corner too.
        light, notches = _resonances(poles), _resonances(zeros)
        self.slowest, self.fastest = min([*corners, *(width for _, width in light)]), np.max(corners)
        if Mn < np.inf:
            # A limit on the noise sets a crossover that can be far from the plant's corners. Here it is
            # from what the plant is like far above them, and far below them if it has integrators.
            poles_at_zero = len(den) - len(np.trim_zeros(den, "b"))
            if len(den) > len(num):
                self.fastest = max(self.fastest, abs(Mn * num[0] / den[0]) ** (1 / (len(den) - len(num))))
            if poles_at_zero:
                self.slowest = min(self.slowest, abs(Mn * num[-1] / den[-1 - poles_at_zero]) ** (1 / poles_at_zero))
        if random:
            # The same for random noise. Below the crossover C S is about 1/P, so for P = b/s^n the H2 norm is
            # at least that of s^n/b up to the crossover. The delay of a program already bounds it from above.
            norm = random.most / (np.sqrt(random.T) if random.T else 1.0)

            def crossover(b, n):
                return (norm * abs(b) * np.sqrt((2 * n + 1) * np.pi)) ** (1 / (n + 0.5))

            poles_at_zero = len(den) - len(np.trim_zeros(den, "b"))
            self.slowest = min(self.slowest, crossover(num[-1] / den[-1 - poles_at_zero], poles_at_zero))
            if not random.T:
                self.fastest = max(self.fastest, crossover(num[0] / den[0], len(den) - len(num)))
        self.light = light
        sharp = light + notches
        if program:  # Its resonances are at other frequencies.
            for c in program.plant:
                sharp += _resonances(np.roots(c))
        # Above this Td/Ti the controller's zeros have 200 times less damping than the plant, and the
        # proportional part is negligible.
        self.most_ratio = 1e4 * max([1.0, *(center / width for center, width in light + notches)]) ** 2
        w = [_spread(1e-4 * self.slowest, 1e-2 * self.slowest, 50), _spread(1e-2 * self.slowest, 1e3 * self.fastest, 200)]
        self.w = np.unique(np.concatenate([*w, extra, *(_near(*root, 60) for root in sharp)]))
        # The response has no value at an undamped pole, so move a point that is exactly there by a billionth.
        self.w = np.where(np.polyval(den, 1j * self.w) == 0, self.w * (1 + 1e-9), self.w)
        self.s = 1j * self.w
        self.P = np.polyval(num, self.s) / np.polyval(den, self.s)
        # Next to a light resonance the allowed crossovers can be a very narrow range.
        x = [_spread(1e-3 * self.slowest, 30 * self.fastest, 10), *(_near(center, 0.2 * width, 30) for center, width in light)]
        self.crossovers = np.unique(np.concatenate(x))
        # The random noise and the program need higher frequencies too.
        self.wide = random is not None or program is not None
        if self.wide:
            top = max(1e3 * self.w[-1] if random and not random.T else self.w[-1], 2e5 / program.T if program else 0.0)
            v = np.concatenate([self.w, _spread(self.w[-1], top, 30)[1:]])
            self.wide_s = 1j * v
            # Far below the sample rate the program's loop is the same as the continuous one. They are apart by
            # a phase of half a sample if the plant has as many zeros as poles, because the program sees such a
            # plant's direct path without the delay.
            self.fast = v > (_PROGRAM_DIFFERS / program.T if program else np.inf)
            self.program_P = program.response(v) if program else np.zeros(len(v))
        if random:
            self.noise_weights = weights(v, random.T)
            self.noise_P = self.program_P if random.T else np.polyval(num, self.wide_s) / np.polyval(den, self.wide_s)

    # The allowed ranges

    def ranges(self, shape, bound) -> list[tuple[float, float]]:
        """The allowed ranges of ``x``, some of whose designs may have a load
        error below ``bound``."""
        if self.ratio is None:
            # Above the last frequency the loop gain only falls, and no
            # gain below 1 - 1/Ms can break the limit.
            cap = (1 - 1 / self.Ms) / self._gain_at_top(shape, shape[3])
            if self.Mn < np.inf and shape[0] + shape[2] > 0:
                cap = min(cap, self.Mn / _gain_at_infinity(shape))
            c = self._response(shape, self.wide_s if self.wide else self.s, shape[3])
            found = [(low, min(high, cap)) for low, high in self._allowed(c) if low < cap]
            if self.random:
                found = self._quiet(found, c, shape)
            return [(low, high) for low, high in found if low == 0 or self._runs(high, shape)] if self.program else found
        x = self._points(shape)
        worth = 1 / self._integral(x, shape) < bound
        if not np.any(worth):
            return []
        peak = np.full(len(x), np.inf)
        peak[worth] = self._peak(x[worth], shape, coarse=True)
        found = []
        for i in range(1, len(x) - 1):
            top = None
            if peak[i] <= 1 < peak[i + 1]:  # the upper end of a range
                top = self._top(x[i], x[i + 1], shape)
            # A range can be too narrow for the scan. It shows as a dip in the peak.
            if top is None and peak[i] < 2 and peak[i] <= peak[i - 1] and peak[i] <= peak[i + 1]:
                top = self._dip(x[i - 1], x[i + 1], shape)
            if top is not None:
                low = i
                while low > 0 and peak[low - 1] <= 1:
                    low -= 1
                if self._runs(top, shape):
                    found.append((min(x[low], top) if peak[i] <= 1 else top, top))
        return found

    def _allowed(self, c) -> list[tuple[float, float]]:
        """The ranges of the gain that keep the peaks within ``Ms``, of the
        continuous loop and of the program's if there is one. ``c`` is the
        shape's response at the search's frequencies, with the higher ones if it
        needs them."""
        if not self.program:
            return allowed_gains(self.P * c[:len(self.P)], self.Ms)
        return allowed_gains(np.concatenate([self.P * c[:len(self.P)], (self.program_P * c)[self.fast]]), self.Ms)

    def _quiet(self, ranges, c, shape) -> list[tuple[float, float]]:
        """The parts of the ranges where the random noise is within its limit."""
        noise, most, found = self._noise(c), np.log(self.random.most), []
        for low, high in ranges:
            x, lowest = np.log(high), np.log(max(low, 1e-9 * high))
            if noise(x)[0] > most:
                x = self._quiet_gain(noise, most, lowest, x, shape)
                if x is None:
                    continue
            # Close to where the loop goes unstable, less gain can mean more noise.
            if low > 0 and x - lowest > 1e-3 and noise(lowest)[0] > most + 1e-6:
                low = np.exp(brentq(lambda y: noise(y)[0] - most - 1e-6, lowest, x, xtol=1e-4))
            found.append((float(low), float(np.exp(x))))
        return found

    def _points(self, shape) -> np.ndarray:
        """The crossovers to scan."""
        return self.crossovers

    def _integral(self, wc, shape):
        """The integral gain for a crossover at ``wc``."""
        return self._gain(wc, shape) * shape[1]

    def _runs(self, x, shape) -> bool:
        """Whether the program is stable, if there is one. In a range of gains
        that starts at zero it is if the continuous loop is."""
        if not self.program:
            return True
        gains, Tf = self._gains(x, shape)
        top, bottom = polynomials(*gains, Tf, self.filter)
        num, den = self.program.plant
        closed = np.trim_zeros(np.polyadd(np.polymul(num, top), np.polymul(den, bottom)), "f")
        return bool(np.all(np.roots(closed).real < 0))

    def _quiet_gain(self, noise, most, low, high, shape) -> float | None:
        """The logarithm of the highest gain between two others where the noise
        is within its limit. It isn't at the upper one."""
        # Newton's method from the top. The slope is 1 for a low gain, and seldom far from it.
        x, (over, slope) = high, noise(high)
        for _ in range(12):
            if slope < 0.2:
                break
            x -= (over - most) / slope
            if not low <= x <= high:
                break
            over, slope = noise(x)
            if abs(over - most) < 1e-7:
                return x
        if noise(low)[0] > most:
            # Either the range is too noisy or the least noise is inside it.
            if not np.isfinite(self.error(np.exp((low + high) / 2), shape)):
                return None
            scan = np.linspace(low, high, 14)[1:-1]
            quiet = [x for x in scan if noise(x)[0] <= most]
            if not quiet:
                return None
            low = quiet[-1]
        return brentq(lambda y: noise(y)[0] - most, low, high, xtol=1e-8)

    def _noise(self, c):
        """A function of the logarithm of the gain. It returns the logarithm of
        the random noise and its slope. ``c`` is the shape's response."""
        loop = c * self.noise_P
        size, x, m = self.noise_weights * np.abs(c) ** 2, loop.real, np.abs(loop) ** 2

        def noise(log):
            K = np.exp(log)
            distance = 1 + 2 * K * x + K * K * m  # |1 + K G|^2
            each = size / distance
            total = each.sum()
            return log + 0.5 * np.log(total), (each / distance * (1 + K * x)).sum() / total

        return noise

    def _response(self, shape, s, Tf):
        """The frequency response of a shape."""
        p, i, d, _ = shape
        if self.filter == "measurement":
            x = s * Tf
            return (p + i / s + d * s) / (1 + x + x * x / 2)
        return p + i / s + d * s / (1 + s * Tf)

    def _top(self, low, high, shape) -> float | None:
        """The highest allowed crossover from ``low`` up, where ``high`` isn't
        allowed. ``None`` if ``low`` isn't either."""
        for _ in range(5):
            x = np.geomspace(low, high, 8)
            allowed = self._peak(x, shape) <= 1
            if not allowed[0]:
                return None
            if np.all(allowed):
                return high
            i = int(np.argmin(allowed))
            low, high = x[i - 1], x[i]
        return low

    def _dip(self, low, high, shape) -> float | None:
        """The highest allowed crossover in a dip of the peak, or ``None`` if
        the dip stays above the limit."""
        inside = self._inside(low, high, shape)
        return inside and self._top(*inside[1:], shape)

    def _inside(self, low, high, shape) -> tuple[float, float, float] | None:
        """An allowed crossover in a dip of the peak, between two that aren't
        allowed, or ``None``."""
        for step in range(4):
            x = np.geomspace(low, high, 12)
            peak = self._peak(x, shape)
            i = int(np.argmin(peak))
            if peak[i] <= 1:
                return x[0], x[i], x[-1]
            if peak[i] > 1 + 4 * 0.5**step:
                return None
            low, high = x[max(i - 1, 0)], x[min(i + 1, 11)]
        return None

    def _gain(self, wc, shape):
        """The gain ``K`` that puts a crossover at ``wc``."""
        s = 1j * wc
        P = np.polyval(self.num, s) / np.polyval(self.den, s)
        return 1 / np.abs(P * self._response(shape, s, self._filter(wc, shape)))

    def _filter(self, wc, shape):
        """The filter's time constant for a crossover at ``wc``."""
        return shape[3] + 0.0 * wc if self.ratio is None else 1 / (self.ratio * wc)

    def _peak(self, wc, shape, coarse=False) -> np.ndarray:
        """The larger peak of S and T over ``Ms`` for each crossover in ``wc``,
        or infinity where ``wc`` isn't the highest crossover."""
        keep = slice(None, None, 4) if coarse else slice(None)
        s, P = self.s[keep], self.P[keep]
        Tf = self._filter(wc, shape)
        K = self._gain(wc, shape)
        loop = K[:, None] * P * self._response(shape, s, Tf[:, None])
        size = np.abs(loop)
        with np.errstate(divide="ignore"):
            peak = np.max(np.maximum(1.0, size) / np.abs(1 + loop), axis=1) / self.Ms
        if self.program:
            s, P = self.wide_s[self.fast][keep], self.program_P[self.fast][keep]
            program = K[:, None] * P * self._response(shape, s, Tf[:, None])
            peak = np.maximum(peak, np.max(np.maximum(1.0, np.abs(program)) / np.abs(1 + program), axis=1) / self.Ms)
        higher = np.any((size >= 1) & (self.w[keep] > wc[:, None] * (1 + 1e-6)), axis=1)
        peak[higher | (K * self._gain_at_top(shape, Tf) > 1 - 1 / self.Ms)] = np.inf
        return peak

    def _gain_at_top(self, shape, Tf):
        """A bound on the loop gain at the last frequency and above it, for
        ``K = 1``. It adds the sizes of the controller's parts, because the
        integral and the derivative can cancel at a single frequency."""
        p, i, d, _ = shape
        w = self.w[-1]
        if self.filter == "measurement":
            size = np.sqrt(1 + (w * Tf) ** 4 / 4)
            # On a plant with as many zeros as poles the derivative can still rise above w, to d/Tf.
            rises = (len(self.num) == len(self.den)) & (0 < w * Tf) & (w * Tf < np.sqrt(2))
            return abs(self.P[-1]) * ((p + i / w) / size + d * np.where(rises, 1 / np.maximum(Tf, 1e-300), w / size))
        return abs(self.P[-1]) * (p + i / w + d * w / np.hypot(1.0, w * Tf))

    # The best design

    def error(self, x, shape) -> float:
        return _error(self.num, self.den, *self._gains(x, shape), self.filter)

    def _gains(self, x, shape) -> tuple[tuple[float, float, float], float]:
        """The controller's gains and its ``Tf``."""
        K, Tf = (x, shape[3]) if self.ratio is None else (float(self._gain(x, shape)), float(self._filter(x, shape)))
        return tuple(K * g for g in shape[:3]), Tf

    def best(self, shape, bound=np.inf) -> tuple[float, float]:
        """The least load error for a shape, and its ``x``. Designs that can't
        be better than ``bound`` are skipped: no load error is below ``1/Ki``."""
        least, at = np.inf, np.nan
        for low, high in self.ranges(shape, bound):
            if 1 / self._gains(high, shape)[0][1] >= min(bound, least):
                continue
            error, x = self.error(high, shape), high
            # Usually the best is at the top. If backing off helps, look inside.
            if error < np.inf and 0.97 * high > low and self.error(0.97 * high, shape) < error:
                inside = minimize_scalar(lambda y: self.error(np.exp(y), shape), method="bounded",
                                         bounds=(np.log(max(low, high / 30)), np.log(high)), options={"xatol": 1e-3})
                if inside.fun < error:
                    error, x = float(inside.fun), float(np.exp(inside.x))
            if error < least:
                least, at = error, x
        return least, at

    def integrator(self) -> _Found | None:
        return self._found("i", (0.0, 1.0, 0.0, 0.0))

    def _variables(self, kind) -> int:
        """How many times there are to search over: Ti, then Td, then Tf."""
        return 1 if kind == "pi" else 3 if self.free else 2

    def times(self, kind, starts, pi=None) -> _Found | None:
        """The best design over the integral, derivative and filter times.

        It searches from the points that ``starts`` has for this kind, as (load
        error, Ti, Td, Tf), and puts better ones there. If there are none, it
        scans for them. ``pi`` is the best PI, a start for the others.
        """
        n = self._variables(kind)
        points = [(self.best(_shape(np.log(x)))[0], *x) for _, *x in starts.get(kind, [])]
        points = [point for point in points if point[0] < np.inf]
        if not points:
            if pi:
                Ti = pi.gains[0] / pi.gains[1]
                points = [(pi.error, *(Ti, 0.01 * Ti, 0.005 * Ti)[:n])]
            points += self._scan(n, min((point[0] for point in points), default=np.inf))
        if not points:
            # The scan can miss a small region of allowed designs. These lead into it.
            noise, logs = self.quietest(kind) if self.free else (0.0, None)
            if noise > (self.random.most if self.random else self.Mn):
                return None
            leads = [self.most_robust(kind)[1]] + ([logs] if self.free else [])
            points = [(self.best(_shape(logs))[0], *np.exp(logs)) for logs in leads]
            points = [point for point in points if point[0] < np.inf]
            if not points:
                return None
        rough = [self._descend(np.log(point[1:1 + n]), point[0], 0.3, 1e-2) for point in points]
        rough.sort(key=lambda result: result[0])
        least, x = rough[0]
        # Searches that ended at the same error most likely met, so one of them is enough for the next round.
        starts[kind] = [(error, *np.exp(y)) for i, (error, y) in enumerate(rough)
                        if i == 0 or error > (1 + _NO_BETTER) * rough[i - 1][0]]
        if n == 3:
            # With two limits the best design is often in a corner, where every step in one direction breaks one.
            for step in (0.3, -0.3, 0.1, -0.1, 0.03, -0.03):
                least, x = min((least, x), self._descend(x, least, step, 1e-4), key=lambda result: result[0])
            return self._found(kind, _shape(x))
        for step in (0.05, 0.02, 0.02, 0.02):  # a simplex can get stuck where the load error has a crease
            error, x = self._descend(x, least, step, 1e-4)
            if error > (1 - 1e-5) * least:
                break
            least = error
        return self._found(kind, _shape(x))

    def _grid(self, n):
        """The times Ti, Td and Tf to scan, one list for each ratio Td/Ti, or
        for each pair of ratios Td/Ti and Td/Tf."""
        times = _spread(0.03 / self.fastest, 1e3 / self.slowest, 8)
        if n == 1:
            return [[(Ti,) for Ti in times]]
        # With a high ratio the proportional part is small, and sqrt(Ti Td) is what matters.
        ratios = _RATIOS if n == 2 else _LOW_RATIOS + _RATIOS
        grid = [[(T / max(1.0, np.sqrt(ratio)), T * min(ratio, np.sqrt(ratio))) for T in times] for ratio in ratios]
        # Controller zeros on a light resonance of the plant, and near it
        for center, width in self.light:
            grid.append([(2 * width / center**2 * x, x / (2 * width)) for x in (0.8, 0.9, 1.0, 1.1, 1.25, 1.5, 2.0)])
        if n == 2:
            return grid
        # With a filter pole far below the controller's zeros, the derivative part is only more proportional
        # gain. These PIs in disguise would crowd out the better starts.
        rows = [[(Ti, Td, Td / N) for Ti, Td in row if Td / N < 3 * Ti * (1 + N)] for row in grid for N in _FILTERS]
        return [row for row in rows if row]

    def _scan(self, n, best) -> list[tuple[float, ...]]:
        """The best points of a few of the ratios Td/Ti."""
        scanned = []
        for row in self._grid(n):
            top = (np.inf,)
            for x in row:
                error, _ = self.best(_shape(np.log(x)), min(top[0], 4 * best))
                if error < top[0]:
                    top = (error, *x)
                    best = min(best, error)
            if top[0] < np.inf:
                scanned.append(top)
        scanned.sort()
        if n < 3:
            return scanned[:_STARTS]
        # Neighbours lead to the same design, so take the best point for each ratio Td/Tf.
        best_of = {}
        for point in scanned:
            # If the noise is far below its limit, all fast filters give nearly the same design. One of them is
            # enough, and the others would crowd out the slow ones.
            if self.random and any(np.allclose(point[1:3], other[1:3]) and point[0] < (1 + _SAME) * other[0]
                                   for other in best_of.values()):
                continue
            best_of.setdefault(round(np.log(point[2] / point[3]), 6), point)
        return list(best_of.values())[:_FILTER_STARTS] + self._beside_resonances(best)

    def _beside_resonances(self, best) -> list[tuple[float, ...]]:
        """Starts for a filter on the measurement that is about as slow as a
        light resonance of the plant. It turns the loop's phase there so far
        that the resonance does no harm, and that often allows more gain. In
        the scan, faster filters crowd these out."""
        if self.filter != "measurement":
            return []
        found = []
        for center, _ in self.light:
            for Td, Tf in _SLOW_FILTERS:
                top = (np.inf,)
                for Ti in _spread(0.3 / center, 1e3 / self.slowest, 8):
                    x = (Ti, Td / center, Tf / center)
                    error, _ = self.best(_shape(np.log(x)), min(top[0], 4 * best))
                    if error < top[0]:
                        top = (error, *x)
                if top[0] < np.inf:
                    found.append(top)
        return found

    def most_robust(self, kind) -> tuple[float, np.ndarray]:
        """The least peak of S and T over ``Ms`` for a stable loop, and the
        logarithms of its times."""
        return self._lowest(kind, self._least_peak)

    def quietest(self, kind) -> tuple[float, np.ndarray]:
        """The least gain at high frequency, or the least random noise if that
        is limited, for a stable loop whose peaks are at most ``Ms``, and the
        logarithms of its times."""
        noise, logs = self._lowest(kind, self._least_noise)
        if noise == np.inf:  # it doesn't tell which way to go, but the peak does
            peak, logs = self.most_robust(kind)
            if peak < 1:
                noise, logs = self._lower(self._least_noise, logs)
        return noise, logs

    def _lowest(self, kind, function) -> tuple[float, np.ndarray]:
        """The lowest value of ``function`` of a shape that was found, and the
        logarithms of the shape's times."""
        scanned = sorted((function(_shape(np.log(x)), coarse=True), *x) for row in self._grid(self._variables(kind)) for x in row)
        best = (scanned[0][0], np.log(scanned[0][1:]))
        for value, *x in scanned[:_STARTS]:
            if 0 < value < np.inf:
                best = min(best, self._lower(function, np.log(x)), key=lambda b: b[0])
        return best

    def _lower(self, function, x) -> tuple[float, np.ndarray]:
        """The lowest value of ``function`` near the shape with the logarithms ``x``."""
        # With times far from the plant's own, rounding makes an unstable loop look stable.
        low, high = (np.log(1e-6 / self.fastest), np.log(1e6 / self.slowest)) if self.free else (-np.inf, np.inf)

        def value(y):
            return min(function(_shape(y)), 1e300) if np.all((low < y) & (y < high)) else 1e300

        result = minimize(value, x, method="Nelder-Mead",
                          options={"initial_simplex": np.vstack([x, x + 0.3 * np.eye(len(x))]),
                                   "xatol": 1e-3, "fatol": 1e-5 * value(x), "maxiter": 200})
        return float(result.fun) if result.fun < 1e300 else np.inf, result.x

    def _least_noise(self, shape, coarse=False) -> float:
        """The least gain at high frequency for this shape with a stable loop
        that keeps to ``Ms``, or the least random noise if that is limited."""
        c = self._response(shape, self.wide_s if self.wide else self.s, shape[3])
        for low, high in self._allowed(c):
            K = min(1.0001 * low, high) if low > 0 else 1e-3 * min(high, 1.0)
            if np.isfinite(self.error(K, shape)) and (low == 0 or self._runs(K, shape)):
                if low == 0:
                    return 0.0
                if not self.random:
                    return low * _gain_at_infinity(shape)
                noise = self._noise(c)
                return float(np.exp(min(noise(x)[0] for x in np.linspace(np.log(K), np.log(max(K, min(high, 30 * low))), 12))))
        return np.inf

    def _least_peak(self, shape, bound=np.inf, coarse=False) -> float:
        """The least peak over ``Ms`` for this shape with a stable loop."""
        x = self._points(shape)
        peak = self._peak(x, shape, coarse=True)
        padded = np.concatenate([[np.inf], peak, [np.inf]])
        dips = np.flatnonzero((peak < np.inf) & (peak <= padded[:-2]) & (peak <= padded[2:]))
        for i in dips[np.argsort(peak[dips])]:
            at = float(self._gain(x[i], shape)) if self.ratio is None else x[i]
            if np.isfinite(self.error(at, shape)) and self._runs(at, shape):
                if coarse:
                    return float(peak[i])
                low, best, high = x[max(i - 1, 0)], x[i], x[min(i + 1, len(x) - 1)]
                for _ in range(3):
                    y = np.union1d(np.geomspace(low, high, 10), [best])
                    fine = self._peak(y, shape)
                    k = int(np.argmin(fine))
                    low, best, high = y[max(k - 1, 0)], y[k], y[min(k + 1, len(y) - 1)]
                return float(fine[k])
        return np.inf

    def _descend(self, x, error, step, tolerance) -> tuple[float, np.ndarray]:
        """The Nelder-Mead method over the logarithms of the times."""
        result = minimize(
            lambda y: min(self.best(_shape(y), 5 * error)[0], 1e300) if self._matters(y) else 1e300, x, method="Nelder-Mead",
            options={"initial_simplex": np.vstack([x, x + step * np.eye(len(x))]),
                     "xatol": tolerance, "fatol": 0.01 * tolerance * error, "maxiter": 400})
        return float(result.fun), result.x

    def _matters(self, logs) -> bool:
        """Whether the proportional part and the filter are more than
        negligible. Where they aren't, the load error is flat, and a search
        would never end."""
        ratio = logs[1] - logs[0] if len(logs) > 1 else 0.0
        if len(logs) > 2 and logs[2] - max(logs[0], logs[1]) > np.log(1e4):
            return False  # a filter so slow that the derivative part is another proportional one
        if len(logs) > 2 and self.program and logs[2] < np.log(1e-4 * self.program.T):
            return False  # a filter so fast that the program doesn't notice it
        return ratio < np.log(self.most_ratio) and logs[0] + max(0.0, ratio / 2) > np.log(1e-3 / self.fastest)

    def _found(self, kind, shape) -> _Found | None:
        if self.filter == "measurement" and kind == "pidf":
            # The best design can be a PI with a filtered measurement. Then nothing stops the derivative time
            # from shrinking until the analysis overflows. This much of it makes no difference to the loop.
            shape = (*shape[:2], max(shape[2], 1e-6 * shape[3]), shape[3])
        error, x = self.best(shape)
        if not np.isfinite(error):
            return None
        return _Found(error, kind, *self._gains(x, shape))


def _gain_at_infinity(shape) -> float:
    """The controller's gain at high frequency for ``K = 1``."""
    p, _, d, Tf = shape
    return p + (d / Tf if Tf else np.inf if d else 0.0)


def _shape(logs) -> tuple[float, float, float, float]:
    """The shape for the logarithms of Ti and, if there are more, Td and Tf."""
    Ti, Td, Tf = (*np.exp(logs), 0.0, 0.0)[:3]
    return 1.0, float(1 / Ti), float(Td), float(Tf)


def _near(center, width, n) -> np.ndarray:
    """Frequencies on both sides of a resonance, closer together near it."""
    offsets = np.geomspace(width / 4, 0.3 * center, n)
    return np.concatenate([center - offsets, [center], center + offsets])


def _spread(low, high, per_decade) -> np.ndarray:
    return np.geomspace(low, high, int(per_decade * np.log10(high / low)) + 1)
