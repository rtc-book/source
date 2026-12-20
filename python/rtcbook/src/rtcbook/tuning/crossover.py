"""The least load error at a given crossover.

The designs in :mod:`rtcbook.tuning.designs` use up the one parameter that a
crossover and a phase margin leave free with a fixed rule. The search here
looks for the PI, PID or PIDF with the least load error that crosses over at
``wc``, with the peaks of S and T at most ``Ms`` and, if asked, with a phase
margin of at least ``pm``.

Karimi, Kunze & Longchamp (2007) bound the crossover from below, and maximize
the integral gain with a bounded robustness margin, or the margin itself. Here
the crossover is fixed, the limit is on the peaks, and what is minimized is the
load error of :mod:`rtcbook.tuning.optimal`. The search is like the one there,
that of Garpinger & Hägglund (2008), but it has one variable less:

- In units where ``wc`` is 1 and the plant's gain there is 1, the controller's
  gain at ``wc`` must be 1 too. With the integral gain ``i``, the derivative
  gain ``d`` and the filter's time constant ``n``, the controller there is::

      C(j) = p + d n/(1 + n^2) + j (d/(1 + n^2) - i)

  So ``|C(j)| = 1`` gives the proportional gain ``p``.
- For each ``d``, the search finds the ranges of ``i`` that meet the limits,
  and the least load error in them. With a crossover that is given, less ``i``
  means more ``p``, which damps the loop. So the best can be at either end of a
  range, or inside it.

``wc`` is the highest crossover of every design. Above it the loop gain stays
below 1, and from an octave above it, below 0.7 (3 dB down). Without that rule,
the best design for a low ``wc`` often keeps the loop gain just below 1 far above
``wc``. Then the crossover is one in name only: a little more gain moves it there.
The rule costs at most 4% of the load error in our comparisons.
"""

from __future__ import annotations

import control as ct
import numpy as np
from scipy.optimize import minimize_scalar

from .controllers import PID, polynomials
from .margins import _coefficients, _frequencies, _scale
from .noise import Program
from .optimal import _NO_BETTER, _PROGRAM_DIFFERS, _ROUNDS, _TOP_PEAK, _above, _Found, _scaled_limits, _Search, _spread

__all__ = ["least_error_at", "least_peak_at"]

_STARTS = 3  # how many of the scan's best derivative gains to search from
_CLOSE = 1e-5  # the relative accuracy of the derivative gain
_OCTAVE, _DOWN = 2.0, 0.7  # from this many times the crossover, the loop gain is at most this
_APART = 1e-3  # how far below 1 it must stay if it comes back up before that


def least_error_at(P: ct.TransferFunction, kind: str, wc: float, Ms: float, pm: float | None = None,
                   filter_ratio: float = 3.0, program: Program | None = None) -> PID | None:
    """The controller of this ``kind`` ("pi", "pid" or "pidf") with the least
    :func:`~rtcbook.tuning.optimal.load_error` for ``P`` among those that cross
    over at ``wc``, with the peaks of S and T at most ``Ms``. From ``2 wc`` up,
    the loop gain is at least 3 dB down.

    With ``pm``, the phase margin is at least that many degrees, at every
    crossover. A PIDF's filter pole is at ``filter_ratio`` times ``wc``. With a
    ``program``, its peaks are at most ``Ms`` as well, and it is stable.

    A simpler type is returned if the one asked for isn't better by more than
    0.1%. The result is ``None`` if no design meets the limits.
    """
    extra = np.empty(0)
    for _ in range(_ROUNDS):
        search, gain = _search(P, kind, wc, Ms, pm, filter_ratio, program, extra)
        found = search.simplest(kind)
        if found is None:
            return None
        # The search's frequencies can miss a narrow peak. Then repeat it with more of them there.
        missed = search.missed(found)
        if not len(missed):
            break
        extra = np.concatenate([extra, missed])
    Kp, Ki, Kd = (K / gain for K in found.gains)
    return PID(Kp, Ki * wc, Kd / wc, found.Tf / wc, found.kind)


def least_peak_at(P: ct.TransferFunction, kind: str, wc: float, filter_ratio: float = 3.0,
                  program: Program | None = None) -> float:
    """The lowest limit on the peaks of S and T that a controller of this
    ``kind`` with a crossover at ``wc`` was found to meet, or infinity if none
    was found that gives a stable loop."""
    search, _ = _search(P, kind, wc, _TOP_PEAK, None, filter_ratio, program)
    peak = search._least_peak(0.0)
    if kind != "pi":
        peak = min(peak, search.lowest(search._least_peak)[0])
    return peak * _TOP_PEAK


def _search(P, kind, wc, Ms, pm, filter_ratio, program, extra=()):
    """The search in its units, and its unit of gain. That of frequency is ``wc``."""
    num, den = (_scale(c, wc) for c in _coefficients(P))
    gain = float(abs(np.polyval(num, 1j) / np.polyval(den, 1j)))
    program = _scaled_limits(None, program, wc, gain)["program"]
    return _AtCrossover(num / den[0] / gain, den / den[0], Ms, pm, filter_ratio if kind == "pidf" else np.inf, extra, program), gain


class _AtCrossover(_Search):
    """The search with the crossover at 1, where the plant's gain is 1.

    Where :class:`_Search` has a shape, this has the derivative gain ``d``, and
    its ``x`` is the integral gain ``i``.
    """

    def __init__(self, num, den, Ms, pm, filter_ratio, extra, program):
        # Points just above the crossover, to see whether the loop gain falls there, and the octave
        extra = np.concatenate([extra, 1 + np.array([1e-5, 1e-4, 1e-3, 4e-3]), [_OCTAVE]])
        super().__init__(num, den, Ms, filter_ratio, extra, program=program, also=(1.0,))
        # The closest that the loop may come to -1 at a crossover. With the margin pm it is at this distance.
        self.closest = 2 * np.sin(np.radians(pm) / 2) if pm else 0.0

    # What the search for the best gain needs

    def _proportional(self, i, d):
        """The proportional gain for ``|C(j)| = 1``, or NaN if there is none above zero."""
        n = 1 / self.ratio
        rest, across = d * n / (1 + n * n), d / (1 + n * n) - i
        with np.errstate(invalid="ignore"):
            p = np.sqrt(1 - across * across) - rest
        return np.where(p >= 0, p, np.nan)

    def _gains(self, i, d) -> tuple[tuple[float, float, float], float]:
        return (float(self._proportional(i, d)), float(i), float(d)), 1 / self.ratio if d else 0.0

    def _integral(self, i, d):
        return i

    def _points(self, d) -> np.ndarray:
        """The integral gains to scan: those that leave a proportional gain
        above zero, from just below the lowest to just above the highest."""
        n = 1 / self.ratio
        center, rest = d / (1 + n * n), d * n / (1 + n * n)
        most = np.sqrt(max(0.0, 1 - rest * rest))
        low, high = max(center - most, 1e-5 * (center + most)), center + most
        # Even steps of the controller's phase, and even ratios for the low gains
        phase = np.linspace(-np.arcsin(min(most, center)), np.arcsin(most), 25)
        i = [center + np.sin(phase), _spread(low, high, 5)]
        # Controller zeros on a light resonance of the plant, and near it
        i += [d * resonance**2 * np.array([0.7, 0.85, 0.95, 1.0, 1.05, 1.15, 1.4]) for resonance, _ in self.light]
        i = np.unique(np.concatenate(i))
        i = i[(i > low * (1 + 1e-9)) & (i < high * (1 - 1e-9))]
        return np.concatenate([[low * (1 - 1e-9), low], i, [high, high * (1 + 1e-9)]])

    def _peak(self, i, d, coarse=False) -> np.ndarray:
        """How far each design with one of the gains ``i`` is over its limits:
        at most 1 if it meets them. It is the larger peak of S and T over ``Ms``,
        or, if it is higher, the most that a margin asks for over what there is.
        It is infinite where the crossover isn't the highest one, or the loop
        gain isn't down an octave above it."""
        over = np.full(len(i), np.inf)
        p = self._proportional(i, d)
        possible = np.flatnonzero(np.isfinite(p) & (i > 0))
        if not len(possible):
            return over
        i, p = i[possible], p[possible]
        n = 1 / self.ratio if d else 0.0
        keep = slice(None, None, 4) if coarse else slice(None)
        loop, size = self._loop(p, i, d, n, self.s[keep], self.P[keep])
        with np.errstate(divide="ignore"):
            peak = np.max(np.maximum(1.0, size) / np.abs(1 + loop), axis=1) / self.Ms
            if self.program:
                other, its_size = self._loop(p, i, d, n, self.wide_s[self.fast][keep], self.program_P[self.fast][keep])
                peak = np.maximum(peak, np.max(np.maximum(1.0, its_size) / np.abs(1 + other), axis=1) / self.Ms)
            if self.closest:
                peak = np.maximum(peak, self._short_of_margin(p, i, d, n, size, self.w[keep]))
        w = self.w[keep]
        higher = np.any((size >= 1) & (w > 1 + 1e-6), axis=1)
        # A loop gain that comes back up must stay away from 1, because its top can be between two frequencies.
        higher |= np.any((size[:, 1:] > 1 - _APART) & (size[:, 1:] > size[:, :-1]) & (w[:-1] > 1), axis=1)
        higher |= np.any((size > _DOWN) & (w >= _OCTAVE), axis=1)
        peak[higher | (self._gain_at_top((p, i, d, n), n) > 1 - 1 / self.Ms)] = np.inf
        over[possible] = peak
        return over

    def _loop(self, p, i, d, n, s, P):
        """The loops of several controllers, one in each row, and their sizes."""
        loop = P * (p[:, None] + i[:, None] / s + d * s / (1 + s * n))
        return loop, np.abs(loop)

    def _short_of_margin(self, p, i, d, n, size, w) -> np.ndarray:
        """The distance from -1 that the margin asks for at a crossover, over
        the distance there is, for the crossover where that is worst."""
        def distance(x, rows):
            s = 1j * x
            loop = np.polyval(self.num, s) / np.polyval(self.den, s) * (p[rows] + i[rows] / s + d * s / (1 + s * n))
            return np.abs(1 + loop), np.log(np.abs(loop))

        short = self.closest / distance(np.ones(len(p)), np.arange(len(p)))[0]
        # The crossovers below this one, first between two frequencies and then by the secant method
        above = size >= 1
        rows, k = np.nonzero((above[:, 1:] != above[:, :-1]) & (w[1:] < 1))
        if len(rows):
            a, b = np.log(w[k]), np.log(w[k + 1])
            at_a, at_b = np.log(size[rows, k]), np.log(size[rows, k + 1])
            for _ in range(3):
                x = a - at_a * (b - a) / (at_b - at_a)
                away, at_x = distance(np.exp(x), rows)
                same = (at_x >= 0) == (at_a >= 0)
                a, at_a = np.where(same, x, a), np.where(same, at_x, at_a)
                b, at_b = np.where(same, b, x), np.where(same, at_b, at_x)
            np.maximum.at(short, rows, self.closest / away)
        return short

    def ranges(self, d, bound) -> list[tuple[float, float]]:
        """The ranges of ``i`` that meet the limits, some of whose designs may
        have a load error below ``bound``."""
        i = self._points(d)
        i = i[max(0, np.searchsorted(i, 1 / bound) - 1):]
        if len(i) < 3:
            return []
        peak = self._peak(i, d, coarse=True)
        close = peak <= 1
        peak[close] = self._peak(i[close], d)
        fits, found, last = peak <= 1, [], len(i) - 1
        starts = np.flatnonzero(fits & ~np.concatenate([[False], fits[:-1]]))
        ends = np.flatnonzero(fits & ~np.concatenate([fits[1:], [False]]))
        for a, b in zip(starts, ends):
            found.append((self._top(i[a], i[max(a - 1, 0)], d), self._top(i[b], i[min(b + 1, last)], d)))
        # A range can be too narrow for the scan. It shows as a dip in the peak.
        for k in range(1, last):
            if 1 < peak[k] < 2 and peak[k] <= peak[k - 1] and peak[k] <= peak[k + 1]:
                inside = self._inside(i[k - 1], i[k + 1], d)
                if inside:
                    below, allowed, above = inside
                    found.append((self._top(allowed, below, d), self._top(allowed, above, d)))
        return [(low, high) for low, high in found if self._runs(high, d)]

    def best(self, d, bound=np.inf) -> tuple[float, float]:
        """The least load error for a derivative gain, and its integral gain.
        Designs that can't be better than ``bound`` are skipped: no load error
        is below ``1/i``."""
        least, at = np.inf, np.nan
        for low, high in self.ranges(d, bound):
            if 1 / high >= min(bound, least):
                continue
            i = np.geomspace(low, high, 6)
            i[0], i[-1] = low, high  # without rounding
            errors = [self.error(x, d) for x in i]
            k = int(np.argmin(errors))
            if errors[k] < least:
                least, at = errors[k], float(i[k])
            if errors[k] < np.inf and high > low * (1 + 1e-6):
                inside = minimize_scalar(lambda x: min(self.error(x, d), 1e300), method="bounded", options={"xatol": 1e-5 * high},
                                         bounds=(i[max(k - 1, 0)], i[min(k + 1, 5)]))
                if inside.fun < least:
                    least, at = float(inside.fun), float(inside.x)
        return least, at

    # The search over the derivative gain

    def simplest(self, kind) -> _Found | None:
        """The best design of this kind, or a simpler one that is as good."""
        best = None
        if self._peak(np.ones(1), 0.0)[0] <= 1 and self._runs(1.0, 0.0):  # the integrator
            error = self.error(1.0, 0.0)
            best = _Found(error, "i", *self._gains(1.0, 0.0)) if np.isfinite(error) else None
        for simpler in ("pi", "pid", "pidf"):
            if simpler == "pi" or simpler == kind:
                d = 0.0 if simpler == "pi" else self._best_derivative()
                found = None if d is None else self._found(simpler, d)
                if found and not (best and best.error <= (1 + _NO_BETTER) * found.error):
                    best = found
        return best

    def _best_derivative(self) -> float | None:
        """The derivative gain with the least load error."""
        error, d = self.lowest(lambda d, bound: self.best(d, bound)[0])
        if error == np.inf:
            # The scan can miss a small region of allowed designs. The least excess over the limits leads into it.
            over, d = self.lowest(self._least_peak)
            if over > 1:
                return None
            error, d = self._closer(lambda d, bound: self.best(d, bound)[0], 0.8 * d, d, 1.25 * d, np.inf)
        return d if error < np.inf else None

    def lowest(self, function) -> tuple[float, float]:
        """The lowest value that was found of a function of the derivative gain
        and a bound above which its value doesn't matter, and where it is."""
        d, best, values = self._derivatives(), np.inf, []
        for x in d:
            values.append(function(x, 4 * best))
            best = min(best, values[-1])
        padded = np.array([np.inf, *values, np.inf])
        lows = np.flatnonzero((padded[1:-1] < np.inf) & (padded[1:-1] <= padded[:-2]) & (padded[1:-1] <= padded[2:]))
        best = (np.inf, np.nan)
        for k in sorted(lows, key=lambda k: values[k])[:_STARTS]:
            low, high = d[max(k - 1, 0)], d[min(k + 1, len(d) - 1)]
            best = min(best, self._closer(function, low, d[k], high, best[0]))
        return best

    def _closer(self, function, low, d, high, rival) -> tuple[float, float]:
        """The lowest value of ``function`` between ``low`` and ``high``, from
        ``d`` in between, and where it is. It stops early if it isn't going to
        be below ``rival``."""
        least = function(d, np.inf)
        for step in range(30):
            x = np.concatenate([np.geomspace(low, d, 5), np.geomspace(d, high, 5)[1:]])
            y = np.array([least if k == 4 else function(x[k], 2 * least) for k in range(9)])
            k = int(np.argmin(y))
            low, d, high, least = x[max(k - 1, 0)], x[k], x[min(k + 1, 8)], y[k]
            if k == 0:  # the lowest can be outside, if few of the designs in between are allowed
                low = d * d / high
            elif k == 8:
                high = d * d / low
            if high / low < 1 + _CLOSE or (step >= 2 and least > 1.02 * rival):
                break
        return float(least), float(d)

    def _derivatives(self) -> np.ndarray:
        """The derivative gains to scan. A filter leaves a proportional gain
        above zero only up to some of them."""
        n = 1 / self.ratio
        light = [(center, width) for center, width in self.light]
        # Zeros on a resonance need a small d if it is above the crossover, and a large one if it is close to it.
        low = min([1e-3, *(0.1 / center**2 for center, _ in light if center > 1)])
        high = max([30.0, *(2 * center / width for center, width in light)])
        return _spread(low, min(high, (1 + n * n) / n * (1 - 1e-6)) if n else high, 10)

    def missed(self, found: _Found) -> np.ndarray:
        """Frequencies where a design breaks a limit that it seemed to meet."""
        limit = 1.002 * self.Ms
        w = [_above(self.num, self.den, found, self.filter, limit)]
        if self.program:
            more = _above(*self.program.plant, found, self.filter, limit)
            w.append(more[more > _PROGRAM_DIFFERS / self.program.T])
        top, bottom = (np.polymul(a, np.trim_zeros(b, "f"))
                       for a, b in zip((self.num, self.den), polynomials(*found.gains, found.Tf, self.filter)))
        x = np.union1d(self.w, _frequencies(top, bottom, np.roots(np.polyadd(top, bottom))))

        def size_at(x):
            return np.abs(np.polyval(top, 1j * x) / np.polyval(bottom, 1j * x))

        # Where the loop gain comes back up above the crossover, find its top.
        loop = np.polyval(top, 1j * x) / np.polyval(bottom, 1j * x)
        size = np.abs(loop)
        tops = np.flatnonzero((size[1:-1] >= size[:-2]) & (size[1:-1] >= size[2:]) & (size[1:-1] > 0.95 * _DOWN) & (x[:-2] > 1)) + 1
        for k in tops:
            at = minimize_scalar(lambda y: -size_at(y), bounds=(x[k - 1], x[k + 1]), method="bounded", options={"xatol": 1e-9 * x[k]}).x
            if size_at(at) > (1 - 1e-6 if at < _OCTAVE else 1.001 * _DOWN):
                w.append([at])
        if self.closest:
            crosses = np.flatnonzero((size[1:] >= 1) != (size[:-1] >= 1))
            crosses = crosses[(x[crosses + 1] < 1) & (np.abs(1 + loop[crosses]) < 0.99 * self.closest)]
            w += [x[crosses], x[crosses + 1]]
        return np.setdiff1d(np.concatenate(w), self.w)
