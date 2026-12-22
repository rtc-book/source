"""The simple models that tuning rules assume, and how a plant is reduced to
them.

A tuning rule such as SIMC or AMIGO is a few formulas on a model with a gain,
a delay and one or two lags. Each method also says how to get that model from
a plant, and the rule is only as good as that step:

- :func:`half_rule`: Skogestad's half rule, for SIMC;
- :func:`step_model`: the 63% rule on the step response, for AMIGO.

Both return a :class:`Model`.
"""

from __future__ import annotations

from dataclasses import dataclass

import control as ct
import numpy as np
from scipy.integrate import trapezoid
from scipy.linalg import expm
from scipy.optimize import brentq, minimize_scalar

from .margins import as_tf

__all__ = ["Model", "half_rule", "step_model"]

FORMS = ("delay", "first order", "second order", "integrating", "integrating with a lag", "double integrating")
HALF_RULE = "Skogestad's half rule"
STEP_RULE = "Åström and Hägglund's 63% rule"
_INTEGRATORS = {"integrating": 1, "integrating with a lag": 1, "double integrating": 2}
_LINK = 0.25  # roots closer than this, relative to their size, may be copies of one repeated root
_SCATTER = 20.0  # m copies of a root scattered by less than this times eps^(1/m) are one root
_SPREAD = 0.5  # copies of one root lie around their mean as a nearly regular polygon, with |sum d^2| / sum |d|^2 below this
_REAL = 0.999  # a complex pair damped at least this much counts as two real roots
_ITERATIONS = 50
_NO_PID = ("Without zeros in P, no PID can stabilize it: the closed loop's characteristic polynomial lacks "
           "the term in s^3. With zeros, try pidtune")


@dataclass(frozen=True)
class Model:
    """A simple model of a plant: a gain, a delay, and lags or integrators.

    ``form`` is one of ``"delay"`` (``k e^(-theta s)``), ``"first order"``,
    ``"second order"``, ``"integrating"`` (``k' e^(-theta s)/s``),
    ``"integrating with a lag"`` and ``"double integrating"``
    (``k'' e^(-theta s)/s^2``).

    Attributes
    ----------
    form : str
        The model's form.
    gain : float
        k, or k' for one integrator and k'' for two.
    delay : float
        The delay in seconds: theta for the half rule, L for the 63% rule.
    lags : tuple of float
        The time constants in seconds, largest first.
    method : str
        How the model was found.
    citation : str
        Where that method is published.
    alpha : float or None
        The monotonicity index of the step response, for the 63% rule.
    """

    form: str
    gain: float
    delay: float
    lags: tuple[float, ...] = ()
    method: str = HALF_RULE
    citation: str = ""
    alpha: float | None = None

    def __post_init__(self):
        if self.form not in FORMS:
            raise ValueError(f"form must be one of {FORMS}, not {self.form!r}")
        object.__setattr__(self, "lags", tuple(float(t) for t in self.lags))

    @property
    def integrators(self) -> int:
        """How many poles the model has at s = 0."""
        return _INTEGRATORS.get(self.form, 0)

    @property
    def theta(self) -> float:
        """The delay, in SIMC's name for it."""
        return self.delay

    @property
    def L(self) -> float:
        """The delay, in AMIGO's name for it."""
        return self.delay

    @property
    def k(self) -> float:
        """The gain, in SIMC's name for it (k' or k'' with integrators)."""
        return self.gain

    @property
    def K(self) -> float:
        """The gain, in AMIGO's name for it."""
        return self.gain

    @property
    def Kv(self) -> float:
        """The gain of an integrating model, in AMIGO's name for it."""
        return self.gain

    @property
    def tau1(self) -> float | None:
        """The larger lag of a model without integrators."""
        return self.lags[0] if self.lags and not self.integrators else None

    @property
    def tau2(self) -> float | None:
        """The second lag; for an integrating model with a lag, its lag."""
        if self.form == "integrating with a lag":
            return self.lags[0]
        return self.lags[1] if len(self.lags) > 1 else None

    @property
    def T(self) -> float | None:
        """The lag of a first-order model, in AMIGO's name for it."""
        return self.lags[0] if self.lags else None

    @property
    def tau(self) -> float:
        """The normalized delay ``L/(L + T)``: 0 for an integrating model, 1
        for a pure delay."""
        if self.integrators:
            return 0.0
        total = self.delay + (self.lags[0] if self.lags else 0.0)
        return self.delay / total if total else float("nan")

    def __str__(self) -> str:
        if self.method == STEP_RULE:
            if self.integrators:
                return f"Kv {self.gain:.3g}, L {self.delay:.3g}"
            return f"K {self.gain:.3g}, L {self.delay:.3g}, T {self.T:.3g}, tau {self.tau:.2g}"
        parts = [f"k{chr(39) * self.integrators} {self.gain:.4g}", f"theta {self.delay:.4g}"]
        names = ("tau2",) if self.form == "integrating with a lag" else ("tau1", "tau2")
        parts += [f"{name} {lag:.4g}" for name, lag in zip(names, self.lags)]
        return ", ".join(parts)


def half_rule(P, order: int, tau_c: float | None = None, delay: float = 0.0, T: float | None = None) -> Model:
    """Reduce ``P`` to a model of first or second order by Skogestad's half
    rule.

    The largest lag that is left out is split evenly between the delay and the
    smallest lag kept. The smaller lags, the delay, half a sample period, and
    the zeros in the right half plane all add to the delay. Zeros in the left
    half plane are first approximated with a nearby lag by rules T1 to T3.
    Skogestad (2003), eqs. 10-12, with the correction of Skogestad & Grimholt
    (2012), eq. 5.15, that puts ``tau_c`` in place of theta in rules T1 to T3.

    Parameters
    ----------
    P : TransferFunction or StateSpace
        The plant, continuous-time, with one input and one output. Its poles
        must be stable or at s = 0, and its poles and zeros real.
    order : int
        1 for SIMC's PI and 2 for its PID. An integrator counts as a lag that
        is always kept.
    tau_c : float, optional
        SIMC's closed-loop time constant, in seconds, which rules T1 to T3
        use. By default it is the model's own theta.
    delay : float, optional
        A delay of ``P``, in seconds.
    T : float, optional
        The sample period of a program, in seconds. Half of it adds to the
        delay.

    Returns
    -------
    Model
    """
    if order not in (1, 2):
        raise ValueError(f"order must be 1 or 2, not {order!r}")
    tau_c, delay, T = _check(tau_c=tau_c, delay=delay, T=T)
    gain, integrators, lags, left, right = _factors(P)
    if integrators > 2:
        raise ValueError(f"P has three or more integrators, and SIMC has no rule for that. {_NO_PID}")
    if integrators == 2 and order == 1:
        raise ValueError("P has two integrators; SIMC's rule for them is a PID, from a model of order two")
    base = delay + (T / 2 if T else 0.0) + float(sum(right))
    lags = sorted(lags, reverse=True)

    def reduced(c):
        k, kept = gain, lags
        for T0 in sorted(left, reverse=True):
            k, kept = _approximate(T0, k, kept, c)
        return (k, *_split(integrators, kept, base, order))

    # Rules T1 to T3 depend on theta, so theta is iterated. Where two values are both consistent, the start from
    # the model without the zeros' approximations finds the larger. Where none is, the iteration can cycle, and
    # the model with the largest theta in the cycle is taken. Given tau_c, or without zeros in the left half
    # plane, one pass is enough.
    if tau_c is not None or not left:
        k, form, theta, model_lags = reduced(tau_c)
    else:
        seen = [_split(integrators, lags, base, order)[1]]
        for _ in range(_ITERATIONS):
            k, form, theta, model_lags = reduced(seen[-1])
            match = [i for i, old in enumerate(seen) if abs(theta - old) <= 1e-12 * max(abs(theta), 1e-300)]
            if match:
                if match[0] < len(seen) - 1:  # each theta of the cycle comes from the one before it
                    k, form, theta, model_lags = max((reduced(c) for c in seen[match[0]:]), key=lambda m: m[2])
                break
            seen.append(theta)
    citation = "Skogestad (2003), eqs. 10-12"
    if left:
        citation += "; Skogestad & Grimholt (2012), eq. 5.15"
    return Model(form, float(k), float(theta), tuple(model_lags), HALF_RULE, citation)


def step_model(P, delay: float = 0.0, T: float | None = None) -> Model:
    """Fit AMIGO's model to the step response of ``P`` by the 63% rule.

    For a plant that settles, the model is ``K e^(-L s)/(T s + 1)``: K is the
    final value, L is where the steepest tangent of the step response crosses
    its starting level, and L + T is when the response reaches 63% (1 - 1/e)
    of its final value. For a plant with one integrator, the model is
    ``Kv e^(-L s)/s``: Kv is the steepest slope, and L is where that tangent
    crosses zero. Åström & Hägglund (2006), section 2.7. The response is
    computed exactly, so a delay only shifts it.

    The model's ``alpha`` is the monotonicity index of eq. 7.1: the integral
    of the impulse response over the integral of its absolute value. AMIGO's
    rules hold for ``alpha`` of 0.8 or more.

    Parameters
    ----------
    P : TransferFunction or StateSpace
        The plant, continuous-time, with one input and one output. It must be
        stable, or have one integrator and be stable otherwise.
    delay : float, optional
        A delay of ``P``, in seconds.
    T : float, optional
        The sample period of a program, in seconds. Half of it adds to L.

    Returns
    -------
    Model
    """
    _, delay, T = _check(tau_c=None, delay=delay, T=T)
    _, integrators, _, _, _ = _factors(P, complex_ok=True)
    if integrators > 2:
        raise ValueError(f"P has three or more integrators, and AMIGO has no rule for that. {_NO_PID}")
    if integrators == 2:
        raise ValueError("P has two integrators, and AMIGO has no rule for that. pidtune can design for such plants")
    G = _plant(P)
    num = np.trim_zeros(np.atleast_1d(np.squeeze(G.num[0][0])).astype(float), "f")
    den = np.trim_zeros(np.atleast_1d(np.squeeze(G.den[0][0])).astype(float), "f")
    shift = delay + (T / 2 if T else 0.0)
    citation = "Åström & Hägglund (2006), section 2.7, and eq. 7.1 for alpha"
    if integrators:
        H = (num, np.polydiv(den, [1.0, 0.0])[0])  # s P, which settles
        if len(H[0]) > len(H[1]):
            raise ValueError("P has an integrator and as many zeros as poles, so its step response jumps at once and "
                             "then ramps; the 63% rule has no model for that. pidtune can design for such plants")
    sign = float(np.sign(num[-1] / (H[1] if integrators else den)[-1]))
    if sign < 0:  # fit -P, whose response rises, and give the model P's sign
        model = step_model(-P, delay, T)
        return Model(model.form, -model.gain, model.delay, model.lags, model.method, model.citation, model.alpha)
    if integrators:
        response = _Response(*H)
        Kv = response.final
        steepest = response.peak_step()  # the steepest slope of P's response is the peak of s P's
        if steepest[1] <= Kv * (1 + 1e-6):  # the tangent at infinity
            n, d = H
            L = (d[-2] / d[-1] if len(d) > 1 else 0.0) - (n[-2] / n[-1] if len(n) > 1 else 0.0)  # residence time of s P
        else:
            t, slope = steepest
            L = t - _Response(num, den, integrating=True).step(t) / slope
        return Model("integrating", float(Kv), float(max(L, 0.0) + shift), (), STEP_RULE, citation, response.alpha())
    response = _Response(num, den)
    K = response.final
    t, slope = response.steepest()
    L = max(t - response.step(t) / slope, 0.0)
    T63 = response.reach((1 - np.exp(-1)) * K)
    return Model("first order", float(K), float(L + shift), (float(max(T63 - L, 0.0)),), STEP_RULE, citation,
                 response.alpha())


class _Response:
    """The exact step and impulse responses of ``num/den``, from the matrix
    exponential, which needs no inverse of A, so an integrator is fine."""

    def __init__(self, num, den, integrating: bool = False):
        A, B, C, D = (np.atleast_2d(np.asarray(x, dtype=float)) for x in ct.ssdata(ct.tf2ss(num, den)))
        self.A, self.B, self.C, self.D = A, B, C, float(D[0, 0]) if D.size else 0.0
        n = len(A)
        self.n = n
        self.final = float(np.polyval(num, 0) / np.polyval(den, 0)) if not integrating else np.nan
        poles = np.linalg.eigvals(A) if n else np.array([])
        moving = poles[np.abs(poles) > 1e-12 * np.max(np.abs(poles), initial=1.0)]
        slowest = 1 / np.min(-moving.real) if len(moving) else 1.0
        fastest = 1 / np.max(np.abs(moving)) if len(moving) else 1.0
        self.end = slowest * (40 + 2 * n)
        self.t = np.unique(np.concatenate([[0.0], np.geomspace(1e-3 * fastest, self.end, 4000),
                                           np.linspace(0, self.end, 4000)]))

    def _at(self, t: float) -> tuple[float, float]:
        """The step and impulse responses at ``t``."""
        n = self.n
        if not n:
            return self.D, 0.0
        M = np.zeros((n + 1, n + 1))
        M[:n, :n], M[:n, n:] = self.A, self.B
        E = expm(M * t)
        return float((self.C @ E[:n, n])[0] + self.D), float((self.C @ E[:n, :n] @ self.B[:, 0])[0])

    def step(self, t: float) -> float:
        return self._at(t)[0]

    def _grid(self) -> tuple[np.ndarray, np.ndarray]:
        if not hasattr(self, "_values"):
            values = np.array([self._at(t) for t in self.t])
            self._values = values[:, 0], values[:, 1]
        return self._values

    def _refine(self, f, i: int) -> tuple[float, float]:
        """The maximum of ``f`` near the grid point ``i``."""
        lo, hi = self.t[max(i - 1, 0)], self.t[min(i + 1, len(self.t) - 1)]
        if hi <= lo:
            return float(self.t[i]), f(self.t[i])
        best = minimize_scalar(lambda t: -f(t), bounds=(lo, hi), method="bounded", options={"xatol": 1e-12 * self.end})
        t = float(best.x) if -best.fun >= f(self.t[i]) else float(self.t[i])
        return t, f(t)

    def steepest(self) -> tuple[float, float]:
        """When the step response rises fastest, and its slope then."""
        if not self.n:
            return 0.0, np.inf
        return self._refine(lambda t: self._at(t)[1], int(np.argmax(self._grid()[1])))

    def peak_step(self) -> tuple[float, float]:
        """When the step response is highest, and its value then."""
        if not self.n:
            return 0.0, self.D
        return self._refine(self.step, int(np.argmax(self._grid()[0])))

    def reach(self, level: float) -> float:
        """When the step response first reaches ``level``."""
        y = self._grid()[0]
        if y[0] >= level:
            return 0.0
        i = int(np.argmax(y >= level))
        return float(brentq(lambda t: self.step(t) - level, self.t[i - 1], self.t[i], xtol=1e-14 * self.end))

    def alpha(self) -> float:
        """The monotonicity index of Åström & Hägglund (2006), eq. 7.1."""
        h = self._grid()[1]
        total = abs(self.D) + trapezoid(np.abs(h), self.t)
        return float(abs(self.D + trapezoid(h, self.t)) / total) if total else 1.0


def _check(**values) -> list:
    """The arguments as floats: ``delay`` at least 0, the others above 0 or
    ``None``."""
    out = []
    for name, value in values.items():
        if value is None and name != "delay":
            out.append(None)
            continue
        value = float(value)
        if not np.isfinite(value) or value < 0 or (value == 0 and name != "delay"):
            raise ValueError(f"{name} must be a finite number {'>= 0' if name == 'delay' else '> 0'}")
        out.append(value)
    return out


def _approximate(T0: float, k: float, lags: list[float], c: float) -> tuple[float, list[float]]:
    """Rules T1 to T3 for the zero ``(T0 s + 1)``, with ``c`` in place of
    theta: the new gain and lags."""
    larger = [t for t in lags if t >= T0]
    smaller = [t for t in lags if t < T0]
    a = min(larger) if larger else None
    b = max(smaller) if smaller else None
    if a is None and b is None:
        raise ValueError(f"P has a zero at s = {-1 / T0:.4g} and no lag for the half rule to pair it with. "
                         "pidtune can design for such plants")
    lags = list(lags)
    if b is not None and (a is None or (T0 / b < a / T0 and T0 / b < 1.6)):
        lags.remove(b)
        if b >= c:  # T1
            k *= T0 / b
        elif T0 >= c:  # T1a
            k *= T0 / c
        # T1b: the pair counts as 1
    else:
        lags.remove(a)
        if T0 >= 5 * c:  # T2
            k *= T0 / a
        else:  # T3
            shorter = min(a, 5 * c)
            k *= shorter / a
            if shorter > T0:
                lags.append(shorter - T0)
    return k, sorted(lags, reverse=True)


def _split(integrators: int, lags: list[float], base: float, order: int) -> tuple[str, float, list[float]]:
    """The half rule on lags that are largest first: the form, theta and the
    lags kept, largest first."""
    keep = order - integrators
    kept, rest = list(lags[:keep]), list(lags[keep:])
    theta = base
    if rest:
        half = rest[0] / 2
        theta += half + float(sum(rest[1:]))
        if kept:
            kept[-1] += half
    kept.sort(reverse=True)
    if integrators == 2:
        form = "double integrating"
    elif integrators == 1:
        form = "integrating with a lag" if kept else "integrating"
    else:
        form = ("delay", "first order", "second order")[len(kept)]
    return form, theta, kept


def _plant(P) -> ct.TransferFunction:
    """``P`` as a transfer function, after checking it is one we can use."""
    if not isinstance(P, (ct.TransferFunction, ct.StateSpace)) or not P.issiso():
        raise ValueError("P must be a single-input, single-output transfer function or state-space model "
                         "(control.tf, control.ss)")
    if not ct.isctime(P, strict=False):
        raise ValueError("P must be continuous-time")
    if isinstance(P, ct.StateSpace):
        sizes = np.abs(np.linalg.eigvals(P.A)) if P.nstates else np.array([])
        sizes = sizes[sizes > 0]
        return as_tf(P, float(np.exp(np.mean(np.log(sizes)))) if len(sizes) else 1.0)
    return P


def _clustered(roots: np.ndarray) -> np.ndarray:
    """The roots of a polynomial, with each repeated root at the mean of its
    computed copies, which is far more accurate than any one copy.

    A root of multiplicity m comes back as m copies scattered by about
    eps^(1/m) of its size: 1e-8 for a double root, 10% for m = 10. Roots
    linked by gaps of less than ``_LINK`` are candidates. A group of m that
    scatters by less than ``_SCATTER`` eps^(1/m) is one root if it also lies
    around its mean as copies of one root do: to first order they are the
    corners of a regular m-gon, so the sum of the squares of their offsets d
    from the mean nearly cancels, |sum d^2| < ``_SPREAD`` sum |d|^2, for m
    of 3 or more; for distinct real roots the two are equal. Otherwise the
    group's widest gap is cut, and each part is tried again. So distinct
    roots stay distinct unless they are as close as the copies of one."""
    roots = np.asarray(roots, dtype=complex)
    out = roots.copy()
    for group in _groups(roots):
        out[group] = np.mean(roots[group])
    return out


def _groups(roots: np.ndarray) -> list[list[int]]:
    """The indices of ``roots`` in groups that are each one root."""
    n = len(roots)

    def gap(i, j):
        return abs(roots[i] - roots[j]) / max(abs(roots[i]), abs(roots[j]), np.finfo(float).tiny)

    edges, nearest = [], {j: (gap(0, j), 0) for j in range(1, n)}  # Prim's minimum spanning tree
    while nearest:
        j = min(nearest, key=lambda k: nearest[k][0])
        w, i = nearest.pop(j)
        edges.append((w, i, j))
        for k in nearest:
            nearest[k] = min(nearest[k], (gap(j, k), j))
    return _cut(list(range(n)), [e for e in edges if e[0] < _LINK], roots)


def _cut(nodes: list[int], edges: list[tuple[float, int, int]], roots: np.ndarray) -> list[list[int]]:
    """The parts of a forest of ``nodes`` that are each one root."""
    part = {i: i for i in nodes}

    def find(i):
        while part[i] != i:
            i = part[i]
        return i

    for _, i, j in edges:
        part[find(i)] = find(j)
    groups: dict[int, list[int]] = {}
    for i in nodes:
        groups.setdefault(find(i), []).append(i)
    out = []
    for group in groups.values():
        z = roots[group]
        centre = np.mean(z)
        scatter = np.max(np.abs(z - centre)) / max(abs(centre), np.finfo(float).tiny)
        d = z - centre
        polygon = len(group) < 3 or abs(np.sum(d**2)) < _SPREAD * np.sum(np.abs(d)**2)
        if len(group) == 1 or (polygon and scatter < _SCATTER * np.finfo(float).eps ** (1 / len(group))):
            out.append(group)
            continue
        inside = [e for e in edges if e[1] in group]
        widest = max(inside)
        out += _cut(group, [e for e in inside if e is not widest], roots)
    return out


def _real(roots: np.ndarray, what: str, complex_ok: bool) -> tuple[list[float], list[complex]]:
    """The real roots, and the complex ones if ``complex_ok``. A pair damped
    at least as much as ``_REAL`` counts as two real roots."""
    real, other = [], []
    for r in roots:
        if abs(r.imag) <= 1e-9 * abs(r) or -r.real >= _REAL * abs(r):
            real.append(-abs(r) if r.real < 0 else abs(r))
        elif complex_ok:
            other.append(complex(r))
        else:
            raise ValueError(f"P has complex {what} at s = {r.real:.4g} ± {abs(r.imag):.4g}j, and the half rule has no "
                             f"rule for complex {what}. pidtune can design for such plants")
    return real, other


def _factors(P, complex_ok: bool = False) -> tuple[float, int, list[float], list[float], list[float]]:
    """``P`` in the half rule's terms: its gain without the integrators, the
    number of integrators, its lags, the time constants of its zeros in the
    left half plane, and the inverse time constants of those in the right
    half plane. With ``complex_ok``, complex poles and zeros are allowed and
    left out of the lags and zeros."""
    G = _plant(P)
    num = np.trim_zeros(np.atleast_1d(np.squeeze(G.num[0][0])).astype(float), "f")
    den = np.trim_zeros(np.atleast_1d(np.squeeze(G.den[0][0])).astype(float), "f")
    if not len(num):
        raise ValueError("P is zero")
    if len(num) > len(den):
        raise ValueError("P has more zeros than poles")
    poles, zeros = np.roots(den), np.roots(num)
    scale = float(np.max(np.abs(np.concatenate([poles, zeros])), initial=0.0)) or 1.0
    at_zero = np.abs(poles) <= 1e-9 * scale
    integrators = int(np.sum(at_zero))
    moving = poles[~at_zero]
    if np.any(np.abs(zeros) <= 1e-9 * scale):
        raise ValueError("P has a zero at s = 0, which cancels a controller's integral action")
    for p in moving:
        if p.real >= -1e-9 * abs(p):
            raise ValueError(f"P has an unstable or undamped pole at s = {complex(p):.4g}; SIMC and AMIGO have no rule "
                             "for such plants. pidtune can design for them")
    gain = float(num[-1] / den[-1 - integrators])
    real_poles, _ = _real(_clustered(moving), "poles", complex_ok)
    real_zeros, _ = _real(_clustered(zeros), "zeros", complex_ok)
    lags = [-1 / p for p in real_poles]
    left = [-1 / z for z in real_zeros if z < 0]
    right = [1 / z for z in real_zeros if z > 0]
    return gain, integrators, lags, left, right
