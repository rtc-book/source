"""``pidtune``: choose a controller type, design it, and check the loop."""

from __future__ import annotations

import warnings
from collections.abc import Callable
from dataclasses import dataclass
from math import atan, degrees

import control as ct
import numpy as np

from .controllers import PID
from .designs import equal_zeros, fixed_ratios, integrator, phase_needed, pi
from .margins import LoopCheck, as_tf, cancelled_pole, check_loop, vanishes
from .references import REFERENCES
from .result import TunedPID, _a

__all__ = ["pidtune"]

_PLACEMENTS = ("equal-zeros", "fixed-ratios")
_MAX_PEAK = 2.0  # Garpinger (2015), pp. 33 and 64: reasonable values of Ms and Mt are 1.2 to 2.0
_MAX_LEAD = 50.0  # degrees; Åström (2002), chapter 6
_MARGIN_TOLERANCE = 1e-6  # degrees


@dataclass(frozen=True)
class _Method:
    """A design method with its options set. ``low`` and ``high`` are the
    ends of its range of controller phase, in degrees."""

    kind: str
    design: Callable[[complex, float, float], PID | None]
    low: float
    high: float
    text: str
    citation: str
    keys: tuple[str, ...]

    def out_of_range(self, theta: float) -> str:
        if theta > 0 or theta >= self.high > -90:
            return "can't add phase" if self.high <= 0 else f"can add {self.high:.1f}° at most"
        if self.kind == "i":
            return "lags by 90°"
        return f"can't lag by more than {-self.low:.1f}°"


def _methods(kind: str, placement: str, integral_ratio: float, filter_ratio: float) -> list[_Method]:
    """The methods to try for ``kind``, the requested type first."""
    methods = []
    if kind != "pi":
        N = filter_ratio if kind == "pidf" else None
        lag = degrees(atan(1 / N)) if N else 0.0
        pole = f"filter pole at {N:g} wc" if N else "no filter"
        if placement == "equal-zeros":
            methods.append(_Method(
                kind, lambda P, wc, theta: equal_zeros(P, wc, theta, N), lag - 90, 90 - lag,
                f"two equal zeros (Ti = 4 Td), {pole}",
                f"{REFERENCES['astrom1984'].short}, eqs. 9-12; {REFERENCES['ziegler1942'].short}",
                ("astrom1984", "ziegler1942")))
        else:
            zero = degrees(atan(integral_ratio))
            methods.append(_Method(
                kind, lambda P, wc, theta: fixed_ratios(P, wc, theta, N, integral_ratio), zero - 90, zero - lag,
                f"integral zero at wc/{integral_ratio:g}, {pole}",
                f"{REFERENCES['astrom1984'].short}, p. 649", ("astrom1984",)))
    methods.append(_Method(
        "pi", pi, -90, 0, "the one PI that meets the crossover and the margin",
        f"{REFERENCES['astrom2004'].short}, eq. 8.12", ("astrom2004",)))
    methods.append(_Method(
        "i", integrator, -180, -90, "an integrator, the limit of the PI design",
        f"{REFERENCES['astrom2004'].short}, eq. 8.13", ("astrom2004",)))
    return methods


def _problem(kind: str, check: LoopCheck, pm: float) -> str | None:
    """Why a design can't be used, or None if it can."""
    if check.high_frequency_gain >= 1:
        return ("has a loop gain of 1 or more at high frequency, so any extra delay makes it unstable"
                + (" (a PIDF's filter can prevent this)" if kind == "pid" else ""))
    if not check.stable:
        return "gives an unstable closed loop"
    if abs(check.phase_margin) < pm - _MARGIN_TOLERANCE:
        return (f"has only a {abs(check.phase_margin):.1f}° margin at its other crossover, "
                f"{check.phase_margin_frequency:.4g} rad/s")
    return None


def _search(plant, methods, wc, pm):
    """The first method whose design passes the checks, with its design and
    analysis, and what was wrong with the ones before it."""
    P = _value(plant, wc)
    theta = phase_needed(P, pm)
    problems = []
    for method in methods:
        C = method.design(P, wc, theta)
        if C is None:
            problems.append((method, method.out_of_range(theta)))
            continue
        check = check_loop(C, plant, wc)
        problem = _problem(method.kind, check, pm)
        if problem is None:
            return theta, problems, (method, C, check)
        problems.append((method, problem))
    return theta, problems, None


def _polynomials(plant: ct.TransferFunction) -> tuple[np.ndarray, np.ndarray]:
    return tuple(np.atleast_1d(c[0][0]) for c in ct.tfdata(plant))


def _value(plant: ct.TransferFunction, wc: float) -> complex:
    num, den = _polynomials(plant)
    return complex(np.polyval(num, 1j * wc) / np.polyval(den, 1j * wc))


def _integral_is_cancelled(plant: ct.TransferFunction, wc: float) -> bool:
    """Whether the numerator's constant term is zero, but for rounding. It is
    judged at the plant's slowest pole, or at ``wc`` if that is slower: far
    above the plant's zeros any constant term looks small."""
    num, den = _polynomials(plant)
    poles = np.abs(np.roots(den))
    w = min([wc, *poles[poles > 1e-6 * wc]])
    size = np.abs(num) * w ** np.arange(len(num) - 1.0, -1.0, -1.0)
    return bool(size[-1] <= 1e-12 * np.max(size))


def _root(p: complex) -> str:
    """A root as text: "3", "±2j" or "1 ± 2j"."""
    if abs(p.imag) <= 1e-6 * abs(p):
        return f"{p.real:.4g}"
    if abs(p.real) <= 1e-6 * abs(p):
        return f"±{abs(p.imag):.4g}j"
    return f"{p.real:.4g} ± {abs(p.imag):.4g}j"


def pidtune(L, kind, wc=None, pm=60.0, *, placement="equal-zeros", integral_ratio=None, filter_ratio=3.0):
    """Design a PI, PID or PIDF controller by published methods.

    The controller ``C`` makes the loop ``C L`` cross 0 dB at ``wc`` with the
    phase margin ``pm``. If the type asked for can't do that at ``wc``, but a
    simpler one can, the simpler one is returned, with a warning. If none can,
    the error says why. The call is like that of MATLAB's ``pidtune``; the
    method is not.

    Parameters
    ----------
    L : TransferFunction or StateSpace
        The plant times the sensor: continuous-time, with one input and one
        output. Use ``control.pade`` for a delay.
    kind : str
        ``"PI"``, ``"PID"`` or ``"PIDF"`` (a PID with a filtered derivative),
        in any case. This is the most complex type that may be returned.
    wc : float
        The gain crossover frequency, in rad/s.
    pm : float, optional
        The phase margin, in degrees.
    placement : {"equal-zeros", "fixed-ratios"}, optional
        How a PID or PIDF uses the one parameter that the crossover and the
        margin leave free. ``"equal-zeros"`` is Ti = 4 Td (Åström & Hägglund
        (1984); Ziegler & Nichols (1942)). ``"fixed-ratios"`` puts the
        integral zero at ``wc/integral_ratio``, the rule of rtcbook 0.2.0.
    integral_ratio : float, optional
        Only for ``"fixed-ratios"``, where the default is 10.
    filter_ratio : float, optional
        Puts the PIDF's filter pole at ``filter_ratio * wc``.

    Returns
    -------
    TunedPID
        The gains ``Kp``, ``Ki``, ``Kd`` and ``Tf``, the type returned
        (``kind``), the transfer function (``tf``), the margins and peaks
        achieved, and a ``report()`` that explains the design.

    Raises
    ------
    ValueError
        If no allowed type gives a stable loop with the margin ``pm`` at
        ``wc``, or if an argument is out of range.

    Warns
    -----
    UserWarning
        If a simpler type than ``kind`` is returned, or if Ms is above 2.

    Notes
    -----
    At ``wc`` the controller must add the phase
    ``theta = pm - 180° - angle(L(j wc))``. That number decides which types
    are possible: an integrator lags by 90°, a PI by 0 to 90°, and a lead
    needs derivative action. See :mod:`rtcbook.tuning.designs` for the
    equations.

    Every design is then checked over all frequencies. The closed loop must
    be stable, no crossover may have a smaller margin than ``pm``, and the
    loop gain must end below 1.

    References
    ----------
    .. [1] Åström, K. J. & Hägglund, T. (1984). Automatic tuning of simple
       regulators with specifications on phase and amplitude margins.
       Automatica 20(5), 645-651.
    .. [2] Ziegler, J. G. & Nichols, N. B. (1942). Optimum settings for
       automatic controllers. Transactions of the ASME 64(8), 759-765.
    .. [3] Åström, K. J. & Murray, R. M. (2004). PID control. Chapter 8 of a
       draft of Feedback Systems, Caltech CDS 101.
    .. [4] Garpinger, O. (2015). Analysis and Design of Software-Based Optimal
       PID Controllers. Doctoral thesis, Lund University.

    Examples
    --------
    >>> import control as ct
    >>> import rtcbook
    >>> L = ct.tf([1], [1, 4, 6, 4, 1])
    >>> C = rtcbook.pidtune(L, "PI", 0.3)
    >>> print(C)
    PI: Kp = 0.71165, Ki = 0.285416
    >>> print(f"{C.phase_margin:.1f} {C.Ms:.2f}")
    60.0 1.68
    """
    kind = str(kind).lower()
    if kind not in ("pi", "pid", "pidf"):
        raise ValueError(f"kind must be one of 'PI', 'PID', 'PIDF', not {kind!r}")
    if placement not in _PLACEMENTS:
        raise ValueError(f"placement must be one of {_PLACEMENTS}, not {placement!r}")
    if not isinstance(L, (ct.TransferFunction, ct.StateSpace)) or not L.issiso():
        raise ValueError("L must be a single-input, single-output transfer function or state-space model "
                         "(control.tf, control.ss)")
    if not ct.isctime(L, strict=False):
        raise ValueError("pidtune designs continuous-time controllers; L is discrete")
    if wc is None:
        raise ValueError("wc, the crossover frequency in rad/s, is required")
    if not (np.isfinite(wc) and wc > 0) or not 0 < pm < 90:
        raise ValueError("need a finite wc > 0 and 0 < pm < 90 degrees")
    if integral_ratio is not None and placement != "fixed-ratios":
        raise ValueError("integral_ratio applies only to placement='fixed-ratios'")
    integral_ratio = 10.0 if integral_ratio is None else integral_ratio
    for name, ratio in (("integral_ratio", integral_ratio), ("filter_ratio", filter_ratio)):
        if not (np.isfinite(ratio) and ratio > 0):
            raise ValueError(f"{name} must be a finite number > 0")

    wc, pm = float(wc), float(pm)
    plant = as_tf(L, wc)
    if _integral_is_cancelled(plant, wc):
        raise ValueError("L has a zero at s = 0, which cancels the controller's integral action")
    hidden = cancelled_pole(plant)
    if hidden is not None:
        raise ValueError(f"L has a zero that cancels its {'unstable' if hidden.real > 1e-6 * abs(hidden) else 'undamped'} "
                         f"pole at s = {_root(hidden)}, so no controller can make the closed loop stable")
    if any(vanishes(c, 1j * wc) for c in _polynomials(plant)):
        raise ValueError(f"L has a pole or a zero at j{wc:g}; choose another wc")

    methods = _methods(kind, placement, float(integral_ratio), float(filter_ratio))
    theta, problems, found = _search(plant, methods, wc, pm)
    if found is None:
        raise ValueError(_explain(plant, methods, problems, theta, kind, wc, pm))
    method, C, check = found

    notes, alerts = [], []
    if method.kind != kind:
        why = "; ".join(f"{_a(m.kind)} {problem}" for m, problem in problems)
        alerts.append(f"{why}, so this is {_a(method.kind)}")
    if method.kind == "i" and abs(check.phase_margin) > pm + 0.05:
        notes.append(f"the margin is above the {pm:g}° asked for, because an integrator lags by only 90°")
    reasonable = f"{REFERENCES['garpinger2015'].short} gives 1.2 to {_MAX_PEAK:g} as the reasonable range for Ms and Mt"
    if check.Ms > _MAX_PEAK:
        alerts.append(f"Ms is {check.Ms:.2f}, so the loop is sensitive to errors in the plant model; {reasonable}")
    elif check.Mt > _MAX_PEAK:
        notes.append(f"Mt is {check.Mt:.2f}; {reasonable}")
    if theta > _MAX_LEAD:
        notes.append(f"{REFERENCES['astrom2002'].short} gives about {_MAX_LEAD:g}° as the most lead to expect from "
                     f"derivative action, and this needs {theta:.1f}°; watch the measurement noise")
    if method.kind in ("pid", "pidf"):
        simpler = _search(plant, methods[1:], wc, pm)[2]
        if simpler is not None and simpler[0].kind == "pi":
            notes.append("a PI would also meet the margin, and would amplify measurement noise less")
    for alert in alerts:
        warnings.warn(f"pidtune: {alert}", UserWarning, stacklevel=2)

    return TunedPID(
        C.Kp, C.Ki, C.Kd, C.Tf, C.kind, requested=kind, wc=wc, target_margin=pm, placement=placement, phase_needed=theta,
        check=check, method=method.text, citation=method.citation,
        references=tuple(REFERENCES[key] for key in method.keys), notes=tuple(alerts + notes))


def _explain(plant, methods, problems, theta, kind, wc, pm) -> str:
    """The message for when nothing passes."""
    need = f"add {theta:.1f}°" if theta > 0 else f"lag by {-theta:.1f}°"
    reasons = "; ".join(f"{_a(m.kind)} {problem}" for m, problem in problems if theta <= 0 or m.kind == kind)
    message = (f"no {kind.upper()} controller gives a {pm:g}° margin at {wc:g} rad/s, "
               f"where the controller must {need}: {reasons}. ")
    if kind == "pi" and theta > 0:
        message += "Ask for a PIDF, or try a lower wc."
    else:
        message += "Try another wc or a smaller pm."
    if _search(-plant, methods, wc, pm)[2] is not None:
        message += " If L's gain is meant to be negative, tune -L and negate the gains."
    return message
