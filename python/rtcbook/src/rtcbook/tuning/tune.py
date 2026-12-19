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
from .optimal import _sizes, least_error, least_noise, least_peak, limits_gain, load_error
from .references import REFERENCES
from .result import TunedPID, _a

__all__ = ["pidtune"]

_PLACEMENTS = ("equal-zeros", "fixed-ratios")
_MAX_PEAK = 2.0  # Garpinger (2015), pp. 33 and 64: reasonable values of Ms and Mt are 1.2 to 2.0
_DEFAULT_PEAK = 1.4  # Garpinger (2015) uses it as the standard limit
_MAX_LEAD = 50.0  # degrees; Åström (2002), chapter 6
_MARGIN_TOLERANCE = 1e-6  # degrees
_PEAK_TOLERANCE = 1.005
_FILTER_RATIO = 3.0  # the filter pole over the crossover
_DELAY = ("such as the delay of its sampling. Include that in L, for example "
          "L * control.tf(*control.pade(T / 2, 3)) for a sample period T")
_NEGATE = "If L's gain is meant to be negative, tune -L and negate the gains."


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


def pidtune(L, kind, wc=None, pm=None, *, Ms=None, Mn=None, placement=None, integral_ratio=None, filter_ratio=None):
    """Design a PI, PID or PIDF controller by published methods.

    There are two ways to say what you want:

    - **With a crossover ``wc``**, the loop ``C L`` crosses 0 dB at ``wc`` with
      the phase margin ``pm``.
    - **Without one**, the controller has the least load error that a robust
      loop allows: the least integrated absolute error (IAE) after a unit step
      at the input of ``L``, with the peaks of the sensitivity functions S and
      T at most ``Ms``. You can also limit how much measurement noise reaches
      the controller's output, with ``Mn``.

    If the type asked for can't do that, or does it no better than a simpler
    one, the simpler one is returned, with a warning. If none can, the error
    says why. The calls are like those of MATLAB's ``pidtune``; the methods
    are not.

    Parameters
    ----------
    L : TransferFunction or StateSpace
        The plant times the sensor: continuous-time, with one input and one
        output. Use ``control.pade`` for a delay. Without ``wc`` the delay
        matters: it is often what limits the gain.
    kind : str
        ``"PI"``, ``"PID"`` or ``"PIDF"`` (a PID with a filtered derivative),
        in any case. This is the most complex type that may be returned.
    wc : float, optional
        The gain crossover frequency, in rad/s.
    pm : float, optional
        Only with ``wc``: the phase margin, in degrees. The default is 60.
    Ms : float, optional
        Only without ``wc``: the limit on the peaks of S and T, above 1 and at
        most 2. The default is 1.4. A higher limit gives a faster loop that is
        less robust.
    Mn : float, optional
        Only without ``wc``, and not for a PID, which has no filter: the limit
        on the controller's gain at high frequency, ``Kp + Kd/Tf``. That is how
        far the output jumps when the measurement jumps by 1. To choose it,
        divide the largest jump you accept in the output by the size of the
        sudden errors in the measurement, such as one encoder step. With a
        limit, the search also finds the best filter.
    placement : {"equal-zeros", "fixed-ratios"}, optional
        Only with ``wc``: how a PID or PIDF uses the one parameter that the
        crossover and the margin leave free. ``"equal-zeros"``, the default, is
        Ti = 4 Td (Åström & Hägglund (1984); Ziegler & Nichols (1942)).
        ``"fixed-ratios"`` puts the integral zero at ``wc/integral_ratio``, the
        rule of rtcbook 0.2.0.
    integral_ratio : float, optional
        Only for ``"fixed-ratios"``, where the default is 10.
    filter_ratio : float, optional
        Puts the PIDF's filter pole at ``filter_ratio`` times the crossover,
        with or without ``wc``. The default is 3. Leave it out with ``Mn``.

    Returns
    -------
    TunedPID
        The gains ``Kp``, ``Ki``, ``Kd`` and ``Tf``, the type returned
        (``kind``), the transfer function (``tf``), the margins, peaks, load
        error (``iae``) and gain at high frequency (``Mn``) achieved, and a
        ``report()`` that explains the design.

    Raises
    ------
    ValueError
        If no allowed type meets the demands, if the load error has no least
        value because ``L`` doesn't limit the gain, or if an argument is out of
        range.

    Warns
    -----
    UserWarning
        If a simpler type than ``kind`` is returned, or if Ms is above 2.

    Notes
    -----
    With ``wc``, the controller must add the phase
    ``theta = pm - 180° - angle(L(j wc))`` there. That number decides which
    types are possible: an integrator lags by 90°, a PI by 0 to 90°, and a lead
    needs derivative action. See :mod:`rtcbook.tuning.designs` for the
    equations. Every design is then checked over all frequencies. The closed
    loop must be stable, no crossover may have a smaller margin than ``pm``,
    and the loop gain must end below 1.

    Without ``wc``, the method is that of Garpinger & Hägglund (2008), a search
    over the integral and derivative times. See :mod:`rtcbook.tuning.optimal`.
    A PIDF takes a few seconds, or 10 seconds or more for a plant with a very
    sharp resonance or several light ones. For a simple enough plant a higher
    gain is always better, such as a PIDF's for a motor without any delay. Then
    the error asks for a delay, an ``Mn`` or a ``wc``.

    ``Mn`` is the measure of noise of Šekara & Mataušek (2012). It counts all
    frequencies alike, so it suits errors that change from one sample to the
    next, such as the steps of an encoder. It says nothing about slow errors,
    which no controller can tell from motion of the plant. The method note
    (docs/pid-tuning.md in the source) has a primer.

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
    .. [5] Garpinger, O. & Hägglund, T. (2008). A software tool for robust PID
       design. IFAC Proceedings Volumes 41(2), 6416-6421.
    .. [6] Garpinger, O. (2009). Design of Robust PID Controllers with
       Constrained Control Signal Activity. Licentiate thesis, Lund University.
    .. [7] Šekara, T. B. & Mataušek, M. R. (2012). PID controller tuning based
       on the classification of stable, integrating and unstable processes in a
       parameter plane. Chapter 6 of Frontiers in Advanced Control Systems,
       InTech.

    Examples
    --------
    >>> import control as ct
    >>> import rtcbook
    >>> L = ct.tf([1], [1, 4, 6, 4, 1])
    >>> C = rtcbook.pidtune(L, "PI", 0.3)
    >>> print(C)
    PI: Kp = 0.71165, Ki = 0.285416
    >>> print(f"{C.phase_margin:.1f} {C.Ms:.2f} {C.iae:.2f}")
    60.0 1.68 3.60

    Without a crossover:

    >>> C = rtcbook.pidtune(L, "PID")
    >>> print(f"{C.Kp:.2f} {C.Ki:.2f} {C.Ms:.2f} {C.iae:.2f}")
    1.33 0.63 1.40 2.14

    With a limit on the noise:

    >>> C = rtcbook.pidtune(L, "PIDF", Mn=5)
    >>> print(f"{C.Mn:.2f} {C.Ms:.2f} {C.iae:.2f}")
    5.00 1.40 2.80
    """
    kind = str(kind).lower()
    if kind not in ("pi", "pid", "pidf"):
        raise ValueError(f"kind must be one of 'PI', 'PID', 'PIDF', not {kind!r}")
    if placement is not None and placement not in _PLACEMENTS:
        raise ValueError(f"placement must be one of {_PLACEMENTS}, not {placement!r}")
    if not isinstance(L, (ct.TransferFunction, ct.StateSpace)) or not L.issiso():
        raise ValueError("L must be a single-input, single-output transfer function or state-space model "
                         "(control.tf, control.ss)")
    if not ct.isctime(L, strict=False):
        raise ValueError("pidtune designs continuous-time controllers; L is discrete")
    if Mn is not None:
        if wc is not None:
            raise ValueError("Mn applies only without wc; for a given crossover, C.Mn tells what came out")
        if filter_ratio is not None:
            raise ValueError("With Mn, the search finds the filter, so leave out filter_ratio")
        if kind == "pid":
            raise ValueError("Mn can't limit a PID without a filter. Ask for a PIDF")
        if not (np.isfinite(Mn) and Mn > 0):
            raise ValueError("Mn must be a finite number > 0")
        Mn = float(Mn)
    filter_ratio = _FILTER_RATIO if filter_ratio is None else filter_ratio
    if not (np.isfinite(filter_ratio) and filter_ratio > 0):
        raise ValueError("filter_ratio must be a finite number > 0")

    if wc is None:
        for name, value in (("pm", pm), ("placement", placement), ("integral_ratio", integral_ratio)):
            if value is not None:
                raise ValueError(f"{name} applies only to a design for a given crossover; give wc too, or use Ms")
        Ms = _DEFAULT_PEAK if Ms is None else float(Ms)
        if not 1 < Ms <= _MAX_PEAK:
            raise ValueError(f"Ms must be above 1 and at most {_MAX_PEAK:g}")
        design, alerts = _least_load_error(L, kind, Ms, float(filter_ratio), Mn)
    else:
        if Ms is not None:
            raise ValueError("Ms applies only without wc; for a given crossover, choose the phase margin pm")
        pm = 60.0 if pm is None else pm
        if not (np.isfinite(wc) and wc > 0) or not 0 < pm < 90:
            raise ValueError("need a finite wc > 0 and 0 < pm < 90 degrees")
        placement = placement or "equal-zeros"
        if integral_ratio is not None and placement != "fixed-ratios":
            raise ValueError("integral_ratio applies only to placement='fixed-ratios'")
        integral_ratio = 10.0 if integral_ratio is None else integral_ratio
        if not (np.isfinite(integral_ratio) and integral_ratio > 0):
            raise ValueError("integral_ratio must be a finite number > 0")
        design, alerts = _at_crossover(L, kind, float(wc), float(pm), placement, float(integral_ratio),
                                       float(filter_ratio))
    for alert in alerts:
        warnings.warn(f"pidtune: {alert}", UserWarning, stacklevel=2)
    return design


def _plant(L, wc: float) -> ct.TransferFunction:
    """``L`` as a transfer function that a controller with integral action can
    make stable, as far as its poles and zeros tell."""
    plant = as_tf(L, wc)
    if _integral_is_cancelled(plant, wc):
        raise ValueError("L has a zero at s = 0, which cancels the controller's integral action")
    hidden = cancelled_pole(plant)
    if hidden is not None:
        raise ValueError(f"L has a zero that cancels its {'unstable' if hidden.real > 1e-6 * abs(hidden) else 'undamped'} "
                         f"pole at s = {_root(hidden)}, so no controller can make the closed loop stable")
    return plant


def _at_crossover(L, kind, wc, pm, placement, integral_ratio, filter_ratio) -> tuple[TunedPID, list[str]]:
    """The design for a given crossover and margin, with its warnings."""
    plant = _plant(L, wc)
    if any(vanishes(c, 1j * wc) for c in _polynomials(plant)):
        raise ValueError(f"L has a pole or a zero at j{wc:g}; choose another wc")

    methods = _methods(kind, placement, integral_ratio, filter_ratio)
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

    return TunedPID(
        C.Kp, C.Ki, C.Kd, C.Tf, C.kind, requested=kind, wc=wc, target_margin=pm, placement=placement, phase_needed=theta,
        check=check, method=method.text, citation=method.citation,
        references=tuple(REFERENCES[key] for key in method.keys), notes=tuple(alerts + notes),
        iae=load_error(C, plant)), alerts


def _least_load_error(L, kind, Ms, filter_ratio, Mn) -> tuple[TunedPID, list[str]]:
    """The design with the least load error, with its warnings."""
    middle = float(np.exp(np.mean(np.log(_sizes(L.poles())))))
    plant = _plant(L, middle)
    if not limits_gain(plant, kind, Ms, filter_ratio, Mn):
        raise ValueError(_no_limit(plant, kind, Mn))
    C = least_error(plant, kind, Ms, filter_ratio, Mn)
    if C is None:
        ratio = filter_ratio if Mn is None else None  # with Mn, the filter is free
        peak = least_peak(plant, kind, ratio)
        noise = least_noise(plant, kind, Ms) if Mn is not None and peak <= Ms else np.inf
        raise ValueError(_too_quiet(kind, Ms, Mn, noise) if 0 < noise < np.inf else
                         _nothing_robust(plant, kind, Ms, ratio, peak))

    # Judge it with a model that is accurate at the crossover that resulted.
    wc = max((w for w, _ in check_loop(C, plant, middle).crossovers), default=middle)
    plant = as_tf(L, wc)
    check = check_loop(C, plant, wc)
    if not check.stable or max(check.Ms, check.Mt) > _PEAK_TOLERANCE * Ms:
        raise ValueError(f"the search failed: the design it found has peaks of {check.Ms:.3g} (S) and {check.Mt:.3g} (T), "
                         f"above the limit of {Ms:g}. A robust design may still exist. Try another Ms, or give a wc.")
    alerts = []
    if C.kind != kind:
        alerts.append(f"found no {kind.upper()} with less load error than {_a(C.kind)}, so this is {_a(C.kind)}")
    notes = []
    if Mn is not None and not limits_gain(plant, "pi" if kind == "pi" else "pid", Ms):  # a PID, because the filter is free
        notes.append(f"L itself doesn't limit the gain, only Mn does. A real loop has a limit, {_DELAY}")
    cite = REFERENCES["garpinger2008"], REFERENCES["garpinger2009"]
    method = "least IAE with the Nyquist curve outside the Ms and Mt circles"
    citation = f"{cite[0].short}; {cite[1].short}, chapter 4"
    references = (*cite, REFERENCES["astrom1998"])
    if Mn is not None:
        if C.kind != "i":
            method += f" and {'Kp + Kd/Tf' if C.kind == 'pidf' else 'Kp'} at most {Mn:g}"
        method += ", filter found by the search" if C.kind == "pidf" else ""
        more = REFERENCES["sekara2012"], REFERENCES["garpinger2015"]
        citation += f"; {more[0].short}, eq. 4; {more[1].short}, eq. 3.12"
        references += more
    elif C.kind == "pidf":
        method += f", filter pole at {filter_ratio:g} wc"
    return TunedPID(
        C.Kp, C.Ki, C.Kd, C.Tf, C.kind, requested=kind, wc=max((w for w, _ in check.crossovers), default=wc),
        target_margin=None, placement=None, phase_needed=None, check=check, method=method, citation=citation,
        references=references, notes=tuple(alerts + notes), iae=load_error(C, plant), Ms_limit=Ms, Mn_limit=Mn), alerts


def _no_limit(plant, kind, Mn) -> str:
    """The message for a plant that doesn't limit the gain."""
    num, den = _polynomials(plant)
    if np.trim_zeros(num, "f")[0] / np.trim_zeros(den, "f")[0] < 0:
        # All zeros are in the left half-plane, so this is also the sign of the loop's last coefficient.
        return f"no {kind.upper()} controller makes the closed loop stable, because L's gain is negative. {_NEGATE}"
    message = (f"L doesn't limit the gain of {_a(kind)}: a higher gain always gives less load error, so no design is the "
               f"best. A real loop has a limit, {_DELAY}")
    if Mn is not None:
        return message + ". Mn can't replace it here, because L has as many zeros as poles."
    # A limit on the noise is enough, unless it leaves the integral gain free.
    enough = kind != "pid" and limits_gain(plant, kind, _DEFAULT_PEAK, Mn=1.0)
    message += f". Otherwise, give {'an Mn or ' if enough else ''}a wc"
    if kind != "pi" and limits_gain(plant, "pi", _DEFAULT_PEAK):
        message += ", or ask for a PI"
    return message + "."


def _too_quiet(kind, Ms, Mn, lowest) -> str:
    """The message for when only a higher limit on the noise has a design."""
    digits = 2 - int(np.floor(np.log10(lowest)))
    needed = np.ceil(1.02 * lowest * 10.0**digits) / 10.0**digits
    return (f"found no {kind.upper()} controller that keeps the peaks of S and T at or below {Ms:g} with an Mn of at most "
            f"{Mn:g}. The lowest Mn found is {lowest:.3g}, so try Mn={needed:.6g} or more. A higher Ms may also help.")


def _nothing_robust(plant, kind, Ms, filter_ratio, lowest) -> str:
    """The message for when no design meets the limit on the peaks."""
    if not np.isfinite(lowest):
        message = f"found no {kind.upper()} controller that makes the closed loop stable. "
        if np.isfinite(least_peak(-plant, kind, filter_ratio)):
            return message + _NEGATE
        if kind == "pi" and np.isfinite(least_peak(plant, "pidf", filter_ratio)):
            return message + "A PIDF can, so ask for that."
        return message + "Check the model L."
    message = (f"found no {kind.upper()} controller that keeps the peaks of S and T at or below {Ms:g}. "
               f"The lowest peak found is {lowest:.2f}")
    needed = np.ceil(102 * lowest) / 100
    if needed <= _MAX_PEAK:
        return f"{message}, so try Ms={needed:g} or more."
    return f"{message}, and the highest limit allowed is {_MAX_PEAK:g}. If L has a delay, a smaller one would help."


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
        message += " " + _NEGATE
    return message
