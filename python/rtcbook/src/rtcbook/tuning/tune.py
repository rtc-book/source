"""``pidtune``: choose a controller type, design it, and check the loop."""

from __future__ import annotations

import warnings
from collections.abc import Callable
from dataclasses import dataclass
from math import atan, degrees

import control as ct
import numpy as np

from .controllers import PID, polynomials
from .crossover import least_error_at, least_peak_at, most_margin_at
from .designs import equal_zeros, fixed_ratios, integrator, phase_needed, pi
from .margins import LoopCheck, as_tf, cancelled_pole, check_loop, vanishes
from .noise import Program, h2_norm, hold_delay, noise_ratio
from .optimal import RandomNoise, _sizes, least_error, least_noise, least_peak, limits_gain, load_error
from .references import REFERENCES
from .result import TunedPID, _a

__all__ = ["pidtune"]

_PLACEMENTS = ("equal-zeros", "fixed-ratios", "least-error")
_FILTERS = ("derivative", "measurement")
_MAX_PEAK = 2.0  # Garpinger (2015), pp. 33 and 64: reasonable values of Ms and Mt are 1.2 to 2.0
_DEFAULT_PEAK = 1.4  # Garpinger (2015) uses it as the standard limit
_MAX_LEAD = 50.0  # degrees; Åström (2002), chapter 6
_MARGIN_TOLERANCE = 1e-6  # degrees
_PEAK_TOLERANCE = 1.005
_MUCH = 0.7  # a note says so if the design without a limit on the peaks has less than this much of the load error
_PROGRAM_TOLERANCE = 1.05  # for a given crossover, a note says so if the program's peaks are higher than this, over the design's
_FILTER_RATIO = 3.0  # the filter pole over the crossover
_DELAY = "such as the delay of its sampling. Give the sample period T to include that"
_DELAY_IN_L = ("such as the delay of its sampling. Include that in L, for example "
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


def pidtune(L, kind, wc=None, pm=None, *, T=None, Ms=None, Mn=None, noise=None, H2=None, filter=None,
            placement=None, integral_ratio=None, filter_ratio=None):
    """Design a PI, PID or PIDF controller by published methods.

    There are three ways to say what you want:

    - **With a crossover ``wc``**, the loop ``C L`` crosses 0 dB at ``wc`` with
      the phase margin ``pm``. The gains come from equations.
    - **With ``wc`` and a limit ``Ms``**, the controller has the least load
      error of those that cross over at ``wc``: the least integrated absolute
      error (IAE) after a unit step at the input of ``L``. The peaks of the
      sensitivity functions S and T are at most ``Ms``. If you also give
      ``pm``, the phase margin is at least that.
    - **Without ``wc``**, the search finds the best crossover too. You can also
      limit how much measurement noise reaches the controller's output, with
      ``Mn`` or ``noise``.

    If the type asked for can't do that, or does it no better than a simpler
    one, the simpler one is returned, with a warning. If none can, the error
    says why.

    Parameters
    ----------
    L : TransferFunction or StateSpace
        The plant times the sensor: continuous-time, with one input and one
        output. Use ``control.pade`` for a delay. Without ``wc`` the delay
        matters: it is often what limits the gain. Leave the delay of the
        sampling to ``T``.
    kind : str
        ``"PI"``, ``"PID"`` or ``"PIDF"`` (a PID with a filtered derivative),
        in any case. This is the most complex type that may be returned.
    wc : float, optional
        The gain crossover frequency, in rad/s.
    pm : float, optional
        Only with ``wc``: the phase margin, in degrees. The default is 60,
        unless you give ``Ms``. With ``Ms`` or ``placement="least-error"`` it is
        a minimum.
    T : float, optional
        The sample period in seconds, if a program will run the controller. It
        adds half a sample of delay to ``L``, because the output is held for a
        sample. The design is also analyzed as a program, converted with
        Tustin's method. With a limit ``Ms``, the program's peaks of S and T are
        at most ``Ms`` too. Otherwise you are told if the program is less robust
        than the design. The report gives the program's random noise. Not for a
        PID, which can't run as a program without a filter.
    Ms : float, optional
        The limit on the peaks of S and T, above 1 and at most 2. A higher
        limit gives less load error and a loop that is less robust. Peaks of at
        most 1.4 guarantee a phase margin of 42°, and 2 one of 29°. Without
        ``wc`` the default is 1.4. With ``wc``, giving ``Ms`` asks for the least
        load error.
    Mn : float, optional
        Only without ``wc``, and not for a PID, which has no filter: the limit
        on the controller's gain at high frequency, ``Kp + Kd/Tf``. That is how
        far the output jumps when the measurement jumps by 1. To choose it,
        divide the largest jump you accept in the output by the size of the
        sudden errors in the measurement, such as one encoder step. With a
        limit, the search also finds the best filter.
    noise : float, optional
        Only without ``wc``, and with ``T``: the limit on the random noise in the
        program's output. It is the rms in the output over the rms in the
        measurement, if each sample has its own independent error. Design
        without it first, and ask for less than the report says. With this
        limit too, the search finds the best filter.
    H2 : float, optional
        Only without ``wc``, and with ``filter="measurement"``: the limit on the
        H2 norm of ``C/(1 + C L)``, the measure of random noise in most papers.
        It needs no ``T``.
    filter : {"derivative", "measurement"}, optional
        Where a PIDF has its filter. ``"derivative"``, the default, is
        ``Kp + Ki/s + Kd s/(Tf s + 1)``. ``"measurement"`` is
        ``(Kp + Ki/s + Kd s)/(Tf^2 s^2/2 + Tf s + 1)``. It is better against
        random noise if the sample rate is more than about 40 times the
        crossover frequency. It needs a limit, ``noise`` or ``H2``.
    placement : {"equal-zeros", "fixed-ratios", "least-error"}, optional
        Only with ``wc``: how a PID or PIDF uses the one parameter that the
        crossover and the margin leave free. ``"equal-zeros"``, the default, is
        Ti = 4 Td (Åström & Hägglund (1984); Ziegler & Nichols (1942)).
        ``"fixed-ratios"`` puts the integral zero at ``wc/integral_ratio``, the
        rule of rtcbook 0.2.0. ``"least-error"`` is the search that ``Ms`` asks
        for. With it, you can give ``pm`` without ``Ms``, which is 2 then.
    integral_ratio : float, optional
        Only for ``"fixed-ratios"``, where the default is 10.
    filter_ratio : float, optional
        Puts the PIDF's filter pole at ``filter_ratio`` times the crossover,
        with or without ``wc``. The default is 3. Leave it out with a limit on
        the noise.

    Returns
    -------
    TunedPID
        The gains ``Kp``, ``Ki``, ``Kd`` and ``Tf``, the type returned
        (``kind``), the transfer function (``tf``), the margins, peaks, load
        error (``iae``) and gain at high frequency (``Mn``) achieved, and a
        ``report()`` that explains the design. With ``T``, ``noise`` is the
        random noise.

    Raises
    ------
    ValueError
        If no allowed type meets the demands, if the load error has no least
        value because ``L`` doesn't limit the gain, if a design for a given
        crossover isn't stable as a program, or if an argument is out of range.

    Warns
    -----
    UserWarning
        If a simpler type than ``kind`` is returned, or if Ms, or a peak of the
        program, is above 2.

    Notes
    -----
    With ``wc`` alone, the controller must add the phase
    ``theta = pm - 180° - angle(L(j wc))`` there. That number decides which
    types are possible: an integrator lags by 90°, a PI by 0 to 90°, and a lead
    needs derivative action. See :mod:`rtcbook.tuning.designs` for the
    equations. Every design is then checked over all frequencies. The closed
    loop must be stable, no crossover may have a smaller margin than ``pm``,
    and the loop gain must end below 1.

    With ``wc`` and ``Ms``, the method is a search over the integral and
    derivative gains. The crossover gives the proportional gain. The loop gain
    stays below 1 above ``wc``, and is at least 3 dB down from ``2 wc`` up. The
    problem is like those of Karimi et al. (2007). See
    :mod:`rtcbook.tuning.crossover`. A PIDF takes about a second.

    Without ``wc``, the method is that of Garpinger & Hägglund (2008), a search
    over the integral and derivative times. See :mod:`rtcbook.tuning.optimal`.
    A PIDF takes a few seconds, or 10 seconds or more for a plant with a very
    sharp resonance or several light ones, and up to about a minute if a limit
    on the noise can't be met. For a simple enough plant a higher
    gain is always better, such as a PIDF's for a motor without any delay. Then
    the error asks for ``T``, an ``Mn`` or a ``wc``.

    ``Mn`` is the measure of noise of Šekara & Mataušek (2012). It counts all
    frequencies alike, so it suits errors that change from one sample to the
    next, such as the steps of an encoder. It says nothing about slow errors,
    which no controller can tell from motion of the plant. The method note
    (docs/pid-tuning.md in the source) has a primer.

    ``noise`` is the ratio that Soltesz et al. (2017) limit, for a program that
    runs every ``T``. ``H2`` is the measure of Garpinger (2015). The filter on
    the measurement is that of Romero Segovia et al. (2014) and Garpinger.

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
    .. [8] Soltesz, K., Grimholt, C. & Skogestad, S. (2017). Simultaneous
       design of proportional-integral-derivative controller and measurement
       filter by optimisation. IET Control Theory & Applications 11(3), 341-348.
    .. [9] Romero Segovia, V., Hägglund, T. & Åström, K. J. (2014). Design of
       measurement noise filters for PID control. IFAC Proceedings Volumes
       47(3), 8359-8364.
    .. [10] Karimi, A., Kunze, M. & Longchamp, R. (2007). Robust controller
       design by linear programming with application to a double-axis
       positioning system. Control Engineering Practice 15(2), 197-208.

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

    The equations, and the least load error at the same crossover with a margin
    of at least 60°:

    >>> C = rtcbook.pidtune(L, "PID", 0.5)
    >>> print(f"{C.phase_margin:.1f} {C.Ms:.2f} {C.iae:.2f}")
    60.0 1.57 2.07
    >>> C = rtcbook.pidtune(L, "PID", 0.5, pm=60, Ms=1.6)
    >>> print(f"{C.phase_margin:.1f} {C.Ms:.2f} {C.iae:.2f}")
    67.6 1.54 1.88

    Without a crossover:

    >>> C = rtcbook.pidtune(L, "PID")
    >>> print(f"{C.Kp:.2f} {C.Ki:.2f} {C.Ms:.2f} {C.iae:.2f}")
    1.33 0.63 1.40 2.14

    With a limit on the noise:

    >>> C = rtcbook.pidtune(L, "PIDF", Mn=5)
    >>> print(f"{C.Mn:.2f} {C.Ms:.2f} {C.iae:.2f}")
    5.00 1.40 2.80

    For a program that runs every 0.1 s, with a limit on the random noise:

    >>> C = rtcbook.pidtune(L, "PIDF", T=0.1, noise=2)
    >>> print(f"{C.noise:.2f} {C.Ms:.2f} {C.iae:.2f}")
    2.00 1.40 3.42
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
    T, noise, H2 = (_positive(name, value) for name, value in (("T", T), ("noise", noise), ("H2", H2)))
    _check_noise_arguments(kind, wc, T, Mn, noise, H2, filter, filter_ratio)
    filter_ratio = _FILTER_RATIO if filter_ratio is None else filter_ratio
    if not (np.isfinite(filter_ratio) and filter_ratio > 0):
        raise ValueError("filter_ratio must be a finite number > 0")

    if wc is None:
        for name, value in (("pm", pm), ("placement", placement), ("integral_ratio", integral_ratio)):
            if value is not None:
                raise ValueError(f"{name} applies only to a design for a given crossover; give wc too, or use Ms")
        Ms = _limit(_DEFAULT_PEAK if Ms is None else Ms)
        design, alerts = _least_load_error(L, kind, Ms, float(filter_ratio), T, Mn, noise, H2, filter or "derivative")
    else:
        placement = placement or ("equal-zeros" if Ms is None else "least-error")
        if Ms is not None and placement != "least-error":
            raise ValueError(f"Ms with wc asks for the least load error, so it doesn't go with placement={placement!r}")
        pm = 60.0 if pm is None and Ms is None else pm
        if not (np.isfinite(wc) and wc > 0) or not (pm is None or 0 < pm < 90):
            raise ValueError("need a finite wc > 0 and 0 < pm < 90 degrees")
        if integral_ratio is not None and placement != "fixed-ratios":
            raise ValueError("integral_ratio applies only to placement='fixed-ratios'")
        integral_ratio = 10.0 if integral_ratio is None else integral_ratio
        if not (np.isfinite(integral_ratio) and integral_ratio > 0):
            raise ValueError("integral_ratio must be a finite number > 0")
        if placement == "least-error":
            design, alerts = _least_load_error_at(L, kind, float(wc), pm and float(pm), _limit(_MAX_PEAK if Ms is None else Ms),
                                                  float(filter_ratio), T)
        else:
            design, alerts = _at_crossover(L, kind, float(wc), float(pm), placement, float(integral_ratio),
                                           float(filter_ratio), T)
    for alert in alerts:
        warnings.warn(f"pidtune: {alert}", UserWarning, stacklevel=2)
    return design


def _limit(Ms) -> float:
    if not 1 < Ms <= _MAX_PEAK:
        raise ValueError(f"Ms must be above 1 and at most {_MAX_PEAK:g}")
    return float(Ms)


def _positive(name, value) -> float | None:
    if value is None:
        return None
    if not (np.isfinite(value) and value > 0):
        raise ValueError(f"{name} must be a finite number > 0")
    return float(value)


def _check_noise_arguments(kind, wc, T, Mn, noise, H2, filter, filter_ratio) -> None:
    """Refuse what can't be combined, and say what to do instead."""
    if filter is not None and filter not in _FILTERS:
        raise ValueError(f"filter must be one of {_FILTERS}, not {filter!r}")
    if kind == "pid" and (T or noise):
        raise ValueError("a PID without a filter can't run as a program: Tustin's method gives it a pole at z = -1, "
                         "so its output would never settle. Ask for a PIDF")
    if wc is not None:
        if noise:
            raise ValueError("noise applies only without wc; for a given crossover, C.noise tells what came out if you give T")
        if H2:
            raise ValueError("H2 applies only without wc")
        if filter == "measurement":
            raise ValueError("filter='measurement' applies only without wc")
    if sum(limit is not None for limit in (Mn, noise, H2)) > 1:
        raise ValueError("give only one limit on the noise: Mn, noise or H2")
    if noise and not T:
        raise ValueError("noise needs the sample period T too")
    if (noise or H2) and filter_ratio is not None:
        raise ValueError(f"With {'noise' if noise else 'H2'}, the search finds the filter, so leave out filter_ratio")
    if filter == "measurement":
        if kind != "pidf":
            raise ValueError("only a PIDF has a filter on the measurement")
        if Mn:
            raise ValueError("Mn can't limit a PIDF with the filter on the measurement, because its gain falls to zero at "
                             "high frequency. Use noise (with T) or H2")
        if not (noise or H2):
            raise ValueError("filter='measurement' needs a limit on the random noise: noise (with T) or H2")
    elif H2:
        raise ValueError("H2 needs a PIDF with filter='measurement'. For other controllers the norm is infinite, "
                         "so use noise (with T) or Mn")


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


def _plant_at(L, wc, T) -> ct.TransferFunction:
    """``L`` for a design with a crossover at ``wc``, with the delay of a
    program's sampling."""
    plant = _plant(L * hold_delay(T) if T else L, wc)
    if any(vanishes(c, 1j * wc) for c in _polynomials(plant)):
        raise ValueError(f"L has a pole or a zero at j{wc:g}; choose another wc")
    return plant


def _lead_note(lead) -> str:
    return (f"{REFERENCES['astrom2002'].short} gives about {_MAX_LEAD:g}° as the most lead to expect from "
            f"derivative action, and this needs {lead:.1f}°; watch the measurement noise")


def _less_robust(C, program, wc, check, remedy: str | None = "a lower wc") -> tuple[str | None, bool]:
    """What to say if a design for a given crossover is less robust as a
    program, and whether that is worth a warning. ``remedy`` is what else
    than a shorter T would help."""
    real = check_loop(C, program.plant(wc), wc)
    either = f"a shorter T or {remedy}" if remedy else "a shorter T"
    if not real.stable:
        raise ValueError(f"the design is stable, but not as a program with T = {program.T:g} s. Try {either}.")
    peak, design = max(real.Ms, real.Mt), max(check.Ms, check.Mt)
    if peak <= _PROGRAM_TOLERANCE * design:
        return None, False
    return (f"the program is less robust than the design: at T = {program.T:g} s its highest peak of S and T is {peak:.2f} "
            f"instead of {design:.2f}. {either[0].upper()}{either[1:]} brings them together"), peak > _MAX_PEAK


def _round_up(x: float) -> str:
    """``x`` with three digits, and never less than it."""
    digits = 2 - int(np.floor(np.log10(x)))
    return f"{np.ceil(x * 10.0**digits) / 10.0**digits:.6g}"


def _at_crossover(L, kind, wc, pm, placement, integral_ratio, filter_ratio, T) -> tuple[TunedPID, list[str]]:
    """The design for a given crossover and margin, with its warnings."""
    plant = _plant_at(L, wc, T)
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
        notes.append(_lead_note(theta))
    if method.kind in ("pid", "pidf"):
        simpler = _search(plant, methods[1:], wc, pm)[2]
        if simpler is not None and simpler[0].kind == "pi":
            notes.append("a PI would also meet the margin, and would amplify measurement noise less")
    noise = None
    if T:
        program = Program(L, T)
        text, serious = _less_robust(C, program, wc, check)
        if text:
            (alerts if serious else notes).append(text)
        noise = noise_ratio(C, program, wc)

    return TunedPID(
        C.Kp, C.Ki, C.Kd, C.Tf, C.kind, requested=kind, wc=wc, target_margin=pm, placement=placement, phase_needed=theta,
        check=check, method=method.text, citation=method.citation,
        references=tuple(REFERENCES[key] for key in method.keys), notes=tuple(alerts + notes),
        iae=load_error(C, plant), T=T, noise=noise, H2=h2_norm(C, plant, wc)), alerts


def _least_load_error_at(L, kind, wc, pm, Ms, filter_ratio, T) -> tuple[TunedPID, list[str]]:
    """The design with the least load error at a given crossover, with its
    warnings."""
    plant = _plant_at(L, wc, T)
    program = Program(L, T) if T else None
    C = least_error_at(plant, kind, wc, Ms, pm, filter_ratio, program)
    if C is None:
        raise ValueError(_nothing_at(L, plant, program, kind, wc, pm, Ms, filter_ratio))
    check = check_loop(C, plant, wc)
    loops = (check, check_loop(C, program.plant(wc), wc)) if T else (check,)
    highest = max((w for w, _ in check.crossovers), default=np.inf)
    if (any(not loop.stable or max(loop.Ms, loop.Mt) > _PEAK_TOLERANCE * Ms for loop in loops)
            or abs(check.phase_margin) < (pm or 0) - 0.01 or abs(highest / wc - 1) > 1e-4):
        raise ValueError(f"the search failed: the design it found has peaks of {max(loop.Ms for loop in loops):.3g} (S) and "
                         f"{max(loop.Mt for loop in loops):.3g} (T), a phase margin of {check.phase_margin:.1f}° and its highest "
                         f"crossover at {highest:.4g} rad/s. A design may still exist. Try another wc or Ms.")
    alerts, notes = [], []
    if C.kind != kind:
        alerts.append(f"found no {kind.upper()} with less load error at this crossover than {_a(C.kind)}, so this is {_a(C.kind)}")
    lead = float(np.angle(_response(C, wc), deg=True))
    if lead > _MAX_LEAD:
        notes.append(_lead_note(lead))
    error = load_error(C, plant)
    simple = _search(plant, _methods(kind, "equal-zeros", 1.0, filter_ratio)[:1], wc, pm or 60.0)[2]
    if simple and load_error(simple[1], plant) < _MUCH * error:
        notes.append(f"the limit on the peaks costs much load error here: with equal zeros it is {load_error(simple[1], plant):.4g}, "
                     f"and the highest peak {max(simple[2].Ms, simple[2].Mt):.2f}")
    method = "least IAE at the given crossover with the Nyquist curve outside the Ms and Mt circles"
    method += f" and a phase margin of at least {pm:g}°" if pm else ""
    method += f", filter pole at {filter_ratio:g} wc" if C.kind == "pidf" else ""
    cite = REFERENCES["karimi2007"], REFERENCES["garpinger2008"]
    return TunedPID(
        C.Kp, C.Ki, C.Kd, C.Tf, C.kind, requested=kind, wc=wc, target_margin=pm, placement="least-error", phase_needed=None,
        check=check, method=method, citation=f"{cite[0].short}, section 3; {cite[1].short}", references=cite,
        notes=tuple(alerts + notes), iae=error, Ms_limit=Ms, T=T,
        noise=noise_ratio(C, program, wc) if T else None, H2=h2_norm(C, plant, wc)), alerts


def _response(C: PID, w):
    """The controller's frequency response."""
    top, bottom = polynomials(C.Kp, C.Ki, C.Kd, C.Tf, C.filter)
    return np.polyval(top, 1j * w) / np.polyval(bottom, 1j * w)


def _nothing_at(L, plant, program, kind, wc, pm, Ms, filter_ratio) -> str:
    """The message for when no design with the crossover ``wc`` meets the
    limits. ``plant`` includes the delay of the ``program``, and ``L`` doesn't.
    What it suggests was tried."""
    def lowest_limit(plant=plant, kind=kind, program=program, pm=None, **options):
        return least_peak_at(plant, kind, wc, filter_ratio, program, pm, **options)

    def works(Ms, pm):
        return Ms <= _MAX_PEAK and least_error_at(plant, kind, wc, Ms, pm, filter_ratio, program) is not None

    def higher(lowest):
        return np.ceil(102 * lowest) / 100 if np.isfinite(lowest) else np.inf

    message = f"found no {kind.upper()} controller with its crossover at {wc:g} rad/s that "
    # Without wc, there is a best design only if the plant limits the gain.
    other = ["another wc"] + (["give only Ms and let the search find the crossover"] if limits_gain(plant, kind, Ms, filter_ratio) else [])
    lowest = lowest_limit()
    if not np.isfinite(lowest):
        if np.isfinite(lowest_limit(highest=False)):
            message += f"is the highest one and leaves the loop gain 3 dB down from {2 * wc:g} rad/s up. "
        else:
            message += "makes the closed loop stable. "
            if np.isfinite(lowest_limit(-plant, program=None)):
                return message + _NEGATE
        if kind == "pi" and np.isfinite(lowest_limit(kind="pidf")):
            return message + "A PIDF can, so ask for that."
        if program and np.isfinite(lowest_limit(_plant_at(L, wc, None), program=None)):
            return message + f"T = {program.T:g} s is too long for this crossover. Try a shorter one, {_or(other)}."
        return message + f"Try {_or(other)}."

    with_margin = lowest_limit(pm=pm) if pm else lowest
    try_peak = [f"Ms={higher(with_margin):g} or more"] if works(higher(with_margin), pm) else []
    if lowest <= Ms and pm:
        highest = most_margin_at(plant, kind, wc, Ms, filter_ratio, program)
        angles = [a for a in (np.floor(highest), np.floor(highest) - 2) if 0 < a < pm and works(Ms, a)]
        return (f"{message}has a phase margin of at least {pm:g}° and keeps the peaks of S and T at or below {Ms:g}. The highest "
                f"margin found there is {highest:.1f}°, so try {_or([f'pm={a:g} or less' for a in angles[:1]] + try_peak + other)}.")
    message += f"keeps the peaks of S and T at or below {Ms:g}"
    if lowest <= Ms:
        return f"{message}. Try {_or(['a higher Ms', *other])}."
    if try_peak:
        return f"{message}. The lowest limit that works there is {with_margin:.2f}, so try {_or(try_peak + other)}."
    if pm and works(higher(lowest), None):
        return (f"{message}. The lowest limit that works there without pm is {lowest:.2f}, "
                f"so try {_or([f'a lower pm with Ms={higher(lowest):g} or more', *other])}.")
    message += f". The lowest limit that works there is {lowest:.2f}, and the highest allowed is {_MAX_PEAK:g}"
    if kind == "pi" and lowest_limit(kind="pidf") < _MAX_PEAK:
        return f"{message}. Ask for a PIDF, or try {_or(other)}."
    return f"{message}. Try {_or(other)}."


def _or(choices) -> str:
    return choices[0] if len(choices) == 1 else f"{', '.join(choices[:-1])}, or {choices[-1]}"


def _least_load_error(L, kind, Ms, filter_ratio, T, Mn, noise, H2, filter) -> tuple[TunedPID, list[str]]:
    """The design with the least load error, with its warnings."""
    held = L * hold_delay(T) if T else L
    middle = float(np.exp(np.mean(np.log(_sizes(held.poles())))))
    plant = _plant(held, middle)
    program = Program(L, T) if T else None
    random = RandomNoise(noise, program) if noise else RandomNoise(H2) if H2 else None
    if not limits_gain(plant, kind, Ms, filter_ratio, Mn, random):
        raise ValueError(_no_limit(plant, kind, Mn))
    C = least_error(plant, kind, Ms, filter_ratio, Mn, random=random, program=program, filter=filter)
    name, limit = next(((n, v) for n, v in (("Mn", Mn), ("noise", noise), ("H2", H2)) if v is not None), (None, None))
    if C is None:
        ratio = filter_ratio if limit is None else None  # with a limit on the noise, the filter is free
        limits = {"random": random, "program": program, "filter": filter}
        peak = least_peak(plant, kind, ratio, **limits)
        lowest = least_noise(plant, kind, Ms, **limits) if limit is not None and peak <= Ms else np.inf
        raise ValueError(_too_quiet(kind, Ms, name, limit, lowest) if 0 < lowest < np.inf else
                         _nothing_robust(L, plant, program, kind, Ms, ratio, peak, name))

    # Judge it with a model that is accurate at the crossover that resulted.
    wc = max((w for w, _ in check_loop(C, plant, middle).crossovers), default=middle)
    plant = as_tf(held, wc)
    check = check_loop(C, plant, wc)
    notes = []
    for loop in (check, check_loop(C, program.plant(wc), wc)) if T else (check,):
        if not loop.stable or max(loop.Ms, loop.Mt) > _PEAK_TOLERANCE * Ms:
            raise ValueError(f"the search failed: the design it found has peaks of {loop.Ms:.3g} (S) and {loop.Mt:.3g} (T), "
                             f"above the limit of {Ms:g}. A robust design may still exist. Try another Ms, or give a wc.")
    alerts = []
    if C.kind != kind:
        alerts.append(f"found no {kind.upper()} with less load error than {_a(C.kind)}, so this is {_a(C.kind)}")
    if limit is not None and not limits_gain(plant, "pi" if kind == "pi" else "pid", Ms):  # a PID, because the filter is free
        notes.append(f"L itself doesn't limit the gain, only {name} does. A real loop has a limit, {_DELAY}")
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
    elif random:
        method += f" and random noise at most {noise:g} times the measurement's" if noise else f" and the H2 norm of C S at most {H2:g}"
        method += ", filter found by the search" if C.kind == "pidf" else ""
        if noise:
            citation += f"; {REFERENCES['soltesz2017'].short}, section 4.2"
            references += (REFERENCES["soltesz2017"],)
        if H2 or C.filter == "measurement":
            equations = ["4"] * (C.filter == "measurement") + ["13"] * bool(H2)
            citation += f"; {REFERENCES['garpinger2015'].short}, paper IV, eq{'s' * (len(equations) > 1)}. {' and '.join(equations)}"
            references += (REFERENCES["garpinger2015"],)
        if C.filter == "measurement":
            citation += f"; {REFERENCES['romerosegovia2014'].short}, eq. 3"
            references += (REFERENCES["romerosegovia2014"],)
    elif C.kind == "pidf":
        method += f", filter pole at {filter_ratio:g} wc"
    return TunedPID(
        C.Kp, C.Ki, C.Kd, C.Tf, C.kind, requested=kind, wc=max((w for w, _ in check.crossovers), default=wc),
        target_margin=None, placement=None, phase_needed=None, check=check, method=method, citation=citation,
        references=references, notes=tuple(alerts + notes), iae=load_error(C, plant), Ms_limit=Ms, Mn_limit=Mn, T=T,
        noise=noise_ratio(C, program, wc) if T else None, noise_limit=noise, H2=h2_norm(C, plant, wc), H2_limit=H2, filter=C.filter), alerts


def _no_limit(plant, kind, Mn) -> str:
    """The message for a plant that doesn't limit the gain."""
    num, den = _polynomials(plant)
    if np.trim_zeros(num, "f")[0] / np.trim_zeros(den, "f")[0] < 0:
        # All zeros are in the left half-plane, so this is also the sign of the loop's last coefficient.
        return f"no {kind.upper()} controller makes the closed loop stable, because L's gain is negative. {_NEGATE}"
    message = (f"L doesn't limit the gain of {_a(kind)}: a higher gain always gives less load error, so no design is the "
               f"best. A real loop has a limit, {_DELAY_IN_L if kind == 'pid' else _DELAY}")
    if Mn is not None:
        return message + ". Mn can't replace it here, because L has as many zeros as poles."
    # A limit on the noise is enough, unless it leaves the integral gain free.
    enough = kind != "pid" and limits_gain(plant, kind, _DEFAULT_PEAK, Mn=1.0)
    message += f". Otherwise, give {'an Mn or ' if enough else ''}a wc"
    if kind != "pi" and limits_gain(plant, "pi", _DEFAULT_PEAK):
        message += ", or ask for a PI"
    return message + "."


def _too_quiet(kind, Ms, name, limit, lowest) -> str:
    """The message for when only a higher limit on the noise has a design."""
    return (f"found no {kind.upper()} controller that keeps the peaks of S and T at or below {Ms:g} with "
            f"{'a' if name == 'noise' else 'an'} {name} of at most {limit:g}. The lowest {name} found is {lowest:.3g}, "
            f"so try {name}={_round_up(1.02 * lowest)} or more. A higher Ms may also help.")


def _nothing_robust(L, plant, program, kind, Ms, filter_ratio, lowest, limit) -> str:
    """The message for when no design meets the limit on the peaks. ``plant``
    includes the delay of the ``program``, and ``L`` doesn't. ``limit`` is the
    name of the limit on the noise, if there is one."""
    if not np.isfinite(lowest):
        message = f"found no {kind.upper()} controller that makes the closed loop stable. "
        if np.isfinite(least_peak(-plant, kind, filter_ratio)):
            return message + _NEGATE
        if kind == "pi" and np.isfinite(least_peak(plant, "pidf", filter_ratio, program=program)):
            return message + "A PIDF can, so ask for that."
        if program and np.isfinite(least_peak(as_tf(L, 1 / program.T), "pidf", filter_ratio)):
            return message + f"T = {program.T:g} s is too long for this plant. Try a shorter one."
        return message + "Check the model L."
    message = (f"found no {kind.upper()} controller that keeps the peaks of S and T at or below {Ms:g}. "
               f"The lowest peak found is {lowest:.2f}")
    needed = np.ceil(102 * lowest) / 100
    if needed <= _MAX_PEAK:
        return f"{message}, so try Ms={needed:g} or more." + (f" Then {limit} may have to be higher too." if limit else "")
    if program and least_peak(as_tf(L, 1 / program.T), kind, filter_ratio) < 0.98 * lowest:
        help = "A shorter T would help."
    else:
        help = "If L has a delay, a smaller one would help."
    return f"{message}, and the highest limit allowed is {_MAX_PEAK:g}. {help}"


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
