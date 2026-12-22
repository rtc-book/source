"""Tuning rules: SIMC and AMIGO.

A tuning rule turns a simple model of the plant into the gains by a few
formulas. Each rule here takes the full plant, reduces it to the rule's model
by the rule's own published procedure (:mod:`~rtcbook.tuning.models`),
applies the formulas, and then checks the result on the full plant, as
:func:`~rtcbook.tuning.pidtune` checks its designs. The result is a
:class:`~rtcbook.tuning.result.TunedPID` that also gives the model.

- :func:`simc`: Skogestad's SIMC rules (2003), with the improved iSIMC
  rules of Grimholt & Skogestad (2018) as an option. One knob, ``tau_c``.
"""

from __future__ import annotations

import warnings

import control as ct
import numpy as np

from .controllers import PID
from .margins import as_tf, check_loop
from .models import Model, _check, _plant, half_rule
from .noise import Program, h2_norm, hold_delay, noise_ratio
from .optimal import load_error
from .references import REFERENCES
from .result import TunedPID, _a
from .tune import _MAX_PEAK, _less_robust

__all__ = ["simc"]

_KINDS = ("pi", "pid", "pidf")
_PADE_ORDER = 8  # the order of the Padé approximation of ``delay`` in the checks
_SETTLED = 1e-12  # the filter iteration stops when Tf changes by less than this, relative
_FILTER_ITERATIONS = 100
_MIRROR = 1e-6  # a zero and a pole this close to mirror images, relative to their size, look like a Padé factor
_NEGATE = "If P's gain is meant to be negative, tune -P and negate the gains."
_FORM_NAMES = {"delay": "a pure delay", "first order": "a first-order model", "second order": "a second-order model",
               "integrating": "an integrating model", "integrating with a lag": "an integrating model with a lag",
               "double integrating": "a double-integrating model"}


def simc(P, kind, tau_c=None, *, delay=0.0, T=None, improved=False, N=10.0) -> TunedPID:
    """Tune a PI, PID or PIDF by Skogestad's SIMC rules.

    ``P`` is first reduced by Skogestad's half rule
    (:func:`~rtcbook.tuning.models.half_rule`) to a model with a gain, a
    delay theta and one or two lags or integrators: of first order for a PI,
    and of second order for a PID or PIDF. SIMC's settings for that model
    (Skogestad 2003, Table 1, eqs. 23-27) are in series form, and are
    converted to the package's parallel form (eqs. 35-38). The loop is then
    checked on the full plant: ``P`` with its delay, and with ``T`` the
    program.

    Parameters
    ----------
    P : TransferFunction or StateSpace
        The plant, continuous-time, with one input and one output, without
        its delay. Its poles must be stable or at s = 0, and its poles and
        zeros real.
    kind : {"PI", "PID", "PIDF"}
        The controller. A PIDF has the filter ``Tf = Td/N`` on its
        derivative, where ``Td = Kd/Kp`` of the rule without the filter. Half
        of the filter's lag is counted in the model, as the half rule counts
        any small lag, and the rule is solved again until ``Tf`` settles.
    tau_c : float, optional
        The closed-loop time constant, in seconds: the rule's one knob. A
        larger ``tau_c`` gives a slower and more robust loop. By default it
        is the model's theta, which Skogestad calls tight control (eq. 28).
    delay : float, optional
        The delay of ``P``, in seconds: the plant is ``P(s) e^(-delay s)``.
        Give the delay here, not as a Padé approximation inside ``P``, which
        the half rule would count as a lag and a zero.
    T : float, optional
        The sample period of a program, in seconds. Half of it adds to theta,
        and the checks analyze the program.
    improved : bool, optional
        Use the iSIMC rules of Grimholt & Skogestad (2018), eqs. 15-17 and
        26-28: for a PI, theta/3 is added to the lag, and for a PID, to the
        derivative time. They are better for plants where the delay
        dominates, and the paper calls the original rule still the better
        choice for most of industry.
    N : float, optional
        The ratio of the derivative time to the filter's time constant for a
        PIDF.

    Returns
    -------
    TunedPID
        The controller, with the check of the loop, the model in ``model``
        and ``rule = "SIMC"``. If the rule gives a simpler controller than
        asked for, for example a PI because the model has one lag, that
        comes back with a warning.

    Raises
    ------
    ValueError
        If ``P`` has unstable poles, or complex poles or zeros, for which
        SIMC has no rule; if theta is 0 and no ``tau_c`` is given; or if the
        closed loop is unstable on the full plant. The message gives the
        gains, and suggests a larger ``tau_c`` or :func:`pidtune`.

    Examples
    --------
    Skogestad's example E1, with the result checked on the full plant:

    >>> import control as ct
    >>> from rtcbook import simc
    >>> s = ct.tf("s")
    >>> C = simc(1 / ((s + 1) * (0.2 * s + 1)), "PI")
    >>> print(C.model)
    k 1, theta 0.1, tau1 1.1
    >>> print(f"Kp {C.Kp:.3f}, Ki {C.Ki:.3f}, Ms {C.Ms:.2f}")
    Kp 5.500, Ki 6.875, Ms 1.56

    A slower loop:

    >>> C = simc(1 / ((s + 1) * (0.2 * s + 1)), "PI", tau_c=0.3)
    >>> print(f"Kp {C.Kp:.3f}, Ki {C.Ki:.3f}, Ms {C.Ms:.2f}")
    Kp 2.750, Ki 2.500, Ms 1.28

    References
    ----------
    Skogestad, S. (2003). Simple analytic rules for model reduction and PID
    controller tuning. Journal of Process Control 13(4), 291-309.

    Grimholt, C. & Skogestad, S. (2018). Optimal PI and PID control of
    first-order plus delay processes and evaluation of the original and
    improved SIMC rules. Journal of Process Control 70, 36-46.
    """
    kind = _kind(kind)
    tau_c, delay, T = _check(tau_c=tau_c, delay=delay, T=T)
    N = _check(N=N)[0]
    if kind == "pid" and T:
        raise ValueError("a PID without a filter can't run as a program: Tustin's method gives it a pole at z = -1, "
                         "so its output would never settle. Ask for a PIDF")
    alerts = []
    pade = _looks_like_pade(P)
    try:
        model = half_rule(P, 1 if kind == "pi" else 2, tau_c, delay, T)
    except ValueError as error:
        if pade:
            raise ValueError(f"{error}. {pade}") from None
        raise
    if pade:
        alerts.append(pade)
    if model.gain < 0:
        raise ValueError(f"SIMC's rules are for a plant with a positive gain, and P's is {model.gain:.4g}. {_NEGATE}")
    if tau_c is None and model.theta == 0:
        raise ValueError("SIMC's tau_c is theta by default, and this plant has none: no delay, no lag small enough to "
                         "leave out, and no zero in the right half plane. Give tau_c, T or delay")

    def time(m):
        return m.theta if tau_c is None else tau_c

    C = _simc_gains(model, kind if kind == "pi" else "pid", time(model), improved, 0.0)
    if kind == "pidf" and C.kind == "pid":
        Tf = 0.0
        for _ in range(_FILTER_ITERATIONS):
            model_f = _filtered(model, Tf)
            unfiltered = _simc_gains(model_f, "pid", time(model_f), improved, 0.0)
            new = unfiltered.Kd / unfiltered.Kp / N
            if abs(new - Tf) <= _SETTLED * new:
                break
            Tf = new
        else:
            raise ValueError(f"the filter's lag and the rule don't settle: with N = {N:g} the filter is as slow as the "
                             "loop it filters. Use a larger N, or ask for a PID")
        model, C = model_f, _simc_gains(model_f, "pidf", time(model_f), improved, new)
    tc = time(model)
    if C.kind != kind:
        alerts.append(_simpler(model, kind, C.kind, improved))

    notes = []
    if C.kind in ("pid", "pidf") and model.tau2 is not None and model.tau2 <= model.theta:
        notes.append(f"tau2 ({model.tau2:.4g} s) is not above theta ({model.theta:.4g} s), where "
                     f"{REFERENCES['skogestad2003'].short}, section 6.6, finds derivative action of little use; "
                     "a PI may do as well")
    name = "iSIMC" if improved else "SIMC"
    method = f"{name} for {_FORM_NAMES[model.form]}, with tau_c = "
    method += f"theta = {tc:.4g} s" if tau_c is None else f"{tc:.4g} s (theta = {model.theta:.4g} s)"
    method += f": {_formulas(model.form, C.kind, improved)}"
    if C.kind in ("pid", "pidf"):
        method += "; series form converted to parallel (eqs. 35-38)"
    if C.kind == "pidf":
        method += f", filter Tf = Td/{N:g} with Tf/2 counted in the model"
    keys = ["skogestad2003"] + ["skogestad2012"] * ("Grimholt (2012)" in model.citation) + ["grimholt2018"] * improved
    citation = f"{REFERENCES['skogestad2003'].short}, eqs. 10-12, 23-27 and 35-38"
    if "skogestad2012" in keys:
        citation += f"; {REFERENCES['skogestad2012'].short}, eq. 5.15"
    if improved:
        citation += f"; {REFERENCES['grimholt2018'].short}, eqs. 15-17 and 26-28"
    design, alerts = _finish("SIMC", kind, C, model, P, T, delay, 1 / (tc + model.theta), method, citation,
                             tuple(REFERENCES[key] for key in keys), notes, alerts, "a larger tau_c")
    for alert in alerts:
        warnings.warn(f"simc: {alert}", UserWarning, stacklevel=2)
    return design


def _kind(kind) -> str:
    kind = str(kind).lower()
    if kind not in _KINDS:
        raise ValueError(f"kind must be one of 'PI', 'PID', 'PIDF', not {kind!r}")
    return kind


def _simc_gains(model: Model, kind: str, tau_c: float, improved: bool, Tf: float) -> PID:
    """SIMC's settings for ``model``, in parallel form, with the filter ``Tf``
    for a PIDF. ``kind`` is ``"pi"``, ``"pid"`` or ``"pidf"``; the result is
    simpler where the rule's derivative or proportional part is zero.

    The settings are those of Skogestad (2003), Table 1 (eqs. 23-27), or with
    ``improved`` those of Grimholt & Skogestad (2018), eqs. 15-17 and 26-28.
    The series controller ``Kc (1 + 1/(tau_I s)) (tau_D s + 1)/(Tf s + 1)``
    is converted to ``Kp + Ki/s + Kd s/(Tf s + 1)`` exactly:
    ``Kp = Kc (tau_I + tau_D - Tf)/tau_I``, ``Ki = Kc/tau_I`` and
    ``Kd = Kc tau_D - Kp Tf``. With ``Tf = 0`` that is eqs. 35-38.
    """
    k, theta, form = model.gain, model.theta, model.form
    total = tau_c + theta
    extra = theta / 3 if improved else 0.0
    if form == "delay":
        Ki = 1 / (k * total)
        if not improved:
            return PID(0.0, Ki, 0.0, 0.0, "i")
        # iSIMC: a PI with tau_I = theta/3 (eq. 15 with tau1 = 0); the PID of eq. 16 has Kc -> 0 and
        # Kc/tau_I = Ki, which is the PI Ki (theta/3 + 1/s) in parallel form.
        return PID(Ki * theta / 3, Ki, 0.0, 0.0, "pi")
    if form in ("first order", "second order"):
        tau1 = model.tau1
        if kind == "pi":
            Kc, tI, tD = (tau1 + extra) / (k * total), min(tau1 + extra, 4 * total), 0.0
        else:
            tau2 = model.tau2 or 0.0
            Kc, tI, tD = tau1 / (k * total), min(tau1, 4 * total), tau2 + extra
    elif form in ("integrating", "integrating with a lag"):
        Kc, tI = 1 / (k * total), 4 * total
        tD = 0.0 if kind == "pi" else (model.tau2 or 0.0) + extra
    else:  # double integrating
        Kc, tI, tD = 1 / (4 * k * total**2), 4 * total, 4 * total
    if tD == 0:
        return PID(Kc, Kc / tI, 0.0, 0.0, "pi")
    Kp = Kc * (tI + tD - Tf) / tI
    return PID(Kp, Kc / tI, Kc * tD - Kp * Tf, Tf, "pidf" if Tf else "pid")


def _formulas(form: str, kind: str, improved: bool) -> str:
    """SIMC's settings for the model's form, as text."""
    if form == "delay":
        return "Ki = 1/(k (tau_c + theta)), Kp = Ki theta/3" if improved else "an integrator, Ki = 1/(k (tau_c + theta))"
    extra = " + theta/3" if improved else ""
    if form == "double integrating":
        return "Kc = 1/(4 k'' (tau_c + theta)^2), tau_I = tau_D = 4 (tau_c + theta)"
    if form in ("integrating", "integrating with a lag"):
        text = "Kc = 1/(k' (tau_c + theta)), tau_I = 4 (tau_c + theta)"
        return text if kind == "pi" else text + f", tau_D = {'tau2' if form != 'integrating' else '0'}{extra}"
    if kind == "pi":
        return f"Kc = (tau1{extra})/(k (tau_c + theta)), tau_I = min(tau1{extra}, 4 (tau_c + theta))"
    tau2 = "tau2" if form == "second order" else "0"
    return f"Kc = tau1/(k (tau_c + theta)), tau_I = min(tau1, 4 (tau_c + theta)), tau_D = {tau2}{extra}"


def _simpler(model: Model, kind: str, got: str, improved: bool) -> str:
    """Why the rule gives a simpler controller than asked for."""
    if model.form == "delay":
        if got == "i":
            return f"SIMC's rule for a pure delay is an integrator, so this is {_a(got)}"
        return f"iSIMC's {kind.upper()} for a pure delay has no derivative in parallel form, so this is {_a(got)}"
    return (f"SIMC's {kind.upper()} for {_FORM_NAMES[model.form]} has tau_D = 0, "
            f"so this is {_a(got)}. improved=True gives a PID with tau_D = theta/3" if not improved else
            f"the rule's tau_D is 0, so this is {_a(got)}")


def _filtered(model: Model, Tf: float) -> Model:
    """``model`` with the lag of a filter ``Tf`` counted by the half rule:
    ``Tf/2`` added to the delay and to the smallest lag kept, if any."""
    lags = list(model.lags)
    if lags:
        lags[-1] += Tf / 2
    return Model(model.form, model.gain, model.delay + Tf / 2, tuple(lags), model.method, model.citation, model.alpha)


def _looks_like_pade(P) -> str | None:
    """A warning if every zero of ``P`` in the right half plane is the mirror
    image of a pole, as in a Padé approximation of a delay."""
    try:
        G = _plant(P)
    except ValueError:
        return None
    zeros, poles = G.zeros(), G.poles()
    right = [z for z in zeros if z.real > 0]
    if not right:
        return None
    if all(np.min(np.abs(poles + np.conj(z)), initial=np.inf) <= _MIRROR * abs(z) for z in right):
        return ("P's zeros in the right half plane mirror some of its poles, as in a Padé approximation of a delay. "
                "The half rule would count them as a lag and a zero. If P has a delay, give it with delay= instead")
    return None


def _finish(rule, requested, C, model, L, T, delay, scale, method, citation, references, notes, alerts,
            remedy) -> tuple[TunedPID, list[str]]:
    """Check the rule's controller ``C`` on the full plant and build the
    result: ``L`` times a Padé approximation of ``delay`` and, with ``T``, the
    delay of holding the output. ``scale`` is a guess at the crossover.
    ``remedy`` is what besides a shorter T would make the loop more robust."""
    G = _plant(L)
    if delay:
        G = G * ct.tf(*ct.pade(delay, _PADE_ORDER))
    held = G * hold_delay(T) if T else G
    plant = as_tf(held, scale)
    # Judge it with a model that is accurate at the crossover that resulted.
    wc = max((w for w, _ in check_loop(C, plant, scale).crossovers), default=scale)
    plant = as_tf(held, wc)
    check = check_loop(C, plant, wc)
    wc = max((w for w, _ in check.crossovers), default=wc)
    try_ = f"Try {remedy}, or pidtune" if remedy else "Try pidtune"
    if not check.stable:
        raise ValueError(f"{rule}'s {C.kind.upper()} makes the closed loop unstable on the full plant: Kp = {C.Kp:.4g}, "
                         f"Ki = {C.Ki:.4g}, Kd = {C.Kd:.4g}, Tf = {C.Tf:.4g}. Its model ({model}) leaves out too much "
                         f"of P. {try_}")
    alerts, notes = list(alerts), list(notes)
    reasonable = f"{REFERENCES['garpinger2015'].short} gives 1.2 to {_MAX_PEAK:g} as the reasonable range for Ms and Mt"
    if check.Ms > _MAX_PEAK:
        alerts.append(f"Ms is {check.Ms:.2f}, so the loop is sensitive to errors in the plant model; {reasonable}")
    elif check.Mt > _MAX_PEAK:
        notes.append(f"Mt is {check.Mt:.2f}; {reasonable}")
    noise = None
    if T:
        program = Program(G, T)
        text, serious = _less_robust(C, program, wc, check, remedy)
        if text:
            (alerts if serious else notes).append(text)
        noise = noise_ratio(C, program, wc)
    return TunedPID(
        C.Kp, C.Ki, C.Kd, C.Tf, C.kind, requested=requested, wc=wc, target_margin=None, placement=None,
        phase_needed=None, check=check, method=method, citation=citation, references=tuple(references),
        notes=tuple(alerts + notes), iae=load_error(C, plant), T=T, noise=noise, H2=h2_norm(C, plant, wc),
        rule=rule, model=model, filter=C.filter), alerts
