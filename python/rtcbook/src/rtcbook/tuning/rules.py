"""Tuning rules: SIMC and AMIGO.

A tuning rule turns a simple model of the plant into the gains by a few
formulas. Each rule here takes the full plant, reduces it to the rule's model
by the rule's own published procedure (:mod:`~rtcbook.tuning.models`),
applies the formulas, and then checks the result on the full plant, as
:func:`~rtcbook.tuning.pidtune` checks its designs. The result is a
:class:`~rtcbook.tuning.result.TunedPID` that also gives the model.

- :func:`simc`: Skogestad's SIMC rules (2003), with the improved iSIMC
  rules of Grimholt & Skogestad (2018) as an option. One knob, ``tau_c``.
- :func:`amigo`: Åström and Hägglund's AMIGO rules (2006, ch. 7). No knob:
  they aim at a fixed robustness.
"""

from __future__ import annotations

import warnings

import control as ct
import numpy as np
from scipy.optimize import brentq

from .controllers import PID
from .margins import as_tf, check_loop
from .models import Model, _check, _plant, half_rule, step_model
from .noise import Program, h2_norm, hold_delay, noise_ratio
from .optimal import load_error
from .references import REFERENCES
from .result import TunedPID, _a
from .tune import _MAX_PEAK, _less_robust

__all__ = ["amigo", "simc"]

_KINDS = ("pi", "pid", "pidf")
_PADE_ORDER = 8  # the order of the Padé approximation of ``delay`` in the checks
_SETTLED = 1e-12  # the filter's time constant is found to this relative accuracy
_DOUBLINGS = 20  # the search for the filter's time constant looks up to 2**20 times Td/N of the model without it
_FILTER_SHARE = 4.0  # a filter that makes the rule's delay this many times the plant's own gives a warning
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
    converted to the package's parallel form (eqs. 35-38). For a PID whose
    smaller lag tau2 is above 4 (tau_c + theta), the model is taken as a
    double integrator with k'' = k/(tau1 tau2), as Grimholt & Skogestad
    (2018, footnote 4) recommend. The loop is then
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
        PIDF, more than 1. If the filter's lag makes theta more than 4 times
        the plant's own, that comes with a warning: a larger N gives a faster
        loop.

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
        If ``P`` has unstable poles, three or more integrators, or complex
        poles or zeros, for which SIMC has no rule; if theta is 0 and no
        ``tau_c`` is given; or if the closed loop is unstable on the full
        plant. The message gives the gains, and suggests a larger ``tau_c``
        or :func:`pidtune`.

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
    N = _filter_ratio(N)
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

    def ruled(m):
        """The model the rule uses: for a PID with tau2 > 4 (tau_c + theta), a
        double integrator with k'' = k/(tau1 tau2), or k'/tau2 with an
        integrator (Grimholt & Skogestad 2018, footnote 4)."""
        if kind == "pi" or m.form not in ("second order", "integrating with a lag") \
                or not m.tau2 > 4 * (time(m) + m.theta):
            return m
        gain = m.gain / m.tau2 / (m.tau1 if m.form == "second order" else 1.0)
        return Model("double integrating", gain, m.delay, (), m.method, m.citation)

    plain = reduced = model
    note = None
    C = _simc_gains(ruled(model), kind if kind == "pi" else "pid", time(model), improved, 0.0)
    if kind == "pidf" and C.kind == "pid":
        def td(Tf):
            m = _filtered(plain, Tf)
            unfiltered = _simc_gains(ruled(m), "pid", time(m), improved, 0.0)
            return unfiltered.Kd / unfiltered.Kp

        Tf = _filter_lag(td, N)
        reduced = _filtered(plain, Tf)
        C = _simc_gains(ruled(reduced), "pidf", time(reduced), improved, Tf)
        if tau_c is None:
            alert, note = _filter_share(Tf, plain.theta, N, "theta", "the plant's own")
        else:  # the loop's speed is 1/(tau_c + theta), and tau_c is positive
            alert, note = _filter_share(Tf, tau_c + plain.theta, N, "tau_c + theta", "its value without the filter,")
        alerts += [alert] * bool(alert)
    model = ruled(reduced)
    switched = model.form != reduced.form
    tc = time(model)
    if C.kind != kind:
        alerts.append(_simpler(model, kind, C.kind, improved))

    notes = [note] if note else []
    if C.kind in ("pid", "pidf") and model.tau2 is not None and model.tau2 <= model.theta:
        notes.append(f"tau2 ({model.tau2:.4g} s) is not above theta ({model.theta:.4g} s), where "
                     f"{REFERENCES['skogestad2003'].short}, section 6.6, finds derivative action of little use; "
                     "a PI may do as well")
    name = "iSIMC" if improved else "SIMC"
    method = f"{name} for {_FORM_NAMES[model.form]}"
    if switched:
        k = "k/(tau1 tau2)" if reduced.form == "second order" else "k'/tau2"
        method += (f" with k'' = {k}, since tau2 = {reduced.tau2:.4g} s is above 4 (tau_c + theta) = "
                   f"{4 * (tc + model.theta):.4g} s")
    method += ", with tau_c = "
    method += f"theta = {tc:.4g} s" if tau_c is None else f"{tc:.4g} s (theta = {model.theta:.4g} s)"
    method += f": {_formulas(model.form, C.kind, improved)}"
    if C.kind in ("pid", "pidf"):
        method += "; series form converted to parallel (eqs. 35-38)"
    if C.kind == "pidf":
        method += f", filter Tf = Td/{N:g} with Tf/2 counted in the model"
    later = ["eqs. 15-17 and 26-28"] * improved + ["p. 45, footnote 4, for the double-integrating model"] * switched
    keys = ["skogestad2003"] + ["skogestad2012"] * ("Grimholt (2012)" in model.citation) + ["grimholt2018"] * bool(later)
    citation = f"{REFERENCES['skogestad2003'].short}, eqs. 10-12, 23-27 and 35-38"
    if "skogestad2012" in keys:
        citation += f"; {REFERENCES['skogestad2012'].short}, eq. 5.15"
    if later:
        citation += f"; {REFERENCES['grimholt2018'].short}, " + ", and ".join(later)
    design, alerts = _finish("SIMC", kind, C, model, P, T, delay, 1 / (tc + model.theta), method, citation,
                             tuple(REFERENCES[key] for key in keys), notes, alerts, "a larger tau_c",
                             fastest=tau_c is None)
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
        lag = f"(tau1{extra})" if extra else "tau1"
        return f"Kc = {lag}/(k (tau_c + theta)), tau_I = min(tau1{extra}, 4 (tau_c + theta))"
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


def _filter_ratio(N) -> float:
    """``N`` as a float, if it is more than 1 and finite."""
    value = None if N is None else float(N)
    if value is None or not value > 1:
        raise ValueError(f"N must be more than 1, not {N}: with Tf = Td/N, a filter that slow undoes the derivative it "
                         "filters. Åström & Hägglund (2006) give 2 to 20")
    if not np.isfinite(value):
        raise ValueError(f"N must be more than 1 and finite, not {N}: with N infinite there is no filter; ask for a PID")
    return value


def _filter_lag(td, N: float) -> float:
    """The filter's time constant ``Tf = td(Tf)/N``, where ``td(Tf)`` is the
    rule's Td for the model with the filter's lag counted.

    The search doubles Tf from ``td(0)/N`` until ``td(Tf)/N`` falls below
    it, so it finds the smallest such Tf on that grid, and Brent's method
    then pins it down. A fixed-point iteration does the same, but slowly
    where the filter's lag feeds back into Td with a gain near 1."""
    def excess(Tf):
        return td(Tf) / N - Tf

    low, high = 0.0, td(0.0) / N
    for _ in range(_DOUBLINGS):
        if excess(high) <= 0:
            return brentq(excess, low, high, xtol=_SETTLED * high, rtol=_SETTLED)
        low, high = high, 2 * high
    raise ValueError(f"no filter fits with N = {N:g}: the rule's Td grows with the delay as fast as the filter's lag "
                     "adds to it. Use a larger N, or ask for a PID")


def _filter_share(Tf: float, own: float, N: float, name: str, whose: str) -> tuple[str | None, str | None]:
    """A warning, or a note, if the filter's lag ``Tf/2`` is large beside
    ``own``, the time ``name`` that sets the loop's speed in the rule's model
    without the filter: ``whose`` says what it is."""
    times = (own + Tf / 2) / own
    if times > _FILTER_SHARE:
        return (f"with N = {N:g} the filter's lag Tf/2 = {Tf / 2:.3g} s makes the rule's {name} {times:.3g} times "
                f"{whose} {own:.3g} s, so the loop is much slower than the rule would make it. A larger N gives a "
                "faster loop"), None
    if Tf / 2 > own:
        return None, (f"The filter's lag Tf/2 = {Tf / 2:.3g} s is more than the rule's {name}, {whose} {own:.3g} s, "
                      "so the filter slows the loop. A larger N gives a faster loop, with more noise from the "
                      "measurement")
    return None, None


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
            remedy, fastest=True) -> tuple[TunedPID, list[str]]:
    """Check the rule's controller ``C`` on the full plant and build the
    result: ``L`` times a Padé approximation of ``delay`` and, with ``T``, the
    delay of holding the output. ``scale`` is a guess at the crossover.
    ``remedy`` is what besides a shorter T would make the loop more robust.
    ``fastest`` says the model's delay, not a choice of the user's, sets the
    crossover."""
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
    if fastest and not delay and not T and not _inverse_response(L):
        notes.append(f"Neither delay nor T was given, so the model's delay, {model.delay:.3g} s, stands for P's "
                     f"smallest lags alone, and the crossover, {wc:.3g} rad/s, is as fast as they allow. If a program "
                     "runs C, give T: half a sample period adds to the delay")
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


def _inverse_response(P) -> bool:
    """Whether ``P`` has a zero in the right half plane, whose delay is P's
    own."""
    G = _plant(P)
    num = np.trim_zeros(np.atleast_1d(np.squeeze(G.num[0][0])).astype(float), "f")
    return bool(len(num) > 1 and np.any(np.roots(num).real > 0))


def amigo(P, kind, *, delay=0.0, T=None, N=10.0) -> TunedPID:
    """Tune a PI, PID or PIDF by Åström and Hägglund's AMIGO rules.

    AMIGO's rules were fitted to the designs that maximize the integral gain
    under a robustness limit (MIGO), over a batch of typical plants, at a
    combined sensitivity of M = 1.4 (Åström & Hägglund 2006, ch. 7). They
    have no knob. On the batch of 134 plants in validation/rules.py, the
    PIs land at Ms 1.2 to 1.5 and the PIDs at 1.3 to 1.8.

    ``P`` is first reduced by the 63% rule on its exact step response
    (:func:`~rtcbook.tuning.models.step_model`) to a gain K, a delay L and a
    lag T, or for one integrator a gain Kv and a delay L. Then:

    - a PI comes from eq. 7.5, or eq. 7.6 if ``P`` has an integrator;
    - a PID or PIDF comes from eq. 7.7, or eq. 7.8 with an integrator, if the
      normalized delay ``tau = L/(L + T)`` is 0.3 or more. Below 0.3 eq. 7.7
      is conservative (p. 235), so the rule for a second-order model with a
      delay is used instead, eqs. 7.13-7.15, on a model from Skogestad's half
      rule (:func:`~rtcbook.tuning.models.half_rule`).

    The loop is then checked on the full plant: ``P`` with its delay, and
    with ``T`` the program.

    Parameters
    ----------
    P : TransferFunction or StateSpace
        The plant, continuous-time, with one input and one output, without
        its delay. Its poles must be stable, with at most one at s = 0, and
        its step response essentially monotone (eq. 7.1).
    kind : {"PI", "PID", "PIDF"}
        The controller. A PIDF has AMIGO's second-order filter on the
        measurement (eq. 7.18): ``filter="measurement"``, with
        ``Tf = Td/N``. Half of the filter's time constant is counted in the
        model (p. 252), and the rule is solved again until ``Tf`` settles.
    delay : float, optional
        The delay of ``P``, in seconds: the plant is ``P(s) e^(-delay s)``.
    T : float, optional
        The sample period of a program, in seconds. Half of it adds to L, and
        the checks analyze the program.
    N : float, optional
        The ratio of the derivative time to the filter's time constant for a
        PIDF, more than 1. The book gives 2 to 20. With a lag-dominant
        plant, Td is many times L, so the filter's lag can make up most of
        L; that comes as a note, and as a warning if L becomes more than 4
        times the plant's own.

    Returns
    -------
    TunedPID
        The controller, with the check of the loop, the model in ``model``
        and ``rule = "AMIGO"``. The setpoint weight b that AMIGO recommends
        is in the notes. It isn't applied, because the package's controllers
        act on the error, and it changes neither the load response nor the
        robustness.

    Raises
    ------
    ValueError
        If ``P`` is unstable, has two or more integrators, or has a step
        response that isn't essentially monotone; if L is 0; or if the
        closed loop is unstable on the full plant. The message suggests
        :func:`pidtune` where it can help.

    Examples
    --------
    Example 7.2 of Åström & Hägglund (2006):

    >>> import control as ct
    >>> from rtcbook import amigo
    >>> s = ct.tf("s")
    >>> C = amigo(1 / (s + 1)**4, "PI")
    >>> print(C.model)
    K 1, L 1.43, T 2.93, tau 0.33
    >>> print(f"Kp {C.Kp:.3f}, Ki {C.Ki:.3f}, Ms {C.Ms:.2f}")
    Kp 0.416, Ki 0.156, Ms 1.32

    References
    ----------
    Åström, K. J. & Hägglund, T. (2006). Advanced PID Control. ISA.

    Hägglund, T. & Åström, K. J. (2002). Revisiting the Ziegler-Nichols
    tuning rules for PI control. Asian Journal of Control 4(4), 364-380.

    Åström, K. J. & Hägglund, T. (2004). Revisiting the Ziegler-Nichols step
    response method for PID control. Journal of Process Control 14(6),
    635-650.
    """
    kind = _kind(kind)
    _, delay, T = _check(tau_c=None, delay=delay, T=T)
    N = _filter_ratio(N)
    if kind == "pid" and T:
        raise ValueError("a PID without a filter can't run as a program: Tustin's method gives it a pole at z = -1, "
                         "so its output would never settle. Ask for a PIDF")
    try:
        step = step_model(P, delay, T)
    except ValueError as error:
        raise ValueError(f"{error}. pidtune can design for such plants" if "pidtune" not in str(error) else str(error)) from None
    if step.alpha < _MONOTONE:
        raise ValueError(f"P's step response isn't monotone enough for AMIGO: its monotonicity index (eq. 7.1) is "
                         f"{step.alpha:.2f}, and the rules hold for 0.8 or more. pidtune can design for such plants")
    if step.gain < 0:
        raise ValueError(f"AMIGO's rules are for a plant with a positive gain, and P's is {step.gain:.4g}. {_NEGATE}")
    if step.L == 0:
        raise ValueError("AMIGO's rules need a delay, and P's step response rises at once, so L is 0. Give T or delay")
    A = REFERENCES["astrom2006"].short
    alerts, notes = [], []
    pade = _looks_like_pade(P)
    if pade:
        alerts.append(pade)
    tau = step.tau
    model, sotd, equation = step, False, ""
    if kind == "pi":
        K, Ti = _amigo_pi(step)
        C = PID(K, K / Ti, 0.0, 0.0, "pi")
        equation = "7.6" if step.integrators else "7.5"
        if tau < 0.1 and not step.integrators:
            alerts.append(f"tau is {tau:.2g}, below 0.1, where Ti is too long for AMIGO's PI rule, so the load error "
                          "goes away slowly; a PID or pidtune does better")
    else:
        if tau < 0.3:
            why = None
            try:
                reduced = _second_order(half_rule(P, 2, delay=delay, T=T))
            except ValueError as error:
                if "complex" not in str(error):
                    raise
                why = "the half rule can't reduce this plant for the better rule for a second-order model"
            else:
                if reduced.delay > 0:
                    model, sotd = reduced, True
                else:
                    why = ("the better rule for a second-order model needs a delay, and the half rule's model has none. "
                           "Give T or delay if the plant has one")
            if why:
                alerts.append(f"AMIGO's step rule is conservative for tau < 0.3 ({A}, p. 235), and {why}")
        rule = _amigo_sotd if sotd else _gains(_amigo_pid)
        equation = ("7.15" if model.integrators else "7.13-7.14") if sotd else ("7.8" if step.integrators else "7.7")
        C = PID(*rule(model), 0.0, "pid")
        if C.Kd == 0:
            C = PID(C.Kp, C.Ki, 0.0, 0.0, "pi")
            alerts.append(f"AMIGO's PID for a pure delay has Td = 0, so this is {_a('pi')}")
        elif kind == "pidf":
            base = model

            def td(Tf):
                Kp, _, Kd = rule(_filtered(base, Tf))
                return Kd / Kp

            Tf = _filter_lag(td, N)
            model = _filtered(base, Tf)
            C = PID(*rule(model), Tf, "pidf", filter="measurement")
            alert, note = _filter_share(Tf, base.delay, N, "L", "the plant's own")
            alerts += [alert] * bool(alert)
            notes += [note] * bool(note)
        if 0.3 < tau < 0.5 and not sotd:
            alerts.append(f"tau is {tau:.2g}: for 0.3 < tau < 0.5, M can be up to 15% above its target ({A}, p. 235); "
                          "a larger Td or a K about 15% lower fixes that")
    notes.append(_setpoint_weight(C.kind, tau, A))

    form = "an integrating model" if step.integrators else "a first-order model"
    asked = "pi" if kind == "pi" else "pid"  # a PID that came out with Td = 0 still used the PID rule
    method = f"AMIGO's {asked.upper()} rule for "
    if sotd:
        method += (f"{_FORM_NAMES[model.form]} (tau = {tau:.2g} from the 63% rule, below 0.3): "
                   f"{_SOTD_TEXT[bool(model.integrators)]}")
    else:
        method += f"{form} with a delay: {_STEP_TEXT[(asked == 'pi', bool(step.integrators))]}"
    if C.kind == "pidf":
        method += f"; filter on the measurement (eq. 7.18), Tf = Td/{N:g} with Tf/2 counted in the model"
    citation = f"{A}, eq{'s' if '-' in equation else ''}. {equation}"
    citation += ", with eq. 7.18 and p. 252 for the filter," if C.kind == "pidf" else ","
    citation += " eq. 7.1 for alpha and section 2.7 for the 63% rule"
    citation += (f"; the rules were first published in {REFERENCES['hagglund2002'].short} and "
                 f"{REFERENCES['astrom2004step'].short}")
    keys = ["astrom2006", "hagglund2002", "astrom2004step"]
    if equation == "7.8":
        citation += f"; {REFERENCES['garpinger2015'].short}, eq. 4.12"
        keys.append("garpinger2015")
    if sotd:
        citation += f"; {REFERENCES['skogestad2003'].short}, eqs. 10-12, for the half rule"
        keys.append("skogestad2003")
    scale = 1 / (model.delay + (model.tau2 or 0.0) if sotd else step.L)
    design, alerts = _finish("AMIGO", kind, C, model, P, T, delay, scale, method, citation,
                             tuple(REFERENCES[key] for key in keys), notes, alerts, None)
    for alert in alerts:
        warnings.warn(f"amigo: {alert}", UserWarning, stacklevel=2)
    return design


def _amigo_pi(model: Model) -> tuple[float, float]:
    """AMIGO's PI, (K, Ti), for a first-order model by eq. 7.5, or an
    integrating model by eq. 7.6 (Åström & Hägglund 2006)."""
    L = model.L
    if model.integrators:
        return 0.35 / (model.Kv * L), 13.4 * L
    K, T = model.K, model.T
    return (0.15 / K + (0.35 - L * T / (L + T)**2) * T / (K * L),
            0.35 * L + 13 * L * T**2 / (T**2 + 12 * L * T + 7 * L**2))


def _amigo_pid(model: Model) -> tuple[float, float, float]:
    """AMIGO's PID, (K, Ti, Td), for a first-order model by eq. 7.7, or an
    integrating model by eq. 7.8 with K = 0.45/(Kv L) (Åström & Hägglund
    2006; the book prints 0.45/Kv; Garpinger 2015, eq. 4.12)."""
    L = model.L
    if model.integrators:
        return 0.45 / (model.Kv * L), 8 * L, 0.5 * L
    K, T = model.K, model.T
    return (0.2 + 0.45 * T / L) / K, L * (0.4 * L + 0.8 * T) / (L + 0.1 * T), 0.5 * L * T / (0.3 * L + T)


def _gains(rule):
    """A rule that gives (K, Ti, Td), as one that gives (Kp, Ki, Kd)."""
    def parallel(model):
        K, Ti, Td = rule(model)
        return K, K / Ti, K * Td
    return parallel


_ALPHA = (0.19, 0.37, 0.18, 0.02)
_BETA = (0.48, 0.03, -0.0007, 0.0012)
_GAMMA = (0.29, 0.16, 0.20, 0.28)


def _amigo_sotd(model: Model) -> tuple[float, float, float]:
    """AMIGO's PID, (Kp, Ki, Kd), for a second-order model with a delay by
    eqs. 7.13-7.14, or for an integrating model with a lag by eq. 7.15
    (Åström & Hägglund 2006). T1, T2 and L1 are the model's tau1, tau2 and
    theta; a model with one lag has T2 = 0."""
    a, b, g = _ALPHA, _BETA, _GAMMA
    k, L1 = model.gain, model.delay
    T2 = model.tau2 or 0.0
    if model.integrators:
        return ((a[1] / L1 + a[3] * T2 / L1**2) / k, (b[1] / L1**2 + b[3] * T2 / L1**3) / k,
                (g[1] + g[3] * T2 / L1) / k)
    T1 = model.tau1
    K = (a[0] + a[1] * T1 / L1 + a[2] * T2 / L1 + a[3] * T1 * T2 / L1**2) / k
    ki = (b[0] / L1 + b[1] * T1 / L1**2 + b[2] * T2 / L1**2 + b[3] * T1 * T2 / L1**3) / k
    kd = (g[0] * L1 + g[1] * T1 + g[2] * T2 + g[3] * T1 * T2 / L1) * (T1 + T2) / (T1 + T2 + L1) / k
    return K, ki, kd


def _second_order(model: Model) -> Model:
    """A half-rule model for the SOTD rule: with one lag or none, the second
    lag is 0, so that the filter's lag goes to T2 (p. 252)."""
    if model.form == "first order":
        return Model("second order", model.gain, model.delay, (*model.lags, 0.0), model.method, model.citation)
    if model.form == "integrating":
        return Model("integrating with a lag", model.gain, model.delay, (0.0,), model.method, model.citation)
    if model.form in ("delay", "double integrating"):
        raise ValueError(f"the half rule gives {_FORM_NAMES[model.form]}, for which AMIGO has no rule")
    return model


def _setpoint_weight(kind: str, tau: float, A: str) -> str:
    """AMIGO's setpoint weight b, as a note."""
    unused = "rtcbook's controllers act on the error, so it isn't applied"
    if kind == "pi":
        if tau > 0.3:
            return f"AMIGO recommends a setpoint weight b = 1 for this PI ({A}, p. 230); {unused}"
        return (f"AMIGO's setpoint weight b for a PI with tau <= 0.3 is given only as a scatter plot ({A}, Fig. 7.2); "
                f"{unused}")
    return f"AMIGO recommends a setpoint weight b = {0 if tau <= 0.5 else 1} for this PID ({A}, eq. 7.9); {unused}"


_STEP_TEXT = {
    (True, False): "K = 0.15/Kp + (0.35 - L T/(L + T)^2) T/(Kp L), Ti = 0.35 L + 13 L T^2/(T^2 + 12 L T + 7 L^2)",
    (True, True): "K = 0.35/(Kv L), Ti = 13.4 L",
    (False, False): "K = (0.2 + 0.45 T/L)/Kp, Ti = L (0.4 L + 0.8 T)/(L + 0.1 T), Td = 0.5 L T/(0.3 L + T)",
    (False, True): "K = 0.45/(Kv L), Ti = 8 L, Td = 0.5 L",
}
_SOTD_TEXT = {
    False: "Kp K = 0.19 + 0.37 T1/L1 + 0.18 T2/L1 + 0.02 T1 T2/L1^2, and ki and kd by eq. 7.14",
    True: "Kv K = 0.37/L1 + 0.02 T2/L1^2, Kv ki = 0.03/L1^2 + 0.0012 T2/L1^3, Kv kd = 0.16 + 0.28 T2/L1",
}
_MONOTONE = 0.8  # Åström & Hägglund (2006), eq. 7.1: the rules hold for a monotonicity index of at least this
