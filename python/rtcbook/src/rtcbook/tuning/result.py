"""A tuned controller that can explain itself."""

from __future__ import annotations

from dataclasses import dataclass

from .controllers import PID
from .margins import LoopCheck
from .models import Model
from .noise import program_jump
from .references import Reference

__all__ = ["TunedPID"]


@dataclass(frozen=True, repr=False)
class TunedPID(PID):
    """The :class:`PID` that :func:`pidtune` returns, with how it came about.

    Attributes
    ----------
    requested : str
        The kind asked for. ``kind`` is the one returned.
    wc : float
        The crossover asked for, in rad/s. If none was, the highest one that
        resulted.
    target_margin : float or None
        The phase margin asked for, in degrees. With the placement
        ``"least-error"`` it is a minimum.
    placement : str or None
        The placement, if a crossover was asked for. The equations for a PI
        don't use it.
    phase_needed : float or None
        The phase in degrees that the controller must add at ``wc``, if the
        gains come from equations.
    check : LoopCheck
        The analysis of the loop: crossovers, gain limits, Ms and Mt.
    method, citation : str
        How the gains were found, and where that is published.
    references : tuple of Reference
        The publications in ``citation``.
    notes : tuple of str
        What a user of the design should know.
    iae : float
        The load error: the integrated absolute error after a unit step at
        the input of ``L``. Less is better.
    Ms_limit : float or None
        The limit on the peaks of S and T, if the design has the least load
        error within one.
    Mn_limit : float or None
        The limit on ``Mn``, the controller's gain at high frequency, if one
        was asked for.
    T : float or None
        The sample period of the program, in seconds, if it was given. Then
        ``jump`` is what the program does.
    noise : float or None
        With ``T``: the rms of the random noise in the program's output, over
        the rms of the noise in the measurement.
    noise_limit : float or None
        The limit on ``noise``, if one was asked for.
    H2 : float
        The H2 norm of ``C/(1 + C L)``. It is infinite for a PI, a PID and a
        PIDF with the filter on its derivative.
    H2_limit : float or None
        The limit on ``H2``, if one was asked for.
    rule : str or None
        The tuning rule, such as ``"SIMC"`` or ``"AMIGO"``, for a design by
        :func:`~rtcbook.tuning.rules.simc` or :func:`~rtcbook.tuning.rules.amigo`.
    model : Model or None
        The simple model that the rule used.
    """

    requested: str
    wc: float
    target_margin: float | None
    placement: str | None
    phase_needed: float | None
    check: LoopCheck
    method: str
    citation: str
    references: tuple[Reference, ...]
    notes: tuple[str, ...]
    iae: float
    Ms_limit: float | None = None
    Mn_limit: float | None = None
    T: float | None = None
    noise: float | None = None
    noise_limit: float | None = None
    H2: float = float("inf")
    H2_limit: float | None = None
    rule: str | None = None
    model: Model | None = None

    @property
    def jump(self) -> float:
        """How far the output moves when the measurement jumps by 1. With ``T``,
        it is what the program does
        (:func:`~rtcbook.tuning.noise.program_jump`). Without it, the integral
        part isn't counted."""
        return super().jump if self.T is None else program_jump(self, self.T)

    @property
    def phase_margin(self) -> float:
        """The phase margin achieved, in degrees: the smallest, if the loop
        has several crossovers."""
        return self.check.phase_margin

    @property
    def crossovers(self) -> tuple[tuple[float, float], ...]:
        """Every crossover frequency (rad/s) with its phase margin (degrees)."""
        return self.check.crossovers

    @property
    def Ms(self) -> float:
        """The peak of the sensitivity function, ``|1/(1 + C L)|``."""
        return self.check.Ms

    @property
    def Mt(self) -> float:
        """The peak of the complementary sensitivity, ``|C L/(1 + C L)|``."""
        return self.check.Mt

    @property
    def gain_up(self) -> float:
        """The factor by which the loop gain can rise before instability."""
        return self.check.gain_up

    @property
    def gain_down(self) -> float:
        """The factor to which the loop gain can fall before instability."""
        return self.check.gain_down

    @property
    def stable(self) -> bool:
        """Whether the closed loop is stable."""
        return self.check.stable

    def report(self) -> str:
        """The design in a few lines: what was asked for, what came out, what
        to watch for, and where the method is published."""
        achieved = (f"rossover {self.wc:.4g} rad/s, phase margin {self.phase_margin:.1f}°, "
                    f"Ms {self.Ms:.2f}, Mt {self.Mt:.2f}, {'stable' if self.stable else 'unstable'}")
        if self.rule:
            where = " with the filter on the measurement" if self.filter == "measurement" else ""
            lines = [f"Asked for {_a(self.requested)} by {self.rule}, got {_a(self.kind)}{where}.",
                     f"Model: {self.model} ({self.model.method}; the rule assumes this model)",
                     f"Load error (IAE) {self.iae:.4g}, c{achieved}"]
        elif self.phase_needed is None:
            noise = "".join(f" and {text.format(limit)}" for text, limit in (
                ("an Mn of at most {:g}", self.Mn_limit), ("random noise of at most {:g} times the measurement's", self.noise_limit),
                ("an H2 norm of C S of at most {:g}", self.H2_limit)) if limit is not None)
            where = " with the filter on the measurement" if self.filter == "measurement" else ""
            at = f"a crossover at {self.wc:.4g} rad/s{',' if self.target_margin else ' and'} " if self.placement else ""
            margin = f" and a phase margin of at least {self.target_margin:g}°" if self.target_margin else ""
            lines = [f"Asked for {_a(self.requested)} with {at}peaks of S and T of at most {self.Ms_limit:g}{margin}{noise}, "
                     f"got {_a(self.kind)}{where}.",
                     f"Load error (IAE) {self.iae:.4g}, c{achieved}"]
        else:
            theta = self.phase_needed
            need = f"must add {theta:.1f}°" if theta > 0 else f"may lag by {-theta:.1f}°"
            lines = [f"Asked for {_a(self.requested)}, got {_a(self.kind)}: the controller {need} "
                     f"at {self.wc:.4g} rad/s.",
                     f"C{achieved}"]
        others = [(w, m) for w, m in self.crossovers if abs(w / self.wc - 1) > 1e-6]
        if others:
            lines.append("Other crossovers: " + ", ".join(f"{w:.4g} rad/s (margin {m:.1f}°)" for w, m in others))
        lines += [_limits(self.gain_up, self.gain_down), f"Fast noise: {_noise(self.jump, self.Mn)}"]
        if self.noise is not None:
            lines.append(f"Random noise: its rms in the output is {self.noise:.3g} times that in the measurement, at T = {self.T:g} s")
        if self.H2_limit is not None:
            lines.append(f"H2 norm of C S: {self.H2:.4g}")
        lines += [f"Note: {note}" for note in self.notes]
        lines += [f"Method: {self.method}", f"Sources: {self.citation}"]
        return "\n".join(lines)


def _a(kind: str) -> str:
    """The kind with its article: "a PIDF", "an integrator"."""
    return "an integrator" if kind == "i" else f"a {kind.upper()}"


def _noise(jump: float, Mn: float) -> str:
    """What a sudden measurement error does to the controller's output."""
    if jump == 0:  # an integrator, if the sample period isn't known
        return "an integrator doesn't pass it on (Mn is 0)"
    if jump == float("inf"):
        return "without a filter, nothing limits how far it moves the output"
    about = "" if not Mn else " (Mn)" if jump == Mn else f" (Mn is {Mn:.3g})"
    return f"a sudden measurement error of 1 moves the output by {jump:.3g}{about}"


def _limits(up: float, down: float) -> str:
    limits = []
    if up < float("inf"):
        limits.append(f"rises by a factor of {up:.3g}")
    if down > 0:
        limits.append(f"falls by a factor of {1 / down:.3g}")
    if not limits:
        return "The loop is stable for any lower or higher gain."
    return f"The loop goes unstable if its gain {' or '.join(limits)}."
