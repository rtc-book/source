"""A tuned controller that can explain itself."""

from __future__ import annotations

from dataclasses import dataclass

from .controllers import PID
from .margins import LoopCheck
from .references import Reference

__all__ = ["TunedPID"]


@dataclass(frozen=True, repr=False)
class TunedPID(PID):
    """The :class:`PID` that :func:`pidtune` returns, with how it came about.

    Attributes
    ----------
    requested : str
        The kind asked for. ``kind`` is the one returned.
    wc, target_margin : float
        The crossover (rad/s) and phase margin (degrees) asked for.
    placement : str
        The placement asked for. Only a PID or PIDF uses it.
    phase_needed : float
        The phase in degrees that the controller must add at ``wc``.
    check : LoopCheck
        The analysis of the loop: crossovers, gain limits, Ms and Mt.
    method, citation : str
        How the gains were found, and where that is published.
    references : tuple of Reference
        The publications in ``citation``.
    notes : tuple of str
        What a user of the design should know.
    """

    requested: str
    wc: float
    target_margin: float
    placement: str
    phase_needed: float
    check: LoopCheck
    method: str
    citation: str
    references: tuple[Reference, ...]
    notes: tuple[str, ...]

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
        theta = self.phase_needed
        need = f"must add {theta:.1f}°" if theta > 0 else f"may lag by {-theta:.1f}°"
        lines = [
            f"Asked for {_a(self.requested)}, got {_a(self.kind)}: the controller {need} at {self.wc:.4g} rad/s.",
            f"Crossover {self.wc:.4g} rad/s, phase margin {self.phase_margin:.1f}°, "
            f"Ms {self.Ms:.2f}, Mt {self.Mt:.2f}, {'stable' if self.stable else 'unstable'}",
        ]
        others = [(w, m) for w, m in self.crossovers if abs(w / self.wc - 1) > 1e-6]
        if others:
            lines.append("Other crossovers: " + ", ".join(f"{w:.4g} rad/s (margin {m:.1f}°)" for w, m in others))
        lines.append(_limits(self.gain_up, self.gain_down))
        lines += [f"Note: {note}" for note in self.notes]
        lines += [f"Method: {self.method}", f"Sources: {self.citation}"]
        return "\n".join(lines)


def _a(kind: str) -> str:
    """The kind with its article: "a PIDF", "an integrator"."""
    return "an integrator" if kind == "i" else f"a {kind.upper()}"


def _limits(up: float, down: float) -> str:
    limits = []
    if up < float("inf"):
        limits.append(f"rises by a factor of {up:.3g}")
    if down > 0:
        limits.append(f"falls by a factor of {1 / down:.3g}")
    if not limits:
        return "The loop is stable for any lower or higher gain."
    return f"The loop goes unstable if its gain {' or '.join(limits)}."
