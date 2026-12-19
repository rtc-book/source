"""PID controllers as gains, and as transfer functions."""

from __future__ import annotations

from dataclasses import dataclass

import control as ct

__all__ = ["PID"]

_KINDS = {"i": "'I'", "pi": "'PI'", "pid": "'PID'", "pidf": "'PIDF'"}


@dataclass(frozen=True)
class PID:
    """A controller ``Kp + Ki/s + Kd s/(Tf s + 1)``.

    ``kind`` is ``"i"``, ``"pi"``, ``"pid"`` or ``"pidf"`` (any case).
    ``Tf = 0`` for PID, ``Kd = Tf = 0`` for PI, and ``Kp = 0`` as well for I.
    """

    Kp: float
    Ki: float
    Kd: float
    Tf: float
    kind: str

    def __post_init__(self):
        kind = str(self.kind).lower()
        if kind not in _KINDS:
            raise ValueError(f"kind must be one of {', '.join(_KINDS.values())}, not {self.kind!r}")
        object.__setattr__(self, "kind", kind)

    @property
    def Mn(self) -> float:
        """The gain at high frequency, ``Kp + Kd/Tf``: how far the output jumps
        when the measurement jumps by 1. It is what multiplies fast
        measurement noise. A PID without a filter has no bound on it."""
        if self.Kd and not self.Tf:
            return float("inf")
        return abs(self.Kp + (self.Kd / self.Tf if self.Kd else 0.0))

    @property
    def tf(self) -> ct.TransferFunction:
        """The controller as a transfer function."""
        s = ct.tf("s")
        C = self.Ki / s if self.kind == "i" else self.Kp + self.Ki / s
        if self.kind == "pid":
            C = C + self.Kd * s
        elif self.kind == "pidf":
            C = C + self.Kd * s / (self.Tf * s + 1)
        return C

    def __str__(self) -> str:
        parts = [] if self.kind == "i" else [f"Kp = {self.Kp:.6g}"]
        parts.append(f"Ki = {self.Ki:.6g}")
        if self.kind in ("pid", "pidf"):
            parts.append(f"Kd = {self.Kd:.6g}")
        if self.kind == "pidf":
            parts.append(f"Tf = {self.Tf:.6g}")
        return f"{self.kind.upper()}: " + ", ".join(parts)
