"""PID controllers as gains, and as transfer functions."""

from __future__ import annotations

from dataclasses import dataclass, field

import control as ct
import numpy as np

__all__ = ["PID", "polynomials"]

_KINDS = {"i": "'I'", "pi": "'PI'", "pid": "'PID'", "pidf": "'PIDF'"}


def polynomials(Kp: float, Ki: float, Kd: float, Tf: float, filter: str | None) -> tuple[np.ndarray, np.ndarray]:
    """The controller's numerator and denominator, with nothing cancelled."""
    if filter == "measurement":
        return np.array([Kd, Kp, Ki]), np.array([Tf**2 / 2, Tf, 1.0, 0.0])
    return np.array([Kd + Kp * Tf, Kp + Ki * Tf, Ki]), np.array([Tf, 1.0, 0.0])


@dataclass(frozen=True)
class PID:
    """A controller ``Kp + Ki/s + Kd s/(Tf s + 1)``.

    ``kind`` is ``"i"``, ``"pi"``, ``"pid"`` or ``"pidf"`` (any case).
    ``Tf = 0`` for PID, ``Kd = Tf = 0`` for PI, and ``Kp = 0`` as well for I.

    With ``filter="measurement"``, a PIDF is
    ``(Kp + Ki/s + Kd s)/(Tf^2 s^2/2 + Tf s + 1)`` instead: a second-order
    filter acts on the whole measurement. ``Tf`` means something else there, so
    don't put the gains of one form into the formula of the other. ``filter``
    is ``None`` for the types without a filter.
    """

    Kp: float
    Ki: float
    Kd: float
    Tf: float
    kind: str
    filter: str | None = field(default="derivative", kw_only=True)

    def __post_init__(self):
        kind = str(self.kind).lower()
        if kind not in _KINDS:
            raise ValueError(f"kind must be one of {', '.join(_KINDS.values())}, not {self.kind!r}")
        object.__setattr__(self, "kind", kind)
        if self.filter not in ("derivative", "measurement", None):
            raise ValueError(f"filter must be 'derivative' or 'measurement', not {self.filter!r}")
        if kind != "pidf":
            if self.filter == "measurement":
                raise ValueError("only a PIDF has a filter on the measurement")
            object.__setattr__(self, "filter", None)
        elif self.filter is None:
            object.__setattr__(self, "filter", "derivative")

    @property
    def Mn(self) -> float:
        """The gain at high frequency, ``Kp + Kd/Tf``: how far the output jumps
        when the measurement jumps by 1. It is what multiplies fast
        measurement noise. A PID without a filter has no bound on it. With a
        filter on the measurement it is zero, and :attr:`jump` tells how far a
        sudden error moves the output."""
        if self.filter == "measurement":
            return 0.0
        if self.Kd and not self.Tf:
            return float("inf")
        return abs(self.Kp + (self.Kd / self.Tf if self.Kd else 0.0))

    @property
    def jump(self) -> float:
        """How far the output moves at most when the measurement jumps by 1,
        without the integral part. It is ``Mn``, unless the filter is on the
        measurement. Then the output rises to a peak and falls back to ``Kp``."""
        if self.filter != "measurement":
            return self.Mn
        # The output at the time x Tf is Kp + exp(-x) (a sin(x) - Kp cos(x)). Its slope is zero at x and at x + pi.
        a = 2 * self.Kd / self.Tf - self.Kp
        x = np.arctan2(self.Kd, self.Kd - self.Kp * self.Tf) % np.pi + np.array([0, np.pi])
        return float(max(abs(self.Kp), *np.abs(self.Kp + np.exp(-x) * (a * np.sin(x) - self.Kp * np.cos(x)))))

    @property
    def tf(self) -> ct.TransferFunction:
        """The controller as a transfer function."""
        if self.filter == "measurement":
            return ct.tf(*polynomials(self.Kp, self.Ki, self.Kd, self.Tf, self.filter))
        s = ct.tf("s")
        C = self.Ki / s if self.kind == "i" else self.Kp + self.Ki / s
        if self.kind == "pid":
            C = C + self.Kd * s
        elif self.kind == "pidf":
            C = C + self.Kd * s / (self.Tf * s + 1)
        return C

    def __repr__(self) -> str:
        where = f", filter={self.filter!r}" if self.filter == "measurement" else ""
        return (f"{type(self).__qualname__}(Kp={self.Kp!r}, Ki={self.Ki!r}, Kd={self.Kd!r}, Tf={self.Tf!r}, "
                f"kind={self.kind!r}{where})")

    def __str__(self) -> str:
        parts = [] if self.kind == "i" else [f"Kp = {self.Kp:.6g}"]
        parts.append(f"Ki = {self.Ki:.6g}")
        if self.kind in ("pid", "pidf"):
            parts.append(f"Kd = {self.Kd:.6g}")
        if self.kind == "pidf":
            parts.append(f"Tf = {self.Tf:.6g}")
        where = ", filter on the measurement" if self.filter == "measurement" else ""
        return f"{self.kind.upper()}{where}: " + ", ".join(parts)
