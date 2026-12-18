"""PI, PID and PIDF design by a stated rule, for the book's chapter 8.

``pidtune(L, 'PIDF', wc)`` chooses a controller ``C`` so that the loop ``C L``
crosses 0 dB at ``wc`` with phase margin ``pm``:

- the integral zero is at ``wc / integral_ratio`` (default ``wc / 10``),
- for PIDF, the derivative filter pole is at ``filter_ratio * wc``
  (default ``3 wc``),
- the derivative zero (PID and PIDF) or the integral zero (PI) supplies
  the rest of the phase that ``pm`` needs,
- the gain makes ``|C(j wc) L(j wc)| = 1``.

This is not MATLAB's ``pidtune()`` algorithm. For the book's 8.5 example
(crossover 50 rad/s), MATLAB's design has a 64.5 degree margin and its
filter pole at 2.7 wc; ``pidtune(L, 'PIDF', 50, 64.5, filter_ratio=2.7)`` gives
the same rise time and initial control effort.

The gains can come out negative (Kd, for a loop with a lot of lag); the
design is still the stated one.
"""

from __future__ import annotations

from dataclasses import dataclass

import control as ct
import numpy as np

__all__ = ["PID", "pidtune"]

_KINDS = ("pi", "pid", "pidf")


@dataclass(frozen=True)
class PID:
    """A controller ``Kp + Ki/s + Kd s/(Tf s + 1)`` (``Tf = 0`` for PID,
    ``Kd = Tf = 0`` for PI)."""

    Kp: float
    Ki: float
    Kd: float
    Tf: float
    kind: str

    def __post_init__(self):
        kind = str(self.kind).lower()
        if kind not in _KINDS:
            raise ValueError(f"kind must be one of 'PI', 'PID', 'PIDF', not {self.kind!r}")
        object.__setattr__(self, "kind", kind)

    @property
    def tf(self) -> ct.TransferFunction:
        """The controller as a transfer function."""
        s = ct.tf("s")
        C = self.Kp + self.Ki / s
        if self.kind == "pid":
            C = C + self.Kd * s
        elif self.kind == "pidf":
            C = C + self.Kd * s / (self.Tf * s + 1)
        return C

    def __str__(self) -> str:
        parts = [f"Kp = {self.Kp:.6g}", f"Ki = {self.Ki:.6g}"]
        if self.kind in ("pid", "pidf"):
            parts.append(f"Kd = {self.Kd:.6g}")
        if self.kind == "pidf":
            parts.append(f"Tf = {self.Tf:.6g}")
        return f"{self.kind.upper()}: " + ", ".join(parts)


def _wrap(angle: float) -> float:
    """An angle in radians, reduced to (-pi, pi]."""
    return float(np.pi - (np.pi - angle) % (2 * np.pi))


def pidtune(
    L,
    kind: str,
    wc: float,
    pm: float = 60.0,
    *,
    integral_ratio: float = 10.0,
    filter_ratio: float = 3.0,
) -> PID:
    """Design a controller of ``kind`` ``"PI"``, ``"PID"`` or ``"PIDF"``
    (any case) for the continuous SISO loop ``L`` (plant times sensor), with
    gain crossover ``wc`` (rad/s) and phase margin ``pm`` (degrees), as
    MATLAB's ``pidtune(L, 'PIDF', wc)`` is called. Raises ``ValueError``
    when the rule can't reach ``pm`` at ``wc``, when the closed loop would
    be unstable, or when ``L`` crosses 0 dB elsewhere with a smaller
    margin."""
    kind = str(kind).lower()
    if kind not in _KINDS:
        raise ValueError(f"kind must be one of 'PI', 'PID', 'PIDF', not {kind!r}")
    if not isinstance(L, ct.LTI) or not L.issiso():
        raise ValueError("L must be a single-input, single-output control system (control.tf, control.ss)")
    if not ct.isctime(L, strict=False):
        raise ValueError("pidtune designs continuous-time controllers; L is discrete")
    if not (np.isfinite(wc) and wc > 0) or not 0 < pm < 90:
        raise ValueError("need a finite wc > 0 and 0 < pm < 90 degrees")
    for name, ratio in (("integral_ratio", integral_ratio), ("filter_ratio", filter_ratio)):
        if not (np.isfinite(ratio) and ratio > 0):
            raise ValueError(f"{name} must be a finite number > 0")

    Lw = complex(np.squeeze(L(1j * wc)))
    if not np.isfinite(Lw) or Lw == 0:
        raise ValueError(f"L has a pole or a zero at j{wc:g}; choose another wc")
    # The phase the controller must add at wc, in radians. Only its value
    # mod 2 pi matters: the controller's phase is between -90 and 90 degrees.
    phi_c = np.deg2rad(-180.0 + pm) - np.angle(Lw)

    if kind == "pi":
        # C = K (s/zi + 1)/s: -90 + atan(wc/zi) = phi_c.
        theta = _wrap(phi_c + np.pi / 2)
        if not 0 < theta < np.pi / 2:
            raise ValueError(
                f"a PI controller can't give a {pm:g} degree margin at {wc:g} rad/s "
                f"(it would need {np.rad2deg(theta):.1f} degrees from its zero)"
            )
        zi, zd, pf = wc / np.tan(theta), None, None
    else:
        zi = wc / integral_ratio
        pf = filter_ratio * wc if kind == "pidf" else None
        rest = -np.pi / 2 + np.arctan(wc / zi) - (np.arctan(wc / pf) if pf else 0.0)
        theta = _wrap(phi_c - rest)
        if not 0 < theta < np.pi / 2:
            raise ValueError(
                f"a {kind.upper()} controller can't give a {pm:g} degree margin at "
                f"{wc:g} rad/s with these ratios (its derivative zero would need "
                f"{np.rad2deg(theta):.1f} degrees); try a smaller pm, a larger "
                f"filter_ratio or another wc"
            )
        zd = wc / np.tan(theta)

    jw = 1j * wc
    shape = (jw / zi + 1) / jw
    if zd is not None:
        shape *= jw / zd + 1
    if pf is not None:
        shape /= jw / pf + 1
    K = 1.0 / abs(shape * Lw)

    # C = K (s/zi + 1)(s/zd + 1) / (s (Tf s + 1)) in parallel form.
    Tf = 1.0 / pf if pf else 0.0
    Ki = K
    if zd is None:
        Kp, Kd = K / zi, 0.0
    else:
        Kp = K * (1 / zi + 1 / zd) - Ki * Tf
        Kd = K / (zi * zd) - Kp * Tf
    C = PID(float(Kp), float(Ki), float(Kd), float(Tf), kind)

    loop = C.tf * L
    if np.any(np.real(ct.poles(ct.feedback(loop, 1))) >= 0):
        raise ValueError(
            f"the {kind.upper()} design for wc = {wc:g} rad/s and pm = {pm:g} degrees "
            f"gives an unstable closed loop; try another wc"
        )
    _, pm_min, _, _, w_min, _ = ct.stability_margins(loop)
    if pm_min < pm - 1e-6:
        raise ValueError(
            f"the {kind.upper()} design crosses 0 dB at {wc:g} rad/s with a {pm:g} degree "
            f"margin, but also at {w_min:g} rad/s with only {pm_min:.1f} degrees; try another wc"
        )
    return C
