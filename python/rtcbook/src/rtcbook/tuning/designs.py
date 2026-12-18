"""Design methods: gains from one point of the plant's frequency response.

Every method here answers the same question. At the crossover frequency
``wc`` the plant's frequency response is the complex number ``P``. Which
controller ``C`` makes the loop gain ``|C P| = 1`` there, with a given phase
margin? Åström & Hägglund (1984) put it as moving one point of the plant's
Nyquist curve to a chosen point of the unit circle, and that is enough to fix
two of the controller's parameters.

The controller must add the phase :func:`phase_needed` and have the gain
``1/|P|``. Each method covers a range of that phase, and returns ``None``
outside it:

====================  =======================  ===================================
method                phase needed (degrees)   source
====================  =======================  ===================================
:func:`integrator`    up to -90                Åström & Murray (2004)
:func:`pi`            -90 to 0                 Åström & Murray (2004)
:func:`equal_zeros`   -90 to 90, less the      Åström & Hägglund (1984), with the
                      filter's lag both ways   ratio of Ziegler & Nichols (1942)
:func:`fixed_ratios`  a 90 degree window       Åström & Hägglund (1984), with
                                               section 8.5's ratios
====================  =======================  ===================================

These equations say nothing about other frequencies, so a design isn't
finished until :func:`rtcbook.tuning.margins.check_loop` has looked at the
whole loop.
"""

from __future__ import annotations

import cmath
from math import atan, cos, degrees, hypot, radians, sin, tan

from .controllers import PID

__all__ = ["equal_zeros", "fixed_ratios", "integrator", "phase_needed", "pi"]


def phase_needed(P: complex, pm: float) -> float:
    """The phase in degrees, in (-180, 180], that a controller must add at
    the crossover to give the phase margin ``pm`` (degrees).

    The loop's phase there must be ``pm - 180`` degrees, so the controller
    supplies that less the phase of ``P``.
    """
    theta = pm - 180.0 - degrees(cmath.phase(P))
    return 180.0 - (180.0 - theta) % 360.0


def integrator(P: complex, wc: float, theta: float) -> PID | None:
    """An integrator ``Ki/s``, for ``theta <= -90`` degrees.

    The integrator's phase is -90 degrees, so the margin is the target or
    more. It is the limit of the PI design where the proportional gain
    reaches zero (Åström & Murray (2004), after eq. 8.13).
    """
    if theta > -90.0:
        return None
    return PID(0.0, wc / abs(P), 0.0, 0.0, "i")


def pi(P: complex, wc: float, theta: float) -> PID | None:
    """The PI controller ``Kp + Ki/s``, for ``-90 < theta < 0`` degrees.

    A PI has two gains, and the crossover and the margin fix both, so this is
    the only PI that meets them. From Åström & Murray (2004), eq. 8.12,
    written with the phase needed ``theta``::

        Kp = cos(theta)/|P|,    Ki = -wc sin(theta)/|P|

    Their eq. 8.13 is the same range of ``theta``, stated for the plant's
    phase.
    """
    if not -90.0 < theta < 0.0:
        return None
    angle = radians(theta)
    return PID(cos(angle) / abs(P), -wc * sin(angle) / abs(P), 0.0, 0.0, "pi")


def equal_zeros(P: complex, wc: float, theta: float, filter_ratio: float | None = None) -> PID | None:
    """A PID with two equal zeros; with ``filter_ratio``, a PIDF with its
    filter pole at ``filter_ratio * wc``.

    Åström & Hägglund (1984), Example 3, design ``k (1 + 1/(s Ti) + s Td)``.
    The angle condition at the crossover, their eq. 9, leaves one parameter
    free. They fix it with ``Ti = alpha Td`` (eq. 10), which gives::

        Td = (tan(psi) + sqrt(4/alpha + tan(psi)^2)) / (2 wc)      (eq. 11)
        k  = cos(psi) / |P|                                        (eq. 12)

    Here ``alpha = 4``, the ratio in the tuning rules of Ziegler & Nichols
    (1942). It makes the controller's two zeros equal, at ``1/(2 Td)``.

    Two things differ from the paper:

    - The paper's point lies on the negative real axis, so its ``psi`` is the
      phase margin. Here the point can have any phase, and ``psi`` is the
      phase the controller must add.
    - With a filter, the controller is the paper's times ``1/(Tf s + 1)``,
      ``Tf = 1/(filter_ratio wc)``. The PID part makes up for the filter's
      lag and attenuation at the crossover, so the margin stays exact.

    Without a filter ``theta`` can be from -90 to 90 degrees. The filter's
    lag (18.4 degrees for ``filter_ratio=3``) comes off both ends: off the
    top because the filter uses up lead, and off the bottom because zeros
    above the filter pole would make the derivative gain a lag.
    """
    Tf = 0.0 if filter_ratio is None else 1.0 / (filter_ratio * wc)
    lag = degrees(atan(wc * Tf))
    if not lag - 90.0 < theta < 90.0 - lag:
        return None
    psi = theta + lag
    # Eq. 11 with alpha = 4: (tan(psi) + 1/cos(psi))/2 = tan(45 + psi/2)/2,
    # which stays accurate as psi nears 90 degrees.
    Td = tan(radians(45.0 + psi / 2.0)) / (2.0 * wc)
    Ti = 4.0 * Td
    k = cos(radians(psi)) * hypot(1.0, wc * Tf) / abs(P)
    return _parallel(k, Ti, Td, Tf, filter_ratio is not None)


def fixed_ratios(P: complex, wc: float, theta: float, filter_ratio: float | None = None,
                 integral_ratio: float = 10.0) -> PID | None:
    """A PID with its integral zero at ``wc/integral_ratio``; with
    ``filter_ratio``, a PIDF with its filter pole at ``filter_ratio * wc``.

    Åström & Hägglund (1984) give this as the other way to use up the free
    parameter: "the parameter Ti may be chosen so that wc Ti has a given
    value" (p. 649). Here that is the integral time of the factored form, so
    the zero itself is at a fixed ratio. The second zero supplies the rest of
    the phase. The ratios 10 and 3 are the rule of rtcbook 0.2.0.

    One zero can only move the phase by 90 degrees, so this method covers a
    narrower range than :func:`equal_zeros`: -5.7 to 65.9 degrees with the
    default ratios. Both zeros must lie below the filter pole, or the
    derivative gain would be negative. For the second zero that sets the lower
    end of the range; for the integral zero it means
    ``integral_ratio * filter_ratio > 1``.
    """
    if filter_ratio is not None and integral_ratio * filter_ratio <= 1.0:
        raise ValueError("integral_ratio * filter_ratio must be above 1, to put the integral zero below the filter pole")
    Tf = 0.0 if filter_ratio is None else 1.0 / (filter_ratio * wc)
    lag = degrees(atan(wc * Tf))
    lead = theta + 90.0 - degrees(atan(integral_ratio)) + lag  # from the second zero
    if not lag < lead < 90.0:
        return None
    T1, T2 = integral_ratio / wc, tan(radians(lead)) / wc
    # k (1 + s T1)(1 + s T2)/(s Ti) with Ti = T1 + T2 is the form in _parallel.
    Ti, Td = T1 + T2, T1 * T2 / (T1 + T2)
    gain = hypot(1.0, wc * T1) * hypot(1.0, wc * T2) / (wc * Ti * hypot(1.0, wc * Tf))
    return _parallel(1.0 / (gain * abs(P)), Ti, Td, Tf, filter_ratio is not None)


def _parallel(k: float, Ti: float, Td: float, Tf: float, filtered: bool) -> PID:
    """The gains of ``k (1 + 1/(s Ti) + s Td)/(Tf s + 1)`` written as
    ``Kp + Ki/s + Kd s/(Tf s + 1)``."""
    Ki = k / Ti
    Kp = k - Ki * Tf
    Kd = k * Td - Kp * Tf
    return PID(Kp, Ki, Kd, Tf, "pidf" if filtered else "pid")
