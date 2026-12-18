# How `rtcbook.pidtune()` designs a controller

`rtcbook.pidtune(L, kind, wc, pm)` designs a PI, PID or PIDF controller C for a loop L (plant times sensor). The loop C·L crosses 0 dB at `wc` with the phase margin `pm`. This note gives each formula, where it is published, and which function in `rtcbook.tuning` uses it. The numbers in brackets refer to the list at the end.

## The phase the controller must add

Write P = L(j·wc) for the plant's frequency response at the crossover. For a phase margin pm, the loop's phase there must be pm − 180°, so the controller must add

θ = pm − 180° − ∠P

and it must have the gain 1/|P|. Åström and Hägglund [1] describe this as moving one point of the plant's Nyquist curve to a chosen point of the unit circle. (`phase_needed()`)

θ decides which controllers are possible. An integrator has a phase of −90°. A PI can have any phase from −90° to 0. A phase above 0 (lead) needs derivative action.

## The designs

### PI

A PI has two gains, and the gain and phase conditions fix both. There is only one PI for a given `wc` and `pm` [3, eq. 8.12]:

```
Kp = cos θ / |P|        Ki = −wc sin θ / |P|        for −90° < θ < 0
```

The range of θ is eq. 8.13 of [3], written for the controller's phase instead of the plant's. (`pi()`)

### Integrator

For θ ≤ −90° even an integrator has more margin than was asked for: `Ki = wc/|P|`. It is the limit of the PI where Kp reaches zero [3, after eq. 8.13]. (`integrator()`)

### PID and PIDF with two equal zeros (the default)

Example 3 of [1] designs the controller k(1 + 1/(s·Ti) + s·Td). The phase condition is

```
wc Td − 1/(wc Ti) = tan ψ                                   [1, eq. 9]
```

where ψ is the phase the controller adds. This leaves one parameter free. The paper uses it up by choosing Ti = α·Td, which gives

```
Td = (tan ψ + √(4/α + tan² ψ)) / (2 wc)                      [1, eq. 11]
k  = cos ψ / |P|                                             [1, eq. 12]
```

`pidtune()` uses α = 4. That is the ratio in both of Ziegler and Nichols's PID rules [2; 4, Table 11.1], and it makes the controller's two zeros equal, at 1/(2·Td).

The code differs from the paper in two ways:

- The paper takes a point on the negative real axis, so its ψ is the phase margin. Here the point can have any phase, so ψ is the phase the controller must add.
- A PIDF is this controller times 1/(Tf·s + 1), with the filter pole at 3·wc. The filter lags by φ = atan(1/3) = 18.4° at the crossover. The design uses ψ = θ + φ and raises k by √(1 + 1/9), so the margin is still exact.

A PID covers −90° < θ < 90°, and a PIDF covers −71.6° < θ < 71.6°. (`equal_zeros()`)

### PID and PIDF with fixed ratios

The same example of [1] names another choice: "the parameter Ti may be chosen so that ωcTi has a given value" (p. 649). With `placement="fixed-ratios"`, the integral zero is at wc/10, and the second zero supplies the rest of the phase. This was the rule of rtcbook 0.2.0. It covers −5.7° < θ < 65.9° for a PIDF. If you change the ratios, `integral_ratio * filter_ratio` must be above 1, or the derivative gain would be negative. (`fixed_ratios()`)

## Which type you get

`pidtune()` tries the type you ask for, then simpler ones: PIDF or PID, then PI, then an integrator. It returns the first one that can have the phase θ and passes the checks below. If that isn't the type you asked for, Python shows a warning. If none passes, the error says what was wrong with each.

## The checks

The design equations hold at one frequency, so every design is checked over all of them. (`check_loop()`) A design is used only if

- the closed loop is stable;
- no crossover has a phase margin below `pm`;
- the loop gain is below 1 at infinite frequency. Otherwise any extra delay would make the loop unstable.

The result also reports these numbers, which don't decide whether a design is used:

- **Ms**, the peak of |S| = |1/(1 + C·L)|. It is one over the smallest distance from the Nyquist curve to −1 [4, sec. 12.2]. Garpinger [5, pp. 33 and 64] gives 1.2 to 2.0 as the reasonable range for both Ms and Mt. Ms = 2 guarantees that the gain can double and that the phase margin is at least 29°. Above 2, Python shows a warning.
- **Mt**, the peak of |T| = |C·L/(1 + C·L)|. If Mt is above 2 and Ms isn't, the report has a note.
- **The gain limits**: how far the loop gain can rise or fall before the closed loop goes unstable.

A design that needs more than 50° of lead gets a note in its report. Åström [6] gives "about 50°" as the phase advance that derivative action can provide.

## What the tests compare with the literature

| Published result | Check |
|---|---|
| [3], p. 213: for 1/(s + 1)⁴ and a 60° margin, k = 0.71 and ki = 0.29 at 0.3 rad/s, and k = 0.96, ki = 0.30 and a stability margin 1/Ms of 0.55 at 0.36 rad/s | the PI gains, within 0.01, and the stability margin |
| [3], eq. 8.13: a PI is possible for tan(π/24) < wc < tan(π/6) on the same plant | the ends of the range |
| [1], eqs. 10 to 12, for a point on the negative real axis | the PID gains |
| [7], eqs. 11 and 13: the extended symmetrical optimum, for β = 4, 9 and 16 | the PI gains |
| [4], exercise 12.18: \|S\| = \|T\| = 1/(2 sin(pm/2)) at the crossover | every design on 300 random plants |
| [5]: the gain and phase margins that Ms guarantees | every design on 300 random plants |

Three misprints in the draft [3] matter to anyone checking the code against it:

- The second form of ki in eq. 8.12 should be −ωgc sin(φ − φm)/r. The draft prints sin(φ + φm)/r. The first form is right.
- The largest stability margin, at ωgc = 0.18, is 0.67. The draft gives 0.48.
- The stability margin at ωgc = 0.3 is 0.60. The draft gives 0.67.

## How the two placements compare

We asked for a PIDF with a 60° margin on 16 plants at 17 crossovers each. The plants include lags, integrators, an unstable plant, resonances, right-half-plane zeros and delays. The load error is the integral of the absolute error after a step in load.

| Equal zeros compared with | Cases | Load error no worse (within 0.5%) | Median load error | Median gain at high frequency |
|---|---|---|---|---|
| a PI, where both are possible | 86 | 85 | 9% lower | 48% higher |
| fixed ratios, where lead is needed | 61 | 61 | 37% lower | 3% higher |

The one case where the PI did better has Ms = 29.7, far above the limit of 2 where the warning starts. So equal zeros usually reject loads better than a PI, but they amplify measurement noise more. When a PI would also meet the margin, the report says so.

## Limits

- The plant must be continuous-time, with one input and one output. Replace a delay with a Padé approximation (`control.pade`).
- You choose the crossover. The tuner doesn't look for a good one.
- It refuses a plant with a pole on the imaginary axis (other than s = 0) or to its right that one of its own zeros cancels. No controller can make that loop stable.
- Pass a state-space model as it is. Converting it with `control.tf` first can lose accuracy, above all for a plant with a low gain.
- For a plant with a negative gain, tune −L and change the sign of the gains.

MATLAB's `pidtune()` uses a different method, described in US patents 8,467,888 and 9,886,008. This package doesn't implement it, so its PID and PIDF gains differ from MATLAB's.

## References

1. Åström, K. J. & Hägglund, T. (1984). Automatic tuning of simple regulators with specifications on phase and amplitude margins. *Automatica* 20(5), 645–651. [doi:10.1016/0005-1098(84)90014-1](https://doi.org/10.1016/0005-1098(84)90014-1), [open copy](https://lup.lub.lu.se/record/8496536)
2. Ziegler, J. G. & Nichols, N. B. (1942). Optimum settings for automatic controllers. *Transactions of the ASME* 64(8), 759–765. [doi:10.1115/1.4019264](https://doi.org/10.1115/1.4019264)
3. Åström, K. J. & Murray, R. M. (2004). PID control. [Chapter 8 of a draft of *Feedback Systems*](https://www.cds.caltech.edu/~murray/courses/cds101/fa04/caltech/am04_ch8-3nov04.pdf), 3 November 2004.
4. Åström, K. J. & Murray, R. M. (2021). *Feedback Systems: An Introduction for Scientists and Engineers*, 2nd ed. Princeton University Press. [Open copy](https://fbswiki.org)
5. Garpinger, O. (2015). [*Analysis and Design of Software-Based Optimal PID Controllers*](https://lucris.lub.lu.se/ws/files/3650342/5275184.pdf). Doctoral thesis, Lund University.
6. Åström, K. J. (2002). PID control. [Chapter 6 of *Control System Design*](https://www.cds.caltech.edu/~murray/courses/cds101/fa02/caltech/astrom-ch6.pdf), lecture notes.
7. Preitl, S. et al. (2012). Controller design methods for driving systems based on extensions of symmetrical optimum method with DC and BLDC motor applications. *IFAC Proceedings Volumes* 45(3), 264–269. [doi:10.3182/20120328-3-IT-3014.00045](https://doi.org/10.3182/20120328-3-IT-3014.00045)
