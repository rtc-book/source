# How `rtcbook.pidtune()` designs a controller

`rtcbook.pidtune()` designs a PI, PID or PIDF controller C for a loop L (plant times sensor). There are two ways to use it:

- `pidtune(L, kind, wc, pm)`: the loop C·L crosses 0 dB at `wc` with the phase margin `pm`. [Part 1](#part-1-a-given-crossover) explains it.
- `pidtune(L, kind)`: no crossover is given. The controller has the least load error that a robust loop allows. [Part 2](#part-2-no-crossover-given) explains it.

This note gives each formula, where it is published, and which function in `rtcbook.tuning` uses it. The numbers in brackets refer to the list at the end.

# Part 1: a given crossover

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

# Part 2: no crossover given

## What is optimized

`pidtune(L, kind, Ms=1.4)` looks for the controller with the least load error among the robust ones.

- **Load error** is the integrated absolute error (IAE) after a unit step at the plant's input. `C.iae` holds it, in both modes, so you can compare a design of your own with the best one. (`load_error()`)
- **Robust** means that the peaks of |S| and |T| are both at most `Ms`. The default is 1.4, and you can choose any limit above 1 and up to 2. A higher limit gives a faster loop that is less robust.

## The method

The method is that of Garpinger and Hägglund [8], described in detail in chapter 4 of [9]. (`least_error()`)

1. Search over the integral time Ti and the derivative time Td with the Nelder–Mead method.
2. For each Ti and Td, find the gains K that keep the Nyquist curve outside the two circles that stand for the limits on S and T. With x = Re G, m = |G|², and G the loop for K = 1, the conditions at each frequency are

   ```
   K² m + 2 K x + 1 − 1/Ms² ≥ 0          for S
   K² m (1 − 1/Ms²) + 2 K x + 1 ≥ 0      for T
   ```

   Each one forbids the gains between its two roots. (`allowed_gains()`)
3. In each allowed range that gives a stable loop, find the gain with the least load error. It is usually the highest one, where the curve touches a circle.

Åström, Panagopoulos and Hägglund [10] designed PI controllers under such circles before that, for the most integral gain.

The code differs from [8] and [9] in four ways:

- **Gains inside a range.** The published method looks only at designs that touch a circle. That is optimal for limits below about 1.8 [5, p. 42]; [11, p. 6] says it typically stops being so above 2.0. With a lightly damped plant it can happen sooner, so this code also looks inside the range when a slightly lower gain is better.
- **The start.** The published method starts from the AMIGO tuning rule, which needs a plant that looks like a first-order lag with a delay. This code scans Ti for eight ratios Td/Ti, and near the controller that cancels each light resonance of the plant. It searches from the best three and from the best PI.
- **The filter.** A PIDF's filter acts on the derivative only, with its pole at 3 times the crossover that results. The filter is part of the loop that is optimized. For that, step 2 works with the crossover instead of K: each crossover sets the filter and then the gain.
- **The IAE** comes from the closed loop's poles and residues instead of a simulation.

The problem isn't convex, so no search of this kind can promise the best design of all. The comparisons below show how close it comes.

## Put the delay in the model

For a simple plant, a higher gain always gives less load error, and then there is no best design. That is so if all zeros are in the left half-plane and the plant has at most one more pole than zeros (for a PI), or two (for a PID or PIDF). `pidtune()` refuses such a plant. The motor of the book's section 8.5 is one, for a PID or PIDF. (`limits_gain()`)

A real loop always has a limit, and usually it is a delay. Holding the controller's output for a sample period T delays it by T/2 on average. If the program writes its output one period after it reads the sensor, add another T.

```python
T = 0.005
D = ct.tf(*ct.pade(T / 2, 3))
C = rtcbook.pidtune(GP * D, "PIDF")
```

For the motor of section 8.5, this model's peaks agree within 0.5% with those of the sampled loop. The design crosses over at 41 rad/s. Section 8.5 chooses 50 rad/s, and that design has 20% more load error and an Ms of 1.45.

`pade` is an approximation, and if its order is too low the true peaks are higher than the report says. For e⁻ˢ/(1 + 0.01s)², a plant with a delay 100 times as long as its lags, an order of 6 gives a true peak of 1.81 and an order of 12 gives 1.40. If the delay dominates the plant, try a higher order and see whether the design changes.

## How it compares with published optima

Garpinger's report [11] prints the optimal PI and PID for 134 processes at limits of 1.2, 1.4, 1.6 and 1.8. That makes 1,072 designs. We tuned the same processes and judged both sets of gains with the exact delay. The table shows our load error over the published design's.

| | Median | 5% to 95% | Worst |
|---|---|---|---|
| PI, 1.2 | 1.000 | 0.979 to 1.015 | 1.031 |
| PI, 1.4 | 1.000 | 0.990 to 1.015 | 1.018 |
| PI, 1.6 | 1.000 | 0.984 to 1.007 | 1.020 |
| PI, 1.8 | 1.000 | 0.996 to 1.004 | 1.013 |
| PID, 1.2 | 1.000 | 0.965 to 1.011 | 1.027 |
| PID, 1.4 | 0.998 | 0.933 to 1.005 | 1.034 |
| PID, 1.6 | 0.999 | 0.860 to 1.003 | 1.009 |
| PID, 1.8 | 0.999 | 0.874 to 1.003 | 1.009 |

- The published gains are rounded to two or three digits, which explains most of the differences of a few percent.
- With a Padé order of 6, 11 of the 1,072 designs break their limit by more than 0.5% under the exact delay. With an order of 12, 4 still do, by 2.4% at most. They are the PIDs for e⁻ˢ/(1 + 0.02s)².

[`validation/`](../validation/README.md) has the script and says how to run it. The package's tests check 22 of these designs, and compare some PIDs and PIDFs with a search from random starts.

## What the filter costs

A filter makes the load error larger, and keeps the measurement noise from being amplified. The table shows medians over the same 134 processes at a limit of 1.4. The gain at high frequency is what multiplies fast measurement noise.

| Filter pole | Load error over the PID's | Load error over the PI's | Gain at high frequency over the PI's |
|---|---|---|---|
| 3 times the crossover (the default) | 2.1 | 0.75 | 2.7 |
| 5 times | 1.7 | 0.62 | 4.9 |
| 10 times | 1.4 | 0.50 | 12 |

If your measurement has little noise, `filter_ratio=5` or `10` gives a better design. The default PIDF had less load error than the PI for all 134 processes, by 12% at least.

## Which type you get

A simpler type than you asked for is returned, with a warning, if the one you asked for isn't at least 0.1% better. That happens with lightly damped plants, where even a PI can turn into an integrator. If no design meets the limit, the error gives the lowest peak that was found and, if one exists, a limit that works.

# Limits

- The plant must be continuous-time, with one input and one output. Replace a delay with a Padé approximation (`control.pade`).
- Both modes design for load disturbances and robustness. The response to a step in the reference can overshoot.
- It refuses a plant with a pole on the imaginary axis (other than s = 0) or to its right that one of its own zeros cancels. No controller can make that loop stable.
- Pass a state-space model as it is. Converting it with `control.tf` first can lose accuracy, above all for a plant with a low gain.
- Only designs with positive gains are considered. For a plant with a negative gain, tune −L and change the sign of the gains.
- Without `wc`, a PI takes less than a second and a PIDF a few seconds. A plant with several light resonances, or a very sharp one (a damping ratio of 0.001, say), can take 10 seconds or more.

MATLAB's `pidtune()` uses a different method, described in US patents 8,467,888 and 9,886,008. This package doesn't implement it, so its PID and PIDF gains differ from MATLAB's.

# References

1. Åström, K. J. & Hägglund, T. (1984). Automatic tuning of simple regulators with specifications on phase and amplitude margins. *Automatica* 20(5), 645–651. [doi:10.1016/0005-1098(84)90014-1](https://doi.org/10.1016/0005-1098(84)90014-1), [open copy](https://lup.lub.lu.se/record/8496536)
2. Ziegler, J. G. & Nichols, N. B. (1942). Optimum settings for automatic controllers. *Transactions of the ASME* 64(8), 759–765. [doi:10.1115/1.4019264](https://doi.org/10.1115/1.4019264)
3. Åström, K. J. & Murray, R. M. (2004). PID control. [Chapter 8 of a draft of *Feedback Systems*](https://www.cds.caltech.edu/~murray/courses/cds101/fa04/caltech/am04_ch8-3nov04.pdf), 3 November 2004.
4. Åström, K. J. & Murray, R. M. (2021). *Feedback Systems: An Introduction for Scientists and Engineers*, 2nd ed. Princeton University Press. [Open copy](https://fbswiki.org)
5. Garpinger, O. (2015). [*Analysis and Design of Software-Based Optimal PID Controllers*](https://lucris.lub.lu.se/ws/files/3650342/5275184.pdf). Doctoral thesis, Lund University.
6. Åström, K. J. (2002). PID control. [Chapter 6 of *Control System Design*](https://www.cds.caltech.edu/~murray/courses/cds101/fa02/caltech/astrom-ch6.pdf), lecture notes.
7. Preitl, S. et al. (2012). Controller design methods for driving systems based on extensions of symmetrical optimum method with DC and BLDC motor applications. *IFAC Proceedings Volumes* 45(3), 264–269. [doi:10.3182/20120328-3-IT-3014.00045](https://doi.org/10.3182/20120328-3-IT-3014.00045)
8. Garpinger, O. & Hägglund, T. (2008). A software tool for robust PID design. *IFAC Proceedings Volumes* 41(2), 6416–6421. [doi:10.3182/20080706-5-KR-1001.01082](https://doi.org/10.3182/20080706-5-KR-1001.01082)
9. Garpinger, O. (2009). [*Design of Robust PID Controllers with Constrained Control Signal Activity*](https://lup.lub.lu.se/search/files/3401075/8146224.pdf). Licentiate thesis, Lund University.
10. Åström, K. J., Panagopoulos, H. & Hägglund, T. (1998). Design of PI controllers based on non-convex optimization. *Automatica* 34(5), 585–601. [doi:10.1016/S0005-1098(98)00011-9](https://doi.org/10.1016/S0005-1098(98)00011-9)
11. Garpinger, O. (2015). [*Optimal PI and PID Parameters for a Batch of Benchmark Process Models Representative for the Process Industry*](https://lup.lub.lu.se/search/files/3206187/7792239.pdf). Report TFRT-7645, Lund University.
