# How `rtcbook.pidtune()` designs a controller

`rtcbook.pidtune()` designs a PI, PID or PIDF controller C for a loop L (plant times sensor). There are two ways to use it:

- `pidtune(L, kind, wc, pm)`: the loop C·L crosses 0 dB at `wc` with the phase margin `pm`. [Part 1](#part-1-a-given-crossover) explains it.
- `pidtune(L, kind)`: no crossover is given. The controller has the least load error that a robust loop allows. [Part 2](#part-2-no-crossover-given) explains it.

Without a crossover there is also an option for when the controller's output is too noisy: `pidtune(L, "PIDF", Mn=7)`. [Part 3](#part-3-a-limit-on-measurement-noise) shows how to use it, and has [a primer](#a-primer-on-mn) on the theory.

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

If your measurement has little noise, `filter_ratio=5` or `10` gives a better design. If you know how large the noise is, use `Mn` instead (Part 3). The default PIDF had less load error than the PI for all 134 processes, by 12% at least.

## Which type you get

A simpler type than you asked for is returned, with a warning, if the one you asked for isn't at least 0.1% better. That happens with lightly damped plants, where even a PI can turn into an integrator. If no design meets the limit, the error gives the lowest peak that was found and, if one exists, a limit that works.

# Part 3: a limit on measurement noise

## How to use it

`Mn` is optional. Design without it first, and use it only if the controller's output turns out too noisy.

1. **Read the report.** For the motor of section 8.5 with the half-sample delay (Part 2), `pidtune(L, "PIDF")` reports: "Fast noise: a sudden measurement error of 1 moves the output by 14.1 (Mn)". The motor's output is in volts and its measurement in radians. One encoder count is 0.00307 rad, so it moves the output by 14.1 · 0.00307 = 0.043 V.
2. **If that is too much, ask for less.** `pidtune(L, "PIDF", Mn=7)` finds the best design that moves the output by at most 7 V per rad, or 21 mV per count.
3. **See what it costs.** The load error rises from 0.216 to 0.318.

With `Mn`, the search also places the filter. So the first design's own value, `Mn=14.1`, gives a better design for the same number: its load error is 0.135.

The rest of Part 3 is the theory. You don't need it to use `Mn`.

## A primer on Mn

### What measurement noise does

Every measurement has errors. An encoder's reading jumps by whole counts, and an analog input picks up electrical noise. The controller can't tell these errors from motion, so it acts on them, and its output moves although nothing happened.

Call the error n. The controller sees the reference r minus the measurement y + n, and the plant turns the controller's output u into y:

```
u = C (r − y − n)        y = L u
```

Solve for u:

```
u = C S (r − n)          S = 1/(1 + C L)
```

So noise reaches the output through **C·S**, and how strongly depends on its frequency:

| Frequency of the noise | Size of C·S | Why |
|---|---|---|
| Far below the crossover | about 1/\|L\| | The loop gain is high. The loop moves the plant to follow the error, whatever the controller is. |
| Far above the crossover | about \|C\| | The loop gain is low, so S is about 1. The noise passes through the controller, and nothing comes back through the plant. |

For the motor of section 8.5, with the design shown below, \|C·S\| is 0.003 at 1 rad/s, 5.1 at the crossover (41 rad/s), 12.5 at 100 rad/s and 16.1 at 1000 rad/s. Fast noise is the problem, and for fast noise the controller's own gain decides.

### What Mn is

**Mn is the controller's gain at high frequency**, the value that \|C\| approaches:

| Controller | Mn |
|---|---|
| Integrator | 0 |
| PI | Kp |
| PIDF | Kp + Kd/Tf |
| PID without a filter | infinite |

With Kd = Kp·Td, the PIDF's value is Kp·(1 + Td/Tf) [6, sec. 6.3]. The derivative part is what makes it large, and the filter is what keeps it finite. Šekara and Mataušek [12, eq. 4 and below] use this number to limit the noise. `C.Mn` holds it for every design.

Mn has the units of the output over those of the measurement: V/rad for the motor.

### Three ways to read it

- **A jump.** When the measurement jumps by 1, the output of C jumps by Mn. A program's output jumps by Kp + Ki·T/2 + Kd/(Tf + T/2) if you convert C with Tustin's method for a sample period T. For a PI that is more than Mn, by Ki·T/2. For a PIDF with a fast filter it is less: 0.76 times Mn for the motor at 5 ms with Mn = 16.3.
- **An error that alternates.** With Tustin's method, the program's gain at half the sample rate is exactly Mn. So an error that changes sign at every sample is multiplied by Mn.
- **Random noise.** If the error is random and independent from sample to sample, it contains all frequencies up to half the sample rate, not only the high ones. So the rms of the output's noise depends on the whole loop:
  - For the motor at 5 ms it is close to Mn times the rms of the error: 0.98 times that for Mn = 1, and 0.82 times that for Mn = 56.
  - For a PI with a small Kp it can be much more than Mn says, because most of the noise passes through the integral part. For 1/(s + 1)⁴ with a sample period of 0.5 s, it is 2.4 times that for Mn = 0.1, and 10 times that for Mn = 0.02. An integrator has Mn = 0 and still passes noise.

### How to choose it

You can start from the report of a design without `Mn`, as above. Or work it out: divide the largest jump you accept in the output by the size of the sudden errors in the measurement.

For the motor, the encoder has 2048 counts per revolution, so one count is 2π/2048 = 0.00307 rad. If one count may move the output by 50 mV, then Mn = 0.05/0.00307 = 16.3 V/rad.

For random noise, start with the rms that you accept in the output, divided by the rms of the noise. Then compute the ratio that the design really has. `L` must include the delay of half a sample (Part 2):

```python
T = 0.005                                   # the sample period
w = np.linspace(0, np.pi / T, 10001)[1:-1]  # up to half the sample rate
c = C.tf(2j / T * np.tan(w * T / 2))        # the program, if it uses Tustin's method
ratio = np.sqrt(np.mean(np.abs(c / (1 + c * L(1j * w))) ** 2))
```

If `ratio` is too high, lower `Mn`. Once the design is almost an integrator, that hardly helps any more, but a lower `Ms` does. For 1/(s + 1)⁴ at 0.5 s, the ratio is 0.24 with `Mn=0.1` and still 0.20 with `Mn=0.02`. With `Ms=1.2` as well, it is 0.14.

### What it costs

Less noise means more load error. These are the best designs for the motor, with the half-sample delay of a 5 ms period and peaks of at most 1.4:

| Mn (V/rad) | Mn times one encoder count | Jump in a program at 5 ms | Load error (rad·s/V) | Crossover (rad/s) | Filter pole over crossover |
|---|---|---|---|---|---|
| 2 | 6 mV | 6 mV | 1.61 | 16 | 2.7 |
| 5 | 15 mV | 13 mV | 0.488 | 25 | 2.9 |
| 16.3 | 50 mV | 38 mV | 0.114 | 41 | 3.6 |
| 32 | 98 mV | 66 mV | 0.054 | 53 | 4.2 |
| 56 | 172 mV | 100 mV | 0.030 | 64 | 5.0 |

There are two reasons:

- **The gain at the crossover is fixed by the plant.** It must be 1/\|L\|, which grows with the crossover. For this motor it is 4.4 V/rad at 41 rad/s.
- **Lead costs gain.** A motor's position loop needs lead at the crossover, and lead means that the controller's gain rises with frequency. With Mn = 16.3 it ends 3.7 times higher than at the crossover.

So a lower Mn forces a lower crossover, and a slower loop rejects loads less. Without the delay, the motor at these speeds is nearly a double integrator, k/s². For that plant the load error is proportional to Mn^(−3/2): half the noise costs 2.8 times the load error. With the delay, a higher Mn gains less than that.

Under a strict limit the derivative part isn't worth its noise any more. Then the best design is a PI, and `pidtune()` returns one, with a warning. Garpinger [5, paper IV] describes the same order, from PID to PI to an integrator.

### What it doesn't cover

- **Slow errors.** Below the crossover the loop follows the measurement with its errors, whatever the controller is. What helps is a better sensor, or a crossover below those errors.
- **Where the noise stops.** Mn counts all high frequencies alike. If the noise ends not far above the crossover, a controller designed for that noise can do better. On 21 plants with noise up to 12 times the crossover, a PIDF designed for exactly that noise had 8% less load error (median), and 20% less at best.
- **Roll-off.** \|C·S\| levels off at Mn instead of falling, because the filter acts on the derivative only. A second-order filter on the whole measurement would make it fall. This package doesn't have one.

### Other measures in the literature

| Measure | What to know |
|---|---|
| The ratio of the variances, σu²/σn² [5, eq. 3.7] | It is what you want to know, but you need the spectrum of the noise. |
| The H2 norm of C·S [5, eq. 3.8] | It is the rms of the output for white noise without any limit in frequency. For a PIDF it is infinite, because \|C·S\| doesn't fall. It needs a controller with roll-off. |
| The peak of \|C·S\| [5, eq. 3.10] | σu/σn is never above it, whatever the spectrum [13, eq. 24]. With integral action it is never below 1/\|L(0)\|, so on a plant without an integrator a strict limit can't be met. |
| Mn [12] | It needs no spectrum, it is simple to compute, and you can read it as a jump. It leaves out the noise that passes through the integral part. |

## The method

`pidtune(L, "PIDF", Ms=1.4, Mn=16.3)` looks for the least load error with the peaks of \|S\| and \|T\| at most `Ms` and Kp + Kd/Tf at most `Mn`. Garpinger [5, eq. 3.12] states this problem with the H2 norm and a second-order filter. Šekara and Mataušek [12] solve it with Mn, for a controller whose filter acts on all three parts. This code solves it with the search of Part 2, changed in two ways:

- **The filter time Tf is a third time to search over**, next to Ti and Td. It isn't tied to the crossover, so `filter_ratio` doesn't apply. The scan for a start covers nine ratios Td/Tf for each of ten ratios Td/Ti. The search starts from the best six that differ in Td/Tf, and from the best PI.
- **The gain is capped.** For given times the controller is K·(1 + 1/(s·Ti) + s·Td/(Tf·s + 1)), so Mn is K·(1 + Td/Tf), and K may be at most Mn/(1 + Td/Tf).

### What the search for the filter is worth

Part 2 puts the filter at 3 times the crossover. We took those designs for the 16 test plants, and asked for the least load error at the same Mn and the same `Ms`:

| Limit on the peaks | Plants | Load error over that of the filter at 3 times the crossover: median | Best | Worst |
|---|---|---|---|---|
| 1.4 | 14 | 0.965 | 0.62 | 0.99 |
| 1.8 | 16 | 0.971 | 0.75 | 1.00 |

The motor gains the most: 38% less load error for the same noise. The two plants missing at 1.4 have no PIDF design there.

Section 8.5's design, with its crossover at 50 rad/s, has Mn = 20.5. With `Mn=20.5` and no crossover, the motor's load error is a third of that design's.

### A plant that doesn't limit the gain

With `Mn` there is a best design even for the motor without any delay, because Mn bounds Kp and Kd/Tf, and the peaks bound Ki. But the real loop does have a delay. A design for the motor without the delay, with Mn = 16.3 and peaks of 1.4, has a peak of 1.65 on the motor with it. So the report has a note, and the advice of Part 2 stays: put the delay in the model. A plant with as many zeros as poles is refused, because there Ki has no bound.

### A limit that is too low

An unstable plant needs a controller of some strength. If `Mn` is below that, the error gives the lowest Mn that was found, and a value that works. If no `Mn` would help, it gives the lowest peak that was found instead.

### Comparison with published designs

Table 3 of [12] lists designs for Ms = 2. Their filter acts on all three parts, and only Ms is limited, not Mt. We asked for a PIDF with the same Ms and Mn:

| Plant | Mn | Published load error | Ours |
|---|---|---|---|
| Gp3, 1.507(3.42s + 1)(1 − 0.816s)/((577s + 1)(18.1s + 1)(0.273s + 1)(104.6s² + 15s + 1)) | 67.91 | 4.83 | 4.80 |
| Gp6, e⁻⁵ˢ/(s(s + 1)(0.5s + 1)(0.25s + 1)(0.125s + 1)) | 0.4742 | 207.2 | 206.3 |

Our formulas give the published load errors and Ms for the published gains.

### Comparison with a separate search

We also compared the search with a separate one that starts from random points and varies all the gains freely. They got 240 random plants with random limits, which weren't used to choose any of the search's settings. For 221 of them there was a design, and for the other 19 neither search found one.

- Both limits held for every design, within 0.3%.
- The separate search was better by more than 1% for one plant, which has a light resonance and a notch. There its load error was 24% lower. The best design is in a region of allowed gains too narrow for this search to follow.

The script is [`validation/random_plants.py`](../validation/README.md#comparing-the-search-with-a-separate-one).

# Limits

- The plant must be continuous-time, with one input and one output. Replace a delay with a Padé approximation (`control.pade`).
- Both modes design for load disturbances and robustness. The response to a step in the reference can overshoot.
- It refuses a plant with a pole on the imaginary axis (other than s = 0) or to its right that one of its own zeros cancels. No controller can make that loop stable.
- Pass a state-space model as it is. Converting it with `control.tf` first can lose accuracy, above all for a plant with a low gain.
- Only designs with positive gains are considered. For a plant with a negative gain, tune −L and change the sign of the gains.
- Without `wc`, a PI takes less than a second and a PIDF a few seconds. A plant with several light resonances, or a very sharp one (a damping ratio of 0.001, say), can take 10 seconds or more, and up to about 30 with `Mn`.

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
12. Šekara, T. B. & Mataušek, M. R. (2012). [PID controller tuning based on the classification of stable, integrating and unstable processes in a parameter plane](https://cdn.intechopen.com/pdfs/37947/InTech-Pid_controller_tuning_based_on_the_classification_of_stable_integrating_and_unstable_processes_in_a_parameter_plane.pdf). Chapter 6 of *Frontiers in Advanced Control Systems*, InTech.
13. Soltesz, K., Grimholt, C. & Skogestad, S. (2017). [Simultaneous design of proportional–integral–derivative controller and measurement filter by optimisation](https://lup.lub.lu.se/search/files/16435311/soltesz16.pdf). *IET Control Theory & Applications* 11(3), 341–348. [doi:10.1049/iet-cta.2016.0297](https://doi.org/10.1049/iet-cta.2016.0297)
