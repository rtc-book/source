# How `rtcbook.pidtune()` designs a controller

`rtcbook.pidtune()` designs a PI, PID or PIDF controller C for a loop L (plant times sensor). There are three ways to use it:

- `pidtune(L, kind, wc, pm)`: the loop C·L crosses 0 dB at `wc` with the phase margin `pm`. [Part 1](#part-1-a-given-crossover) explains it.
- `pidtune(L, kind, wc, Ms=1.4)`: the controller has the least load error that is possible with a crossover at `wc` and a robust loop. [The end of Part 1](#the-least-load-error-at-a-given-crossover) explains it.
- `pidtune(L, kind)`: no crossover is given. The controller has the least load error that a robust loop allows. [Part 2](#part-2-no-crossover-given) explains it.

[Part 5](#part-5-simc-and-amigo) covers two published tuning rules, `rtcbook.simc()` and `rtcbook.amigo()`, to compare with.

Two options help if you need them:

- **The controller runs as a program.** Give its sample period in seconds as `T`, in any of them. [Part 2](#put-the-delay-in-the-model) says what it does.
- **The controller's output is too noisy.** Without a crossover you can limit the noise: with `Mn` for errors that come in steps, such as an encoder's counts ([Part 3](#part-3-a-limit-on-measurement-noise)), or with `noise` for random errors ([Part 4](#part-4-a-limit-on-random-noise)). Both parts start with how to use the limit, and you don't need the theory for that.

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

With `T`, the loop includes the delay of the sampling, and the margin `pm` holds with it. That takes more lead from the controller, which can cost much load error. For the motor of section 8.5 at 50 rad/s and 60°, `T=0.005` raises the lead from 59° to 67° and the load error from 0.26 to 1.5. A smaller `pm` avoids most of that: 52° gives 0.23, with an Ms of 1.45. So does [the search below](#the-least-load-error-at-a-given-crossover): `Ms=1.4` gives 0.42 with the same margin.

The design is then checked as a program too ([Part 4](#how-the-program-is-analyzed) explains how). If the program's highest peak of S and T is more than 5% above the design's, the report has a note, and above 2 Python shows a warning. If the program is unstable, you get a `ValueError`. That happens if the gain is still high near half the sample rate.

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

## The least load error at a given crossover

The crossover and the margin leave one parameter of a PID free. Equal zeros use it up with a rule. Karimi, Garcia and Longchamp [15] use it to set the slope of the Nyquist curve at the crossover instead. `pidtune(L, kind, wc, Ms=1.4)` uses it, and the margin too, for the least load error. (`least_error_at()`)

### What it minimizes, and the limits

- **The load error** is that of [Part 2](#what-is-optimized): the integrated absolute error (IAE) after a unit step at the plant's input.
- **The crossover** is at `wc`, and it is the highest one. From an octave above it, the loop gain is at least 3 dB down.
- **The limit on the peaks** is that of Part 2 too: |S| and |T| are at most `Ms`. With `T`, so are those of the program.
- **A loop gain that doesn't fall to zero** at high frequency ends at 1 − 1/`Ms` or less. This concerns a PID on a plant with one more pole than zeros, and every type on a plant with as many zeros as poles. There the smallest extra delay turns the loop by any angle, so a loop gain g gives a peak of up to 1/(1 − g).
- **The margin** is at least `pm`, at every crossover, if you give it.

You can ask for this in three ways:

| Call | Peaks at most | Margin at least |
|---|---|---|
| `pidtune(L, kind, wc, Ms=1.4)` | 1.4 | what the peaks guarantee |
| `pidtune(L, kind, wc, pm=60, Ms=1.4)` | 1.4 | 60° |
| `pidtune(L, kind, wc, pm=60, placement="least-error")` | 2 | 60° |

### Ms and the phase margin

The peak of |S| is one over the smallest distance between the Nyquist curve and −1 [4, sec. 12.2]. At a crossover that distance is 2·sin(pm/2), so a limit on the peak guarantees a margin of at least 2·asin(1/(2·Ms)):

| `Ms` | Margin of at least |
|---|---|
| 1.2 | 49° |
| 1.3 | 45° |
| 1.4 | 42° |
| 1.6 | 36° |
| 1.8 | 32° |
| 2.0 | 29° |

The reverse isn't true. A margin looks at the loop only at its crossovers, and the Nyquist curve can come closer to −1 between them. That is why the peaks are limited even if you ask only for a margin.

### The method

Karimi, Kunze and Longchamp [16] bound the crossover from below. They maximize a robustness margin (sec. 3.3), or they bound that margin and maximize the integral gain (sec. 3.4). The problem here is much like the second one, with three differences: the crossover is fixed, the limits are on the peaks of |S| and |T|, and the aim is the least IAE. Gulgonul [17] also minimizes an IAE at a given crossover, for a step in the reference and with exactly the margin asked for.

With the crossover at 1 and the plant's gain there at 1, the controller's gain at the crossover must be 1 as well. With n = 1/`filter_ratio` (zero without a filter), the controller there is

```
C(j) = Kp + Kd n/(1 + n²) + j (Kd/(1 + n²) − Ki)
```

so Ki and Kd give Kp. The search has only these two:

1. Scan Kd, and search from the best three values.
2. For each Kd, find the ranges of Ki that give a stable loop and keep to every limit.
3. Find the least load error in each range. It can be at either end or inside. A lower Ki leaves more Kp, and that damps the loop.

A simpler type is returned if it is within 0.1% of the best, as in Part 2.

**Why 3 dB an octave up.** If `wc` is low for the plant, the least load error comes with a loop gain just below 1 far above `wc`. In 19 of the 93 designs of the comparison below it came back up above 0.9. A little more gain would move such a crossover far up, so `wc` would say little about the loop. The rule prevents this. It lost none of the 93 designs, and it cost at most 4% of the load error.

### What it gains

The motor of section 8.5 at 50 rad/s, as a program with `T=0.005`:

| | Load error | Highest peak | Margin | Mn |
|---|---|---|---|---|
| equal zeros, `pm=60` | 1.54 | 1.39 | 60° | 20.7 |
| `Ms=1.4`, also with `pm=60` | 0.418 | 1.39 | 60° | 21.1 |
| `pm=60, placement="least-error"` | 0.366 | 1.53 | 60° | 21.3 |
| `Ms=1.6` | 0.040 | 1.60 | 42° | 20.8 |

In the second row the program's peak is at the limit, 1.40, and the design's is a little lower.

We also asked for a PIDF on the 16 plants of the comparison above, at 9 crossovers each over two decades, with peaks of at most 1.4:

| Load error over that of equal zeros | Designs found, of 144 | Median | Best tenth |
|---|---|---|---|
| `Ms=1.4` | 93 | 0.86 | 0.22 |
| `pm=60, Ms=1.4` | 93 | 0.88 | 0.38 |

The last two columns are for the 44 cases where equal zeros also give a PIDF with such peaks. For a PI there is little to gain, because the crossover and the margin already fix it.

### Comparison with published designs

Tables 1 and 2 of [16] give PID designs with a filter (Tf = 0.1 s) for e^(−5s)/(s + 1)³ and (1 − 2s)/(s + 1)³. We asked for the least load error at each design's own crossover, with its own highest peak as the limit. The delay is an 8th-order Padé approximation.

| Plant | Kp, Ki, Kd in [16] | Crossover | Highest peak | Load error, published | from the gains | ours |
|---|---|---|---|---|---|---|
| with delay | 0.555, 0.173, 0.966 | 0.17 | 2.02 | 9.10 | 9.15 | 8.12 |
| | 0.241, 0.127, 0.678 | 0.12 | 1.77 | 12.20 | 12.20 | 8.65 |
| | 0.608, 0.139, 1.039 | 0.14 | 1.99 | 7.54 | 7.54 | 7.48 |
| | 0.263, 0.106, 0.640 | 0.10 | 1.51 | 11.38 | 11.39 | 9.93 |
| with a right-half-plane zero | 0.542, 0.262, 0.428 | 0.28 | 2.04 | 6.11 | 6.10 | 5.96 |
| | 0.247, 0.196, 0.278 | 0.19 | 1.78 | 8.23 | 8.26 | 6.69 |
| | 0.541, 0.208, 0.428 | 0.23 | 1.98 | 6.10 | 6.11 | 6.07 |

The first design for each plant is by Panagopoulos et al., the others are from [16]. They aim at the most integral gain, not at the least IAE, so ours being lower is no surprise. What the table shows is that the load errors agree and that the search doesn't miss these designs.

### Comparison with a separate search

We also compared the search with a separate one, on 480 random problems: plants of every family, types, crossovers, limits, margins and sample periods. The separate search starts from random Ti and Td, and improves them with the Nelder–Mead method.

- Ours found a design in 259 problems. Every one keeps to its limits: the peaks within 0.03%, and the margin exactly.
- The separate search never found one with a load error more than 1% lower, and it found none where ours didn't. In 14 problems only ours found one.
- In 82 of the problems the limits are those of a design with equal zeros. Ours was never worse than that design.

The script is [`validation/given_crossover.py`](../validation/README.md#comparing-the-search-at-a-given-crossover).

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

A real loop always has a limit, and usually it is a delay. Holding the controller's output for a sample period T delays it by T/2 on average. Give the sample period, and the tuner includes that delay:

```python
C = rtcbook.pidtune(GP, "PIDF", T=0.005)
```

The design crosses over at 39 rad/s. Section 8.5 chooses 50 rad/s, and that design has 11% more load error and an Ms of 1.44.

`T` does two more things:

- **The peaks of the program are at most `Ms` too.** The delay of half a sample doesn't tell everything about a program. For a first-order plant, such as a motor's speed, the gain stays high up to half the sample rate. There, a design with only the delay can have an Ms of 2.0 while the peak of the real program is 1500. So the search looks at the loop with the sampled plant and the converted controller as well. For first-order plants the result is usually a PI. For the motor's position the two peaks differ by only 0.4%, but keeping the program's at 1.4 costs 8% of load error. [Part 4](#how-the-program-is-analyzed) explains the analysis.
- **The report describes the program.** It assumes that you convert C with Tustin's method, and gives the jump and the random noise in the program's output.

If your loop has another delay, put it in `L`. For example, a program that writes its output one period after it reads the sensor has a delay of T more:

```python
D = ct.tf(*ct.pade(T, 3))
C = rtcbook.pidtune(GP * D, "PIDF", T=T)
```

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

1. **Read the report.** For the motor of section 8.5, `pidtune(L, "PIDF", T=0.005)` reports: "Fast noise: a sudden measurement error of 1 moves the output by 10.1 (Mn is 12.9)". The motor's output is in volts and its measurement in radians. One encoder count is 0.00307 rad, so it moves the output by 10.1 · 0.00307 = 0.031 V.
2. **If that is too much, ask for a lower Mn.** `pidtune(L, "PIDF", T=0.005, Mn=7)` finds the best design with about half of it. One count then moves the output by 18 mV.
3. **See what it costs.** The load error rises from 0.234 to 0.320.

The program's jump is lower than Mn, because the conversion to a program softens it ([below](#three-ways-to-read-it)). Without `T` the report gives only Mn.

With `Mn`, the search also places the filter. So the first design's own value, `Mn=12.9`, gives a better design for the same number: its load error is 0.152.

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

- **A jump.** When the measurement jumps by 1, the output of C jumps by Mn. A program's output jumps by Kp + Ki·T/2 + Kd/(Tf + T/2) if you convert C with Tustin's method for a sample period T. With `T`, the report gives that number, and `C.jump` holds it. For a PI that is more than Mn, by Ki·T/2. For a PIDF with a fast filter it is less: 0.76 times Mn for the motor at 5 ms with Mn = 16.3.
- **An error that alternates.** With Tustin's method, the program's gain at half the sample rate is exactly Mn. So an error that changes sign at every sample is multiplied by Mn.
- **Random noise.** If the error is random and independent from sample to sample, it contains all frequencies up to half the sample rate, not only the high ones. So the rms of the output's noise depends on the whole loop:
  - With `T`, the report gives it, and `C.noise` holds it. [Part 4](#part-4-a-limit-on-random-noise) shows how to limit it.
  - For the motor at 5 ms it is close to Mn times the rms of the error: 0.98 times that for Mn = 1, and 0.81 times that for Mn = 56.
  - For a PI with a small Kp it can be much more than Mn says, because most of the noise passes through the integral part. For 1/(s + 1)⁴ with a sample period of 0.5 s, it is 2.4 times that for Mn = 0.1, and 10 times that for Mn = 0.02. An integrator has Mn = 0 and still passes noise.

### How to choose it

You can start from the report of a design without `Mn`, as above. Or work it out: divide the largest jump you accept in the output by the size of the sudden errors in the measurement.

For the motor, the encoder has 2048 counts per revolution, so one count is 2π/2048 = 0.00307 rad. If one count may move the output by 50 mV, then Mn = 0.05/0.00307 = 16.3 V/rad.

For random noise, use `noise` instead (Part 4).

### What it costs

Less noise means more load error. These are the best designs for the motor with `T=0.005` and peaks of at most 1.4:

| Mn (V/rad) | Mn times one encoder count | Jump in a program at 5 ms | Load error (rad·s/V) | Crossover (rad/s) | Filter pole over crossover |
|---|---|---|---|---|---|
| 2 | 6 mV | 6 mV | 1.61 | 16 | 2.7 |
| 5 | 15 mV | 13 mV | 0.490 | 25 | 2.9 |
| 16.3 | 50 mV | 38 mV | 0.115 | 41 | 3.6 |
| 32 | 98 mV | 65 mV | 0.055 | 53 | 4.3 |
| 56 | 172 mV | 99 mV | 0.032 | 63 | 5.2 |

There are two reasons:

- **The gain at the crossover is fixed by the plant.** It must be 1/\|L\|, which grows with the crossover. For this motor it is 4.4 V/rad at 41 rad/s.
- **Lead costs gain.** A motor's position loop needs lead at the crossover, and lead means that the controller's gain rises with frequency. With Mn = 16.3 it ends 3.7 times higher than at the crossover.

So a lower Mn forces a lower crossover, and a slower loop rejects loads less. Without the delay, the motor at these speeds is nearly a double integrator, k/s². For that plant the load error is proportional to Mn^(−3/2): half the noise costs 2.8 times the load error. With the delay, a higher Mn gains less than that.

Under a strict limit the derivative part isn't worth its noise any more. Then the best design is a PI, and `pidtune()` returns one, with a warning. Garpinger [5, paper IV] describes the same order, from PID to PI to an integrator.

### What it doesn't cover

- **Slow errors.** Below the crossover the loop follows the measurement with its errors, whatever the controller is. What helps is a better sensor, or a crossover below those errors.
- **Where the noise stops.** Mn counts all high frequencies alike. If the noise ends not far above the crossover, a controller designed for that noise can do better. On 21 plants with noise up to 12 times the crossover, a PIDF designed for exactly that noise had 8% less load error (median), and 20% less at best.
- **Roll-off.** \|C·S\| levels off at Mn instead of falling, because the filter acts on the derivative only. A second-order filter on the whole measurement would make it fall. That is the other kind of PIDF that this package has ([Part 4](#the-filter-on-the-measurement)).

### Other measures in the literature

| Measure | What to know |
|---|---|
| The ratio of the variances, σu²/σn² [5, eq. 3.7] | It is what you want to know, but you need the spectrum of the noise. `noise` is its square root, for errors that are independent from sample to sample. |
| The H2 norm of C·S [5, eq. 3.8] | It is the rms of the output for white noise without any limit in frequency. For a PIDF it is infinite, because \|C·S\| doesn't fall. It needs a controller with roll-off. `H2` limits it, for a PIDF with the filter on the measurement. |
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

With `Mn` there is a best design even for the motor without any delay, because Mn bounds Kp and Kd/Tf, and the peaks bound Ki. But the real loop does have a delay. A design for the motor without the delay, with Mn = 16.3 and peaks of 1.4, has a peak of 1.65 on the motor with it. So the report has a note, and the advice of Part 2 stays: give the sample period. A plant with as many zeros as poles is refused, because there Ki has no bound.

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

# Part 4: a limit on random noise

## How to use it

`Mn` suits errors that come in steps. If your measurement has random noise, as an analog sensor does, use `noise` in the same way. Design without it first.

1. **Read the report.** For the motor of section 8.5, `pidtune(L, "PIDF", T=0.005)` reports: "Random noise: its rms in the output is 12 times that in the measurement, at T = 0.005 s". If the measurement's noise has an rms of 1 mrad, the output's has an rms of 12 mV.
2. **If that is too much, ask for less.** `pidtune(L, "PIDF", T=0.005, noise=6)` finds the best design with at most 6 times.
3. **See what it costs.** The load error rises from 0.234 to 0.363.
4. **Try the other filter.** With `filter="measurement"` as well, the load error is only 0.306 for the same noise.

**The other filter changes the controller's formula**, so don't put its gains into the formula of the first one:

| `C.filter` | Controller |
|---|---|
| `"derivative"` (the default) | Kp + Ki/s + Kd·s/(Tf·s + 1) |
| `"measurement"` | (Kp + Ki/s + Kd·s)/(Tf²·s²/2 + Tf·s + 1) |

`print(C)` says which one it is, and `C.tf` is right for both.

The rest of Part 4 is the theory.

## The random noise of a program

Assume that the measurement's errors are independent from sample to sample, with the rms σn. They contain all frequencies up to half the sample rate in equal parts. The loop multiplies each part by \|C·S\|, so the rms of the output's noise is σu with

```
(σu/σn)² = (1/π) ∫ |C S|² dθ        for θ from 0 to π
```

where θ = ωT, and C and S are those of the sampled loop. `C.noise` is σu/σn. It is the exact value for the program, not an estimate from the continuous design. The tests compare it with a simulation. (`noise_ratio()`)

It leaves out three things:

- Errors that aren't independent from sample to sample. An analog filter before the converter makes neighboring samples alike.
- The noise of the encoder's counts. Those errors depend on the motion. Use `Mn` for them.
- The limits and the resolution of the program's own output.

### How the program is analyzed

Tustin's method replaces s by (2/T)(z − 1)/(z + 1). Call that expression w. Written in w instead of z, the program's controller is C itself, with w for s. The plant with its held input and its samples becomes another continuous plant in w, with as many poles as L. (`Program`)

So the tests for a continuous loop work for the program too: its poles, its peaks, its margins. The frequency w on this axis stands for the true frequency θ/T with w·T/2 = tan(θ/2).

## The H2 norm

Most papers limit another number, the H2 norm of C·S:

```
‖C S‖² = (1/π) ∫ |C S|² dω        for ω from 0 to ∞
```

Garpinger [5, eq. 3.12 and paper IV, eq. 13] looks for the least load error under that limit, and Soltesz, Grimholt and Skogestad [13, sec. 4.2] do too. It is the rms of the output for white noise with a spectral density of 1. It needs no sample period, but it is hard to read as a number: for the motor its unit is V/rad times √(rad/s).

`pidtune(L, "PIDF", H2=1.6, filter="measurement")` limits it, and `C.H2` is its value. Use it to compare a design with published ones. (`h2_norm()`)

The two numbers are the same integral, with two different weights. For a program that samples fast compared with the controller's filter, √T·H2 is about `noise`. These are 180 designs with the filter on the measurement:

| Filter time Tf over T | Designs | √T·H2 over `noise` |
|---|---|---|
| above 5 | 59 | 0.99 to 1.10 |
| 2 to 5 | 42 | 1.02 to 1.26 |
| 1 to 2 | 27 | 1.10 to 1.48 |
| 0.5 to 1 | 23 | 1.05 to 2.04 |
| below 0.5 | 29 | 1.4 to 45,000 |

So with a fast filter, H2 counts much noise that the program never sees. Use `noise` for a program.

H2 is infinite for a PI or a PIDF of the first kind, because their \|C·S\| doesn't fall at high frequency. A program has no such problem: it has no frequencies above half its sample rate.

## The filter on the measurement

The first kind of PIDF filters only the derivative part. The second filters the whole measurement with

```
F(s) = 1/(Tf² s²/2 + Tf s + 1)                               [5, paper IV, eq. 4; 14, eq. 3]
```

Its two poles have a damping ratio of 1/√2, the lowest for which F amplifies nothing [5, paper IV, p. 126]. At high frequency the controller's gain falls instead of staying at Mn. These are the programs of the two designs for the motor with `noise=6`. Half the sample rate is 628 rad/s.

| Frequency (rad/s) | \|C·S\|, filter on the derivative | \|C·S\|, filter on the measurement |
|---|---|---|
| 1 | 0.003 | 0.003 |
| 30 | 2.7 | 2.6 |
| 100 | 5.9 | 9.9 |
| 200 | 6.2 | 9.1 |
| 300 | 6.3 | 5.8 |
| 600 | 6.3 | 0.39 |

The second design lets more noise through near 100 rad/s, and much less near half the sample rate.

### When it helps

We designed both kinds at the same `noise`, for 12 plants. The limits were 2, 1 and 0.3 times the noise of the design without one. The table shows the load error of the second kind over that of the first, as the median and the range:

| Sample rate over the crossover without a limit | 2 times the noise | The same noise | 0.3 times the noise |
|---|---|---|---|
| 12 | 1.01 (0.96 to 1.03) | 1.02 (0.88 to 1.05) | 0.93 (0.61 to 1.04) |
| 30 | 0.99 (0.88 to 1.03) | 0.99 (0.79 to 1.01) | 0.92 (0.48 to 1.00) |
| 80 | 0.98 (0.74 to 1.06) | 0.94 (0.65 to 1.01) | 0.88 (0.35 to 1.00) |
| 200 | 0.94 (0.58 to 1.03) | 0.87 (0.50 to 1.02) | 0.78 (0.26 to 1.00) |
| 800 | 0.87 (0.39 to 1.02) | 0.79 (0.31 to 1.02) | 0.61 (0.19 to 0.83) |

- **It helps against random noise if the program samples fast**, or if the limit is strict. The noise is spread over all frequencies up to half the sample rate, and the second kind removes most of it above the crossover.
- **With slow sampling there is little to gain.** The frequencies that it would remove aren't there.
- **Its jumps are usually larger at the same random noise**: 1 to 4 times those of the first kind (medians of the 15 groups in the table). For an encoder, the first kind with `Mn` is the natural choice.

The script is [`validation/measurement_filter.py`](../validation/README.md#comparing-the-two-filters).

## What it costs

These are the best designs for the motor at 5 ms, with peaks of at most 1.4:

| `noise` | Load error, filter on the derivative | Load error, filter on the measurement | Jump, derivative | Jump, measurement |
|---|---|---|---|---|
| 1 | 3.94 | 2.24 | 0.96 | 1.4 |
| 2 | 1.56 | 1.04 | 1.9 | 2.4 |
| 4 | 0.618 | 0.481 | 3.6 | 4.3 |
| 6 | 0.363 | 0.306 | 5.3 | 6.3 |
| 10 | 0.189 | 0.174 | 8.6 | 9.6 |
| 20 | 0.0803 | 0.0819 | 16 | 15 |
| 30 | 0.0500 | 0.0532 | 23 | 18 |

Sampling faster also lowers the load error for the same `noise`, if each sample has the same noise. With the filter on the measurement and `noise=6`, it is 0.51 at 10 ms, 0.31 at 5 ms, 0.17 at 2 ms and 0.11 at 1 ms.

## The method

The search is that of Part 3: over Ti, Td and Tf, with the allowed gains found for each. Three things differ.

- **The gain has no simple cap.** The noise depends on the whole loop, so for each Ti, Td and Tf the code looks for the highest gain in the allowed range that meets the limit.
- **Starts that differ only in a fast filter count as one.** If the noise is far below its limit, all fast filters give nearly the same design, and they would crowd out the starts with a slow filter. For one plant with a light resonance that made the load error 16% higher.
- **With the filter on the measurement, each light resonance of the plant has its own starts.** Their filter is about as slow as the resonance. It turns the loop's phase there so far that the resonance does no harm, and that often allows more gain. Without these starts, the load error for four of our 240 random plants was 6% to 61% higher.

`noise` and `H2` limit the gain for any plant, also for one with as many zeros as poles. So no plant is refused for lack of a limit.

### Comparison with published designs

Table 1 of [5, paper IV] lists three designs for 1/(s + 1)⁴ with peaks of 1.4 and the filter on the measurement. We asked for the same H2 norm:

| H2 norm of the published gains | Their load error | Ours |
|---|---|---|
| 3.30 | 3.47 | 3.42 |
| 1.60 | 4.11 | 4.02 |
| 0.703 | 5.38 | 5.18 |

Our formulas give the published load errors and norms for the published gains, within 1%. The gains are printed with two or three digits.

We couldn't use Table 1 of [13]. With its printed gains the peaks are 1.7 to 2.4, not 1.4 as the paper asks.

### Comparison with a separate search

We compared the search with the separate one of Part 3 again, on the same kind of random plants, each with a random limit:

| Limit | Filter on the | Plants | Designs | The separate search was better by more than 1% |
|---|---|---|---|---|
| `noise` | derivative | 240 | 229 | 3 |
| `noise` | measurement | 240 | 229 | 1 |
| `H2` | measurement | 240 | 227 | 0 |
| `noise` | measurement | 240 others | 223 | 1 |

- Every design is stable, and the limits hold within 0.2%. Where there is no design, the separate search found none either.
- The first three rows use the same 240 plants. We improved the search after it did badly on some of them: that is where the starts beside light resonances come from. So the last row has 240 plants that we hadn't tried before.
- In the first three rows, one unstable plant accounts for two of the four cases. There the separate design has a third of the load error, but its peak is 0.2% above the limit. With that limit our search finds the same design. So close to the lowest possible peak, the load error depends very strongly on the limit.
- For another unstable plant the load error was 36% lower, and 12% lower when both had the same limits. For the last one, with a notch, it was 1% lower.
- Among the new plants, the one case has a zero in the right half-plane. Our search returned a PI, and the separate one found a PIDF with 12% less load error. Its filter is about as slow as the loop itself, and none of our search's starts leads there.

The script is [`validation/random_plants.py`](../validation/README.md#comparing-the-search-with-a-separate-one).

# Part 5: SIMC and AMIGO

`pidtune` searches for the best design. A tuning rule instead computes the gains from a simple model of the plant with a few formulas. Two rules are widely published and used, and the package has both, to compare with and to teach from:

- `rtcbook.simc(P, kind, tau_c=None)`: Skogestad's SIMC rules [18], with the improved iSIMC rules of Grimholt and Skogestad [20] as an option. Its one knob is `tau_c`, the closed-loop time constant.
- `rtcbook.amigo(P, kind)`: Åström and Hägglund's AMIGO rules [21, ch. 7]. They have no knob, because they were fitted at one level of robustness.

## How to use them

```python
C = rtcbook.simc(P, "PI")                     # tau_c = theta, "tight control"
C = rtcbook.simc(P, "PIDF", tau_c=0.5)        # tau_c in seconds: slower and more robust
C = rtcbook.simc(P, "PIDF", T=0.005)          # a program: half a sample of delay
C = rtcbook.simc(P, "PI", delay=1.0)          # the plant P(s) e^(-s)
C = rtcbook.simc(P, "PID", improved=True)     # iSIMC
C = rtcbook.amigo(P, "PI")
C = rtcbook.amigo(P, "PIDF", T=0.005)         # filter on the measurement, as AMIGO has it
print(C.report())
```

Both return a `TunedPID`, as `pidtune` does, with the same checks and report. `C.model` is the simple model the rule used, and `C.rule` is `"SIMC"` or `"AMIGO"`. For Skogestad's example E1, `simc(1 / ((s + 1) * (0.2 * s + 1)), "PI").report()` begins:

```text
Asked for a PI by SIMC, got a PI.
Model: k 1, theta 0.1, tau1 1.1 (Skogestad's half rule; the rule assumes this model)
Load error (IAE) 0.1455, crossover 4.251 rad/s, phase margin 46.5°, Ms 1.56, Mt 1.28, stable
```

- **Give a delay as `delay`**, not as a Padé approximation inside `P`. The rules reduce the plant by its poles and zeros, and they would count a Padé factor as a lag and a zero. If `P` has zeros in the right half plane that mirror some of its poles, as a Padé factor does, both functions warn and suggest `delay`.
- **The checks use the full plant**: `P` with a Padé approximation of order 8 of `delay` and, with `T`, the program. So the report says what the rule's design does on your plant, not on its model.
- **Without `delay` or `T`, the model's delay comes from the plant's smallest lags alone**, and the design is as fast as they allow. For 1/((s + 1)(0.5s + 1)(10⁻⁶s + 1)), AMIGO's PID has a crossover of 4.9·10⁵ rad/s and Kp 4·10¹⁰. The report then has a note that suggests `T`. A zero in the right half plane adds a delay of the plant's own, so it gets no note, and neither does SIMC with `tau_c` given, which then sets the speed.
- **Both refuse** plants outside their rules: unstable poles, more than two integrators (one for AMIGO), complex poles or zeros for SIMC, and a step response that isn't essentially monotone for AMIGO. The error suggests `pidtune` where it can help. With three or more integrators and no zeros, no PID can stabilize the plant, because the closed loop's characteristic polynomial lacks the term in s³, and the error says so.

## The model and how the plant is reduced to it

Each rule assumes a model with a gain, a delay and one or two lags. Each source also says how to get that model from a plant, and the rule is only as good as that step. So the functions take the full plant and reduce it by the source's own procedure. The reductions are public, so that a model can be checked against a textbook:

- **`rtcbook.tuning.half_rule(P, order, tau_c=None, delay=0, T=None)`** is Skogestad's half rule [18, eqs. 10–12]. It keeps the largest lags, one for a PI and two for a PID, and counts an integrator as a lag that is always kept. Half of the largest lag that is left out goes to the delay θ and half to the smallest lag kept. The smaller lags, the delay, half a sample period, and the zeros in the right half plane add to θ. A zero in the left half plane is first cancelled against a nearby lag by rules T1 to T3 [18, eq. 12], with τc in place of θ, as Skogestad and Grimholt corrected them [19, eq. 5.15].
- **`rtcbook.tuning.step_model(P, delay=0, T=None)`** is the 63% rule on the step response [21, section 2.7]. L is where the steepest tangent crosses the starting level, and L + T is when the response reaches 63% of its final value. An integrating plant gets Kv, the steepest slope, and L, where that tangent crosses zero. The response is computed exactly with the matrix exponential, so a delay only shifts it. The model also has α, the monotonicity index of eq. 7.1 [21], for which AMIGO's rules hold if it is at least 0.8.

The reduction matters. SIMC's PI on 1/(s + 1)⁴ has Ms 1.46 with the half rule's model (θ 2.5, τ1 1.5), and 1.99 with the 63% rule's (L 1.43, T 2.93). The 63% rule puts less of the plant into the delay, so the rule is bolder than it should be.

**Two consistent models.** Rules T1 to T3 depend on θ, and θ depends on them, so the half rule is solved by iteration. For some plants two values of θ are consistent. Skogestad's E12, (6s + 1)(3s + 1)/((10s + 1)(8s + 1)(s + 1)) with a delay of 0.3, has θ 0.3, as his Table 4 gives, and θ 0.8. His E6 has θ 1.19, as the corrected table gives, and 0.014. No one starting point reproduces both rows. `half_rule` starts from the model without the zeros' approximations, which finds the larger, more cautious θ. E6 then matches the table. E12 gets θ 0.8 and a slower design. With `tau_c` given, rules T1 to T3 use it and there is one answer: E12 with `tau_c=0.3` gives Table 4's model.

**No consistent model.** For some plants with two or more zeros in the left half plane, no θ is consistent, and the iteration cycles. For (s + 1)(2s + 1)/((20s + 1)(10s + 1)(0.2s + 1)) with a delay of 0.5, θ = 0.5 in rules T1 to T3 gives a model with θ 0.6, and θ = 0.6 gives one with θ 0.5. `half_rule` then takes the model with the largest θ of the cycle. In a random search over 200,000 plants with one to four such zeros, 159 cycled.

**Repeated roots.** `np.roots` returns a root of multiplicity m as m copies scattered by about ε^(1/m) of its size: 10⁻⁸ for a double root, 10% for m = 10. The half rule needs the root itself, so copies are replaced by their mean. Roots count as copies of one if they are linked by gaps of less than 25%, scatter by less than 20 ε^(1/m), and, for m of 3 or more, lie around their mean as a nearly regular polygon, as copies do: the sum of the squares of their offsets from the mean is less than half the sum of their squared sizes. Distinct real roots fail this last test, however close they are. A group that fails is cut at its widest gap, and each part is tried again. So 1/(10s + 1)(s + 1)ᵐ(0.1s + 1) gives the exact model for m up to 10, and nine distinct lags from 0.8 to 1.2 stay distinct. Near other roots, `np.roots` computes a repeated root less accurately. For a high multiplicity, it returns the root and its neighbors within about 20% as one cloud. Then the group's mean keeps the cloud's sum, but not its parts. In 4,000 random plants, each with a lag repeated 2 to 8 times and one to three lags 3 to 30% from it, the half rule's model was off by less than 0.6% in 90% of them, by 8.5% at the 99th percentile, and by 18% at worst. The grouping of 0.8.0 had 15%, 21% and 25%.

## SIMC

The settings are in series form, `Kc (1 + 1/(τI s)) (τD s + 1)` [18, Table 1, eqs. 23–27]:

| Model | Kc | τI | τD |
|---|---|---|---|
| first order, k e^(−θs)/(τ1 s + 1) | τ1/(k (τc + θ)) | min(τ1, 4 (τc + θ)) | – |
| second order | the same | the same | τ2 |
| integrating, k' e^(−θs)/s | 1/(k' (τc + θ)) | 4 (τc + θ) | – |
| integrating with a lag | the same | the same | τ2 |
| double integrating, k'' e^(−θs)/s² | 1/(4 k'' (τc + θ)²) | 4 (τc + θ) | 4 (τc + θ) |
| pure delay, k e^(−θs) | an integrator, Ki = 1/(k (τc + θ)) | | |

They are converted to the package's parallel form [18, eqs. 35–38]: Kp = Kc (τI + τD)/τI, Ki = Kc/τI and Kd = Kc τD.

- **`tau_c`** is in seconds, as published. The default is θ, which Skogestad calls tight control [18, eq. 28]. A larger `tau_c` gives a slower loop that is more robust and less noisy: `tau_c=2 * C.model.theta` doubles it.
- **A PID** comes from the model of second order. Skogestad advises derivative action only if τ2 is above θ, roughly [18, section 6.6], but his own Table 4 has PIDs with τ2 ≤ θ, so the rule gives a PID whenever one is asked for, and the report notes when τ2 ≤ θ. A model with one lag has τD = 0, so a PID becomes a PI, with a warning.
- **A large τ2.** If τ2 is above 4 (τc + θ), a PID uses the double-integrating rule instead, with k'' = k/(τ1 τ2), or k'/τ2 for an integrating model, as Grimholt and Skogestad recommend [20, p. 45, footnote 4]. The second-order rule then has τI = 4 (τc + θ), shorter than both lags, and a Ki that is far too low. There is no jump at the switch: at τ2 = 4 (τc + θ) both rules give the same controller. The course's motor is such a plant: its lag of 2 s is hundreds of times θ.
- **iSIMC** (`improved=True`) adds θ/3 to τ1 for a PI, and to τD for a PID [20, eqs. 15–17 and 26–28]. A plant with one lag then gets a PID with τD = θ/3. On a pure delay, iSIMC's PID has no derivative part in parallel form: it is the PI Ki (θ/3 + 1/s), and comes back as one. It is off by default, because the paper itself calls the original rule the better choice for most of industry [20].
- **The tests** reproduce Table 4 of [18] (20 rows, plus 4 whose printed settings or Ms differ from what the rule gives, tested at the rule's values), the special cases of its Table 3, and Tables 2 to 4 of [20], with Ms computed on the full plants: the gains within 1% and Ms within 0.01.

## AMIGO

AMIGO's rules were fitted to the designs that maximize the integral gain under a robustness limit (MIGO), over a batch of 134 plants, at a combined sensitivity of M = 1.4 [21, ch. 7]. They were first published in [22] for a PI and [23] for a PID. The limit is stricter than Ms = Mt = 1.4. On the same batch, the package's AMIGO PIs land at Ms 1.2 to 1.5, and its PIDs at 1.3 to 1.8 (see below). The gains are K, Ti and Td of the parallel form, so Kp = K, Ki = K/Ti and Kd = K Td.

- **PI:** eq. 7.5 on the first-order model, or eq. 7.6 on the integrating one. For τ = L/(L + T) below 0.1, eq. 7.5 makes Ti too long, and the function warns.
- **PID, τ ≥ 0.3:** eq. 7.7, or eq. 7.8 on the integrating model. Eq. 7.8 is printed as K = 0.45/Kv, which has the wrong units; the limit of eq. 7.7 and Garpinger [5, eq. 4.12] give 0.45/(Kv L), which the package uses. For 0.3 < τ < 0.5, M can be up to 15% above its target [21, p. 235], and the function warns.
- **PID, τ < 0.3:** there eq. 7.7 is conservative [21, p. 235], so the function uses the rule for a second-order model with a delay, eqs. 7.13 to 7.15. The book asks for "improved process models" for it and names no procedure; the package takes the half rule's model of second order. Where the half rule can't reduce the plant (complex poles), or its model has no delay (a plant of exactly second order), the function uses eq. 7.7 and warns that it is conservative.
- **The course's motor shows why.** It is an integrator with a 2 s lag, so τ is 0. Eq. 7.8 on its 63% model, which puts the lag into L, gives a PID with Ki = 1.7e-5. Eq. 7.15 on the half rule's model gives the design in the table below.
- **The setpoint weight b** that AMIGO recommends is in the notes: b = 1 for a PI with τ > 0.3 [21, p. 230], and for a PID b = 0 for τ ≤ 0.5 and 1 above [21, eq. 7.9]. The package's controllers act on the error, so it isn't applied. It changes neither the load response nor the robustness.
- **The tests** reproduce the gains of Examples 7.1 to 7.3 and 7.5 of [21] and Garpinger's example [9, section 3.1] from the book's rounded model parameters, and the robustness of the designs on the full plants. They use the corrected values of three misprints: eq. 7.8's K, the SOTD row of Table 7.3 (Ti 2.273 and Td 1.151, not 2.17 and 1.32), and the PI of Table 7.4 (Ti 0.367, not 0.360).

## What both do

- **A PIDF** has the filter Tf = Td/N with N = 10, where Td = Kd/Kp of the rule without the filter. AMIGO's book allows N from 2 to 20 [21, p. 251], and Grimholt and Skogestad give a derivative-gain ratio of 5 to 10 [20]. `N` is an argument, and must be more than 1.
  - **AMIGO's PIDF** has the filter on the measurement, `filter="measurement"`, which is the second-order filter of eq. 7.18 [21] exactly.
  - **SIMC's PIDF** has the filter on the derivative. Skogestad's series controller with the filter on the series lead is converted exactly: Kp = Kc (τI + τD − Tf)/τI, Ki = Kc/τI and Kd = Kc τD − Kp Tf.
  - **Why not SIMC's series τD.** Skogestad filters the series τD. On a lag-dominant plant like the motor, τD is the plant's 2 s lag, so τD/10 would be a 0.2 s filter, which makes the loop very slow. The parallel Td keeps the filter at the loop's speed, as AMIGO and the textbooks do.
- **The filter's lag counts in the model.** Tf/2 is added to the delay and to the smallest lag kept, by the half rule, and the rule is solved again for the Tf that fits. AMIGO does this [21, p. 252]; for SIMC it is the same half rule applied to the filter. Without it, SIMC's PIDF on the motor at 5 ms has a peak of 3.0.
  - **How Tf is found.** On a lag-dominant plant Td is many times the delay: about 14 L for AMIGO's eq. 7.15, and 4θ for SIMC's double-integrating rule. So Tf/2 feeds back into the delay with a gain of about 7/N or 2/N, and a plain iteration converges slowly or not at all. The package doubles Tf until the rule's Td/N falls below it, then uses Brent's method. If no Tf up to 2²⁰ times the first guess fits, it refuses and asks for a larger N.
  - **When the filter sets the delay.** If Tf/2 is more than the plant's own delay, the report notes that a larger N gives a faster loop. If it makes the rule's delay more than 4 times the plant's own, the function warns. With `tau_c` given, SIMC's loop has the speed 1/(τc + θ), so the filter is weighed against τc + θ instead. AMIGO's PIDF on the motor gets the note: its Tf/2 is 1.9 times the 2.5 ms of the hold. With N = 20 its Ki is 7 times larger, at Ms 1.47 instead of 1.65.
- **`T`** adds half a sample to the delay of the model, as the half rule does for a sample period [18]. The checks then analyze the program, as `pidtune` does, and a `"PID"` with `T` is refused.
- **The global checks always run.** An unstable closed loop raises an error that gives the rule's gains. A peak above 2 warns, and a program less robust than the design is noted, as with `pidtune`.

## The course's motor at 5 ms

The motor of `rtcbook.parameters("T1a")` with a program at T = 5 ms. Ms is the higher peak of S and T for the program, and the last column is how far one encoder count, 2π/2048 rad, moves the output.

| | Kp | Ki | Kd | Crossover (rad/s) | Ms | Load error | mV per count |
|---|---|---|---|---|---|---|---|
| `pidtune(P, "PIDF", T=0.005)` | 0.754 | 8.00 | 0.104 | 38.8 | 1.40 | 0.234 | 31 |
| `simc(P, "PIDF", T=0.005)` | 32.8 | 673 | 0.379 | 166 | 2.35 | 0.00149 | 416 |
| `simc(P, "PIDF", tau_c=0.00625, T=0.005)`, twice the θ above | 13.6 | 179 | 0.244 | 107 | 1.77 | 0.0056 | 211 |
| `amigo(P, "PIDF", T=0.005)` | 1.05 | 8.78 | 0.101 | 37.5 | 1.66 | 0.163 | 22 |

- **SIMC's τc = θ** is tight control. With the double-integrating rule, its load error is a 157th of `pidtune`'s, at a peak of 2.35, so it warns. It ignores the encoder: one count moves its output by 0.42 V. Twice that τc gives a peak of 1.77 and 0.21 V per count, with 3.8 times the load error, because Ki = Kc/τI falls with the cube of τc + θ for a double integrator.
- **`pidtune`'s design** has the lowest peak, because its default limits the peaks to 1.4, and its filter pole sits at 3 times the crossover. At SIMC's peak and noise, `pidtune` does better than SIMC (below).
- **AMIGO's design** is close to `pidtune`'s at a higher peak, 1.66, which is a little above the 15% over 1.4 that the book reports for the rule over its batch. The motor isn't in that batch.

## How they compare with the least load error

`validation/rules.py` tunes the 134 processes of Garpinger's batch [11] by each rule, as PI and PID, and judges every design with the process's exact delay. Its load error is compared with the least that any design of that type can have with the same peaks, the higher of the design's Ms and Mt, which `pidtune(L, kind, Ms=...)` finds. The optimum is found with a Padé approximation of order 6, or of order 12 if its exact peaks are more than 0.1% over the limit. If they still are, `pidtune` is asked for a limit lower by the excess until they are not. So every optimum meets its limit with the exact delay. The script writes out the processes itself and uses no numbers from the report.

| Rule | Designed | Ms | Load error over the least at the same peaks: median | worst |
|---|---|---|---|---|
| SIMC PI | 124 | 1.39–1.94 | 1.07 | 1.76 |
| iSIMC PI | 124 | 1.38–1.94 | 1.04 | 1.80 |
| AMIGO PI | 134 | 1.21–1.49 | 1.01 | 1.54 |
| SIMC PID | 124 | 1.39–2.35 | 1.71 | 3.4 |
| iSIMC PID | 124 | 1.36–2.35 | 1.75 | 3.0 |
| AMIGO PID | 134 | 1.30–1.83 | 1.20 | 5.2 |

The medians by family, for the same comparison:

| Rule | P1 | P2 | P3 | P4 | P5 | P6 | P7 | P8 | P9 |
|---|---|---|---|---|---|---|---|---|---|
| SIMC PI | 1.29 | 1.02 | 1.08 | 1.22 | 1.05 | 1.05 | 1.03 | 1.08 | – |
| iSIMC PI | 1.16 | 1.02 | 1.11 | 1.00 | 1.04 | 1.05 | 1.07 | 1.02 | – |
| AMIGO PI | 1.00 | 1.00 | 1.00 | 1.02 | 1.00 | 1.25 | 1.01 | 1.01 | 1.02 |
| SIMC PID | 1.63 | 1.43 | 1.96 | 1.62 | 1.41 | 1.80 | 1.78 | 1.13 | – |
| iSIMC PID | 1.33 | 1.25 | 1.86 | 1.34 | 1.43 | 1.77 | 1.82 | 1.18 | – |
| AMIGO PID | 1.10 | 1.08 | 1.62 | 1.17 | 1.13 | 1.64 | 1.17 | 1.16 | 3.46 |

- **For a PI, the rules come close to the best** a PI with the same robustness can do: the median is within 7% for all three. AMIGO is closest, as it should be: its rules were fitted to designs that maximize the integral gain under a limit on robustness [10], and for a PI that is nearly the same as the least load error.
- **For a PID, they leave much on the table.** The median SIMC PID has 1.7 times the least load error at its own peaks. The worst, 3.4 times, are on P1 with T = 8 to 50: a plant with one lag gets SIMC's PI (τD = 0), which is compared here with the best PID.
- **The double-integrating rule matters.** On lag-dominant plants, P2 with T = 100 to 500 and P7 with L1 = 0.01, SIMC's PIDs are 1.78 times the optimum. With Table 1's second-order rule alone they would be 13 to 61 times, because τI = 4 (τc + θ) is far shorter than both lags and Ki is then about 70 times below the optimum's. That is why the package applies Grimholt and Skogestad's switch [20, p. 45, footnote 4].
- **AMIGO's PID on P9** (complex poles) uses eq. 7.7, as the function warns, and is 3.5 times the optimum (5.2 at worst). SIMC refuses those ten plants.
- **No design of a rule has less load error than the optimum** at its own peaks: the smallest ratio is 1.000. So the search finds the optimum here too, and this is a check of it as well.
- For 4 of the 764 optima (P2 with T = 0.02 and 0.05, PID), `pidtune` was asked for a limit up to 2.4% lower, so that the peaks with the exact delay met the limit.
- The whole batch takes about 4 minutes with 4 jobs on an M-series Mac.

**The trade-off of τc.** With `--sweep`, the script varies τc from θ/2 to 3θ on four processes and the motor, and compares each design with the optimum at its own peaks:

- For a PI on e^(−s)/(s + 1) (P1, T = 1), SIMC is within 1% of the optimum for τc ≥ θ, and within 7% at θ/2.
- For a PI on e^(−s)/(10s + 1), it is 1.5 to 1.8 times the optimum, for every τc. SIMC's τI is 6 to 10 there, and the optimum's about half of that.
- For a PID on 1/(s + 1)⁴ (P4), SIMC is 1.55 to 1.8 times the optimum, iSIMC 1.34, and AMIGO 1.63.
- **On the motor at 5 ms**, the PIDFs are compared at the same peak and also at the same random noise (`noise`), with the same kind of filter. Without that, a rule's faster filter would beat `pidtune`'s PIDF, whose filter pole is tied to 3 times the crossover. SIMC is then 1.5 to 2.0 times the optimum, and AMIGO 1.70 times.

The saved results, with the frontier of the least load error at peaks of 1.2 to 2 and above for each swept plant, are for the paper's figures.

# Limits

- The plant must be continuous-time, with one input and one output. Replace a delay with a Padé approximation (`control.pade`). For the delay of the sampling, `T` does that.
- `T` describes a program that converts C with Tustin's method and holds its output between samples. A `"PID"` without a filter can't run that way: it would have a pole at z = −1. Ask for a `"PIDF"`.
- All modes design for load disturbances and robustness. The response to a step in the reference can overshoot.
- It refuses a plant with a pole on the imaginary axis (other than s = 0) or to its right that one of its own zeros cancels. No controller can make that loop stable.
- Pass a state-space model as it is. Converting it with `control.tf` first can lose accuracy, above all for a plant with a low gain.
- Only designs with positive gains are considered. For a plant with a negative gain, tune −L and change the sign of the gains.
- With `wc` and `Ms`, a PIDF takes about a second. Without `wc`, a PI takes less than a second and a PIDF a few seconds. A plant with several light resonances, or a very sharp one (a damping ratio of 0.001, say), can take 10 seconds or more, and up to about a minute with a limit on the noise, above all if there is no design and the error has to say which limit works.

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
14. Romero Segovia, V., Hägglund, T. & Åström, K. J. (2014). [Design of measurement noise filters for PID control](https://skoge.folk.ntnu.no/prost/proceedings/ifac2014/media/files/1486.pdf). *IFAC Proceedings Volumes* 47(3), 8359–8364. [doi:10.3182/20140824-6-ZA-1003.01486](https://doi.org/10.3182/20140824-6-ZA-1003.01486)
15. Karimi, A., Garcia, D. & Longchamp, R. (2002). PID controller design using Bode's integrals. *Proceedings of the American Control Conference*, 5007–5012. [doi:10.1109/ACC.2002.1025459](https://doi.org/10.1109/ACC.2002.1025459)
16. Karimi, A., Kunze, M. & Longchamp, R. (2007). Robust controller design by linear programming with application to a double-axis positioning system. *Control Engineering Practice* 15(2), 197–208. [doi:10.1016/j.conengprac.2006.06.002](https://doi.org/10.1016/j.conengprac.2006.06.002)
17. Gulgonul, S. (2025). IAE optimized PID tuning with phase margin and crossover frequency constraints. [arXiv:2506.00923](https://arxiv.org/abs/2506.00923)
18. Skogestad, S. (2003). Simple analytic rules for model reduction and PID controller tuning. *Journal of Process Control* 13(4), 291–309. [doi:10.1016/S0959-1524(02)00062-8](https://doi.org/10.1016/S0959-1524(02)00062-8)
19. Skogestad, S. & Grimholt, C. (2012). The SIMC method for smooth PID controller tuning. Chapter 5 of *PID Control in the Third Millennium*, Springer, 147–175. [doi:10.1007/978-1-4471-2425-2_5](https://doi.org/10.1007/978-1-4471-2425-2_5)
20. Grimholt, C. & Skogestad, S. (2018). Optimal PI and PID control of first-order plus delay processes and evaluation of the original and improved SIMC rules. *Journal of Process Control* 70, 36–46. [doi:10.1016/j.jprocont.2018.06.011](https://doi.org/10.1016/j.jprocont.2018.06.011)
21. Åström, K. J. & Hägglund, T. (2006). *Advanced PID Control*. ISA, Research Triangle Park, NC.
22. Hägglund, T. & Åström, K. J. (2002). Revisiting the Ziegler–Nichols tuning rules for PI control. *Asian Journal of Control* 4(4), 364–380. [doi:10.1111/j.1934-6093.2002.tb00076.x](https://doi.org/10.1111/j.1934-6093.2002.tb00076.x)
23. Åström, K. J. & Hägglund, T. (2004). Revisiting the Ziegler–Nichols step response method for PID control. *Journal of Process Control* 14(6), 635–650. [doi:10.1016/j.jprocont.2004.01.002](https://doi.org/10.1016/j.jprocont.2004.01.002)
