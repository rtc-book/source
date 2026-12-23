# rtcbook

Python helpers for *An Introduction to Real-Time Computing for Mechanical Engineers* ([rtcbook.org](https://rtcbook.org)). The package holds the book's motor parameter sets, a loader for the book's MATLAB `.mat` data files, a PI/PID/PIDF tuner, and a writer for the C headers of the book's biquad controllers.

## Install

```
pip install rtcbook
```

## Parameters

`rtcbook.parameters(system="T1a", *, examples=False)` returns the parameters of a target system as read-only attributes.

```python
import rtcbook

p = rtcbook.parameters("T1a")
print(p.J, p.Km)       # 1.1e-05 0.0698
print(p.doc["J"])      # Total inertia in kg-m^2
print(p.source)        # where the values come from
p.as_dict()            # {"Ka": 0.06, ...}
```

With `examples=True` the function returns the parameter set the book's worked examples were computed with, which differs from the current set in `J`.

```python
p = rtcbook.parameters("T1a", examples=True)
```

## Loading .mat files

`rtcbook.loadmat(path)` reads a `.mat` file. Variables are available as attributes and as keys. Values convert as follows:

- 1-by-1 double values become Python floats; integer classes become ints.
- Character arrays become `str`.
- Vectors become 1-D numpy arrays.
- Structs become nested objects (`MatData`); struct arrays become arrays of them.

```python
d = rtcbook.loadmat("Lab7.mat")
d.p.J          # field of a struct
d["wJ"]        # vector as a numpy array
"Kp" in d      # True if the file has Kp
d.keys()
```

## Tuning a PID controller

The tuner is the package [pidtuner](https://github.com/ricopicone/pidtuner) (`python-pidtuner` on PyPI), which `pip install rtcbook` installs too. `rtcbook.pidtune` is `pidtuner.pid_tune` under the name the book uses, and `rtcbook.simc`, `rtcbook.amigo` and `rtcbook.PID` are pidtuner's. Its warnings and error messages call the tuner `pid_tune`; `rtcbook.pid_tune` is the same function. The names of `rtcbook.tuning` still work.

`rtcbook.pidtune()` designs a controller for the continuous loop `L` (plant times sensor). `kind` is `"PI"`, `"PID"` or `"PIDF"` (a PID with a filtered derivative). There are three ways to use it:

- `pidtune(L, kind, wc, pm=60)`: the loop crosses 0 dB at `wc` rad/s with a phase margin of `pm` degrees.
- `pidtune(L, kind, wc, Ms=1.4)`: the controller has the least load error (IAE) that is possible with a crossover at `wc` and a robust loop. The peaks of the sensitivity functions S and T are at most `Ms`.
- `pidtune(L, kind, Ms=1.4)`: the same, and the search also finds the best crossover. You can also limit the measurement noise in the output.

If a program will run the controller, give its sample period in seconds as `T`, in any of them.

### With a crossover

```python
import control as ct
import numpy as np
import rtcbook

p = rtcbook.parameters("T1a", examples=True)
GP = ct.tf([p.Ka * p.Km], [p.J, p.B, 0])   # motor position from voltage
C = rtcbook.pidtune(GP, "PIDF", 50)        # crossover at 50 rad/s, 60 degree margin
print(C)
print(C.report())
T = ct.feedback(C.tf * GP, 1)              # C.tf is the controller's transfer function
```

This prints:

```text
PIDF: Kp = 1.42772, Ki = 3.85786, Kd = 0.127377, Tf = 0.00666667
Asked for a PIDF, got a PIDF: the controller must add 59.4° at 50 rad/s.
Crossover 50 rad/s, phase margin 60.0°, Ms 1.25, Mt 1.19, stable
The loop goes unstable if its gain falls by a factor of 22.2.
Fast noise: a sudden measurement error of 1 moves the output by 20.5 (Mn)
Note: Åström (2002) gives about 50° as the most lead to expect from derivative action, and this needs 59.4°; watch the measurement noise
Method: two equal zeros (Ti = 4 Td), filter pole at 3 wc
Sources: Åström & Hägglund (1984), eqs. 9-12; Ziegler & Nichols (1942)
```

- If the type you ask for can't give the margin at `wc` but a simpler one can, you get the simpler one and a warning.
- If no type can, the `ValueError` says why.
- A warning also tells you when the peak sensitivity Ms is above 2, which means the loop is sensitive to errors in the plant model.
- `C.phase_margin`, `C.Ms`, `C.Mt`, `C.Mn`, `C.gain_up`, `C.gain_down` and `C.crossovers` hold the numbers in the report, and `C.references` the publications.
- `placement="fixed-ratios"` uses the rule of rtcbook 0.2.0: the integral zero is at `wc/10`. The default makes the two zeros equal.

### The least load error at a crossover

The design above follows a fixed rule. It is simple, but it can leave much load error. If you give `Ms` too, the tuner looks for the best design at your crossover:

```python
C = rtcbook.pidtune(GP, "PIDF", 50, T=0.005)          # load error 1.54, margin 60.0°
C = rtcbook.pidtune(GP, "PIDF", 50, T=0.005, Ms=1.4)  # load error 0.418, margin 60.2°
```

- `Ms` limits the peaks of S and T, which is another way to ask for a robust loop. It guarantees a phase margin: at least 49° for 1.2, 42° for 1.4, 36° for 1.6 and 29° for 2. The report gives the margin that came out.
- If you also want a certain margin, give `pm` too. With `Ms` it is a minimum: `pidtune(GP, "PIDF", 50, pm=60, Ms=1.4)`.
- If you would rather think in margins only, use `pidtune(GP, "PIDF", 50, pm=60, placement="least-error")`. The peaks are then at most 2.
- From `2 * wc` up, the loop gain is at least 3 dB down, so `wc` stays the real crossover.
- If the loop gain doesn't fall to zero at high frequency, it ends at `1 - 1/Ms` or less. Then a small extra delay can't break the limit. This matters mostly for a PID without a filter.
- A PI gains little from this, because the crossover and the margin leave it no free parameter.
- If no design meets the limits, the `ValueError` says why, and suggests an `Ms` or a `pm` if it found one that works.

### Without a crossover

What limits the gain of a loop is usually a delay, so the tuner must know about it. Here it is the delay of the sampling, which comes from `T`: the controller's output is held for a sample, and that delays it by half a sample on average.

```python
C = rtcbook.pidtune(GP, "PIDF", T=0.005)   # a program that runs every 5 ms
print(C)
print(C.report())
```

This prints:

```text
PIDF: Kp = 0.753808, Ki = 8.00044, Kd = 0.104057, Tf = 0.00859887
Asked for a PIDF with peaks of S and T of at most 1.4, got a PIDF.
Load error (IAE) 0.2341, crossover 38.76 rad/s, phase margin 55.3°, Ms 1.40, Mt 1.40, stable
The loop goes unstable if its gain rises by a factor of 9.32 or falls by a factor of 4.16.
Fast noise: a sudden measurement error of 1 moves the output by 10.1 (Mn is 12.9)
Random noise: its rms in the output is 12 times that in the measurement, at T = 0.005 s
Method: least IAE with the Nyquist curve outside the Ms and Mt circles, filter pole at 3 wc
Sources: Garpinger & Hägglund (2008); Garpinger (2009), chapter 4
```

- A higher `Ms`, up to 2, gives a faster loop that is less robust.
- `C.iae` is the load error. Designs with a given crossover have it too, so you can compare the two.
- With `T`, the peaks of S and T are at most `Ms` for the real program too, with the controller converted by Tustin's method. With a given crossover, the tuner checks the program and tells you if it is less robust than the design.
- If your loop has another delay, put it in `L` with `control.pade`.
- `T` doesn't go with a `"PID"`. Without a filter it can't run as a program, so ask for a `"PIDF"`.
- If the plant doesn't limit the gain, or no design is robust enough, the `ValueError` says what to change.

### Less measurement noise (optional)

The controller also reacts to errors in the measurement, so its output is never quite still. You don't have to do anything about that, but you can if the output jumps too much:

1. Look at the line "Fast noise" in the report. The design above moves the output by 10.1 V for a sudden error of 1 rad. One count of the motor's encoder is 2π/2048 = 0.00307 rad, so it moves the output by 31 mV.
2. If that is too much, ask for a lower `Mn` than the report gives. Here it is half:

```python
C = rtcbook.pidtune(GP, "PIDF", T=0.005, Mn=7)
print(C.report())
```

This prints:

```text
Asked for a PIDF with peaks of S and T of at most 1.4 and an Mn of at most 7, got a PIDF.
Load error (IAE) 0.3199, crossover 28.68 rad/s, phase margin 50.3°, Ms 1.40, Mt 1.40, stable
The loop goes unstable if its gain rises by a factor of 12.3 or falls by a factor of 5.9.
Fast noise: a sudden measurement error of 1 moves the output by 5.87 (Mn is 7)
Random noise: its rms in the output is 6.62 times that in the measurement, at T = 0.005 s
Method: least IAE with the Nyquist curve outside the Ms and Mt circles and Kp + Kd/Tf at most 7, filter found by the search
Sources: Garpinger & Hägglund (2008); Garpinger (2009), chapter 4; Šekara & Mataušek (2012), eq. 4; Garpinger (2015), eq. 3.12
```

One count now moves the output by 18 mV. The price is a higher load error, 0.320 instead of 0.234.

- If you already know how far the output may jump, divide that by the size of the error. For 50 mV per count, use `Mn=0.05 / (2 * np.pi / 2048)`. The program's jump is usually a little lower than that.
- With `Mn`, the search also finds the filter, so leave out `filter_ratio`. That can help even if the noise is fine: `Mn=C.Mn`, with the C of the first design, keeps the same number and lowers the load error from 0.234 to 0.152.
- `Mn` applies only without a crossover. `C.Mn` is the value of any design, also of one with a crossover.
- If a PIDF can't use the derivative part under your limit, you get a PI and a warning. If no design meets it, the `ValueError` gives an `Mn` that works, if there is one.
- [A primer on Mn](https://github.com/ricopicone/pidtuner/blob/main/docs/pid-tuning.md#a-primer-on-mn) explains the theory and what `Mn` doesn't cover. You don't need it to use `Mn`.

### Less random noise (optional)

`Mn` suits errors that come in steps, such as an encoder's counts. An analog sensor has random noise instead. For that, use the line "Random noise" in the same way: the first design's output has 12 times the noise of the measurement, so ask for less with `noise`.

```python
C = rtcbook.pidtune(GP, "PIDF", T=0.005, noise=6)                        # load error 0.363
C = rtcbook.pidtune(GP, "PIDF", T=0.005, noise=6, filter="measurement")  # load error 0.306
```

- `noise` needs `T`, because the noise in the output depends on how often the program samples.
- `filter="measurement"` gives another kind of PIDF, with a second-order filter on the whole measurement. It helps against random noise if the program samples fast, more than about 40 times the crossover frequency, or if the limit is strict. It doesn't help against jumps: for the same random noise, its jumps are usually larger.
- **That PIDF has another formula:** (Kp + Ki/s + Kd·s)/(Tf²s²/2 + Tf·s + 1). Don't put its gains into the formula of the other one. `print(C)` says which one it is, and `C.tf` is right for both. In the C header it has two biquads instead of one.
- `H2=...` instead of `noise` limits the H2 norm of C·S, the measure of noise in most papers. It needs no `T`, and only works with `filter="measurement"`. Use it to compare a design with published ones.
- [Part 4 of the method note](https://github.com/ricopicone/pidtuner/blob/main/docs/pid-tuning.md#part-4-a-limit-on-random-noise) explains the two measures and the filter.

### Tuning rules

`rtcbook.simc()` and `rtcbook.amigo()` tune by two published rules, Skogestad's SIMC and Åström and Hägglund's AMIGO. Each reduces the plant to the simple model its rule assumes, by the rule's own procedure, applies the formulas, and checks the result on the full plant. They return the same kind of result as `pidtune`, so you can compare the designs:

```python
C = rtcbook.simc(GP, "PIDF", T=0.005)                 # tau_c = theta: fast, Ms 2.32, so it warns
C = rtcbook.simc(GP, "PIDF", tau_c=0.00625, T=0.005)  # twice theta: slower, Ms 1.76
C = rtcbook.amigo(GP, "PIDF", T=0.005)                # no knob: Ms 1.65
print(C.model)                                        # the model the rule used
```

- Give a delay of the plant as `delay=`, not with `control.pade`: the rules would count a Padé factor as a lag and a zero, and they warn if they see one.
- `C.Ms` is the peak of the sensitivity in the report. Part 5's table gives the program's own peaks, which are a little higher.
- Both refuse plants their rules don't cover, such as unstable ones. The error suggests `pid_tune`, which is `pidtune`.
- [Part 5 of the method note](https://github.com/ricopicone/pidtuner/blob/main/docs/pid-tuning.md#part-5-simc-and-amigo) gives the formulas, the reductions and how the rules compare with `pidtune`.

### Sources

The design methods come from the literature: mainly Åström and Hägglund's 1984 paper on phase-margin tuning, Garpinger and Hägglund's 2008 paper on robust PID design, the 2007 paper of Karimi, Kunze and Longchamp on designs with a given crossover, the limits on measurement noise of Šekara and Mataušek (2012), Garpinger (2015) and Soltesz et al. (2017), and the tuning rules of Skogestad (2003) and Åström and Hägglund (2006). [How `pidtuner.pid_tune()` designs a controller](https://github.com/ricopicone/pidtuner/blob/main/docs/pid-tuning.md) gives each formula and its source, and compares the designs with published ones.

## Writing a controller to a C header

`rtcbook.tf2sos(Cd)` splits a discrete transfer function into second-order sections, and `rtcbook.sos2header(file, sos, name, T, comment)` writes them as a C array of `biquad` structures, in the same format as the book's MATLAB function `sos2header()`.

```python
Cd = ct.sample_system(C.tf, 0.005, method="tustin")
rtcbook.sos2header("myPIDF.h", rtcbook.tf2sos(Cd), "PIDF", 0.005, "PIDF position control")
```

## License

MIT.
