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

`rtcbook.pidtune()` designs a controller for the continuous loop `L` (plant times sensor). `kind` is `"PI"`, `"PID"` or `"PIDF"` (a PID with a filtered derivative). There are two ways to use it:

- `pidtune(L, kind, wc, pm=60)`: the loop crosses 0 dB at `wc` rad/s with a phase margin of `pm` degrees.
- `pidtune(L, kind, Ms=1.4)`: the controller has the least load error (IAE) that a robust loop allows. The peaks of the sensitivity functions S and T are at most `Ms`. With `Mn` you can also limit the measurement noise in the output.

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

### Without a crossover

What limits the gain of a loop is usually a delay, so the model must have one. Here it is half a sample period, because the controller's output is held for a sample.

```python
D = ct.tf(*ct.pade(0.005 / 2, 3))          # half a sample of 5 ms
C = rtcbook.pidtune(GP * D, "PIDF")
print(C)
print(C.report())
```

This prints:

```text
PIDF: Kp = 0.793987, Ki = 8.94996, Kd = 0.109457, Tf = 0.00819727
Asked for a PIDF with peaks of S and T of at most 1.4, got a PIDF.
Load error (IAE) 0.2158, crossover 40.66 rad/s, phase margin 55.5°, Ms 1.40, Mt 1.40, stable
The loop goes unstable if its gain rises by a factor of 8.92 or falls by a factor of 4.12.
Fast noise: a sudden measurement error of 1 moves the output by 14.1 (Mn)
Method: least IAE with the Nyquist curve outside the Ms and Mt circles, filter pole at 3 wc
Sources: Garpinger & Hägglund (2008); Garpinger (2009), chapter 4
```

- A higher `Ms`, up to 2, gives a faster loop that is less robust.
- `C.iae` is the load error. Designs with a given crossover have it too, so you can compare the two.
- If the plant doesn't limit the gain, or no design is robust enough, the `ValueError` says what to change.

### Less measurement noise (optional)

The controller also reacts to errors in the measurement, so its output is never quite still. You don't have to do anything about that, but you can if the output jumps too much:

1. Look at the line "Fast noise" in the report. The design above moves the output by 14.1 V for a sudden error of 1 rad. One count of the motor's encoder is 2π/2048 = 0.00307 rad, so it moves the output by 43 mV.
2. If that is too much, ask for a lower number with `Mn`. Here it is about half:

```python
C = rtcbook.pidtune(GP * D, "PIDF", Mn=7)
print(C.report())
```

This prints:

```text
Asked for a PIDF with peaks of S and T of at most 1.4 and an Mn of at most 7, got a PIDF.
Load error (IAE) 0.3184, crossover 28.73 rad/s, phase margin 50.2°, Ms 1.40, Mt 1.40, stable
The loop goes unstable if its gain rises by a factor of 12.3 or falls by a factor of 5.92.
Fast noise: a sudden measurement error of 1 moves the output by 7 (Mn)
Method: least IAE with the Nyquist curve outside the Ms and Mt circles and Kp + Kd/Tf at most 7, filter found by the search
Sources: Garpinger & Hägglund (2008); Garpinger (2009), chapter 4; Šekara & Mataušek (2012), eq. 4; Garpinger (2015), eq. 3.12
```

One count now moves the output by 21 mV. The price is a higher load error, 0.318 instead of 0.216.

- If you already know how far the output may jump, divide that by the size of the error. For 50 mV per count, use `Mn=0.05 / (2 * np.pi / 2048)`.
- With `Mn`, the search also finds the filter, so leave out `filter_ratio`. That can help even if the noise is fine: `Mn=C.Mn`, with the C of the first design, keeps the same number and lowers the load error from 0.216 to 0.135.
- `Mn` applies only without a crossover. `C.Mn` is the value of any design, also of one with a crossover.
- If a PIDF can't use the derivative part under your limit, you get a PI and a warning. If no design meets it, the `ValueError` gives an `Mn` that works, if there is one.
- [A primer on Mn](https://github.com/rtc-book/source/blob/main/python/rtcbook/docs/pid-tuning.md#a-primer-on-mn) explains the theory and what `Mn` doesn't cover. You don't need it to use `Mn`.

### Sources

The design methods come from the literature: mainly Åström and Hägglund's 1984 paper on phase-margin tuning, Garpinger and Hägglund's 2008 paper on robust PID design, and Šekara and Mataušek's limit on measurement noise. [How `pidtune()` designs a controller](https://github.com/rtc-book/source/blob/main/python/rtcbook/docs/pid-tuning.md) gives each formula and its source, and compares the designs with published ones. These aren't the methods of MATLAB's `pidtune()`.

## Writing a controller to a C header

`rtcbook.tf2sos(Cd)` splits a discrete transfer function into second-order sections, and `rtcbook.sos2header(file, sos, name, T, comment)` writes them as a C array of `biquad` structures, in the same format as the book's MATLAB function `sos2header()`.

```python
Cd = ct.sample_system(C.tf, 0.005, method="tustin")
rtcbook.sos2header("myPIDF.h", rtcbook.tf2sos(Cd), "PIDF", 0.005, "PIDF position control")
```

## License

MIT.
