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

`rtcbook.pidtune(L, kind, wc, pm=60)` designs a controller for the continuous loop `L` (plant times sensor). The loop crosses 0 dB at `wc` rad/s with a phase margin of `pm` degrees. `kind` is `"PI"`, `"PID"` or `"PIDF"` (a PID with a filtered derivative).

```python
import control as ct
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
Note: Åström (2002) gives about 50° as the most lead to expect from derivative action, and this needs 59.4°; watch the measurement noise
Method: two equal zeros (Ti = 4 Td), filter pole at 3 wc
Sources: Åström & Hägglund (1984), eqs. 9-12; Ziegler & Nichols (1942)
```

The design methods come from the literature, mainly Åström and Hägglund's 1984 paper on phase-margin tuning. [How `pidtune()` designs a controller](https://github.com/rtc-book/source/blob/main/python/rtcbook/docs/pid-tuning.md) gives each formula and its source. It isn't the method of MATLAB's `pidtune()`.

- If the type you ask for can't give the margin at `wc` but a simpler one can, you get the simpler one and a warning.
- If no type can, the `ValueError` says why.
- A warning also tells you when the peak sensitivity Ms is above 2, which means the loop is sensitive to errors in the plant model.
- `C.phase_margin`, `C.Ms`, `C.Mt`, `C.gain_up`, `C.gain_down` and `C.crossovers` hold the numbers in the report, and `C.references` the publications.
- `placement="fixed-ratios"` uses the rule of rtcbook 0.2.0: the integral zero is at `wc/10`. The default makes the two zeros equal.

## Writing a controller to a C header

`rtcbook.tf2sos(Cd)` splits a discrete transfer function into second-order sections, and `rtcbook.sos2header(file, sos, name, T, comment)` writes them as a C array of `biquad` structures, in the same format as the book's MATLAB function `sos2header()`.

```python
Cd = ct.sample_system(C.tf, 0.005, method="tustin")
rtcbook.sos2header("myPIDF.h", rtcbook.tf2sos(Cd), "PIDF", 0.005, "PIDF position control")
```

## License

MIT.
