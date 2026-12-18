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

`rtcbook.pidtune(L, kind, wc, pm=60)` designs a controller of `kind` `"PI"`, `"PID"` or `"PIDF"` for the continuous loop `L` (plant times sensor) so that the loop crosses 0 dB at `wc` rad/s with a phase margin of `pm` degrees. The rule: the integral zero is at `wc/10` (`integral_ratio=10`); for PIDF, the derivative filter pole is at `3*wc` (`filter_ratio=3`); the derivative zero (for PI, the integral zero) makes up the phase; the gain sets the crossover. It is not MATLAB's `pidtune()` algorithm. It raises `ValueError` when the rule can't reach the margin at `wc` or the closed loop would be unstable.

```python
import control as ct
import rtcbook

p = rtcbook.parameters("T1a", examples=True)
GP = ct.tf([p.Ka * p.Km], [p.J, p.B, 0])   # motor position from voltage
C = rtcbook.pidtune(GP, "PIDF", 50)        # crossover at 50 rad/s, 60 degree margin
print(C)                                   # PIDF: Kp = ..., Ki = ..., Kd = ..., Tf = ...
T = ct.feedback(C.tf * GP, 1)              # C.tf is the controller's transfer function
```

## Writing a controller to a C header

`rtcbook.tf2sos(Cd)` splits a discrete transfer function into second-order sections, and `rtcbook.sos2header(file, sos, name, T, comment)` writes them as a C array of `biquad` structures, in the same format as the book's MATLAB function `sos2header()`.

```python
Cd = ct.sample_system(C.tf, 0.005, method="tustin")
rtcbook.sos2header("myPIDF.h", rtcbook.tf2sos(Cd), "PIDF", 0.005, "PIDF position control")
```

## License

MIT.
