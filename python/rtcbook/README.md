# rtcbook

Python helpers for *An Introduction to Real-Time Computing for Mechanical Engineers* ([rtcbook.org](https://rtcbook.org)). The package holds the book's motor parameter sets and a loader for the book's MATLAB `.mat` data files.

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

## License

MIT.
