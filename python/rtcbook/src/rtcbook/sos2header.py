"""Write a discrete controller as a C header of biquad structures.

The Python counterpart of the book's MATLAB ``sos2header()`` (section mq):
the header has the same lines, so the C programs that ``#include`` it are
the same for both.
"""

from __future__ import annotations

import datetime as _dt
from pathlib import Path

import control as ct
import numpy as np
import scipy.signal as _signal

__all__ = ["sos2header", "tf2sos"]

_MONTHS = ("Jan", "Feb", "Mar", "Apr", "May", "Jun",
           "Jul", "Aug", "Sep", "Oct", "Nov", "Dec")


def tf2sos(C) -> np.ndarray:
    """Second-order sections (one row ``b0 b1 b2 a0 a1 a2`` per section)
    of a discrete SISO transfer function, with the gain in the first
    section and the poles nearest the unit circle in the last, the order
    MATLAB's ``tf2sos(b, a)`` uses. The zeros may be paired with the poles
    differently than MATLAB pairs them; the cascade is the same transfer
    function either way."""
    if not ct.isdtime(C, strict=True):
        raise ValueError("tf2sos needs a discrete-time transfer function (use control.c2d first)")
    if C.ninputs != 1 or C.noutputs != 1:
        raise ValueError("tf2sos needs a single-input, single-output system")
    num, den = ct.tfdata(C)
    return _signal.tf2sos(np.asarray(num[0][0], float), np.asarray(den[0][0], float))


def _datestr(t: _dt.datetime) -> str:
    # MATLAB's datestr(now, 0), e.g. 01-Jul-2023 19:45:39, in any locale.
    return f"{t.day:02d}-{_MONTHS[t.month - 1]}-{t.year:04d} {t:%H:%M:%S}"


def _matlab_d(x: float) -> str:
    # MATLAB's %d prints a whole-valued double as an integer and any other
    # value as %e.
    return f"{round(x)}" if float(x).is_integer() else f"{x:e}"


def sos2header(file, sos, name: str, T: float, comment: str, *, now: _dt.datetime | None = None) -> None:
    """Write the sections ``sos`` (from ``tf2sos``) to the C header ``file``
    (a path, or an open text file) as the array of biquads ``name``, with
    the sample period ``T`` in seconds and a comment line at the top."""
    sos = np.atleast_2d(np.asarray(sos, float))
    if sos.ndim != 2 or sos.shape[1] != 6 or sos.shape[0] < 1:
        raise ValueError("sos must have one row of six coefficients per section")
    stamp = _datestr(now or _dt.datetime.now())
    rows = ["        {" + "".join(f"{c:e}, " for c in row) + "0, 0, 0, 0, 0}" for row in sos]
    text = (
        f"//---{comment}\n"
        f"//---{stamp}\n"
        f"int {name}_ns = {sos.shape[0]}; // number of sections\n"
        f"uint32_t timeoutValue = {_matlab_d(T * 1e6)}; // time interval - us; f_s = {1 / T:g} Hz\n"
        f"static\tstruct\tbiquad {name}[]={{ // define the array of floating point biquads\n"
        + ",\n".join(rows)
        + "\n        };\n"
    )
    if hasattr(file, "write"):
        file.write(text)
    else:
        Path(file).write_text(text)
