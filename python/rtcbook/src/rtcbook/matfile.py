"""Load MATLAB .mat files."""

import os

import numpy as np
import scipy.io
from scipy.io.matlab import mat_struct


class MatData:
    """Variables of a .mat file, as attributes and keys."""

    def __init__(self, items):
        object.__setattr__(self, "_items", dict(items))

    def __getattr__(self, name):
        if name.startswith("_"):
            raise AttributeError(name)
        try:
            return self._items[name]
        except KeyError:
            raise AttributeError(name) from None

    def __getitem__(self, key):
        return self._items[key]

    def __contains__(self, key):
        return key in self._items

    def __iter__(self):
        return iter(self._items)

    def __dir__(self):
        return sorted(set(super().__dir__()) | set(self._items))

    def keys(self):
        return self._items.keys()

    def __repr__(self):
        return f"MatData({', '.join(self._items)})"


def _convert(value):
    if isinstance(value, mat_struct):
        return MatData({f: _convert(getattr(value, f)) for f in value._fieldnames})
    if isinstance(value, np.ndarray):
        if value.ndim == 0:
            return _convert(value[()])
        if value.dtype == object:
            return np.array([_convert(v) for v in value.flat], dtype=object).reshape(value.shape)
        return value
    if isinstance(value, np.integer):
        return int(value)
    if isinstance(value, (np.bool_, np.floating)):
        return float(value)
    return value


def loadmat(path):
    """Read a .mat file into a MatData."""
    raw = scipy.io.loadmat(os.fspath(path), squeeze_me=True, struct_as_record=False)
    return MatData({k: _convert(v) for k, v in raw.items() if not k.startswith("__")})
