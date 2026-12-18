"""The book's motor parameter sets."""

import json
from importlib import resources

_SYSTEMS = ("T1a",)


class Parameters:
    """Read-only parameter values, available as attributes."""

    def __init__(self, values, doc, source):
        object.__setattr__(self, "_values", dict(values))
        object.__setattr__(self, "doc", dict(doc))
        object.__setattr__(self, "source", source)

    def __getattr__(self, name):
        if name.startswith("_"):
            raise AttributeError(name)
        try:
            return self._values[name]
        except KeyError:
            raise AttributeError(name) from None

    def __setattr__(self, name, value):
        raise AttributeError("Parameters are read-only")

    def __delattr__(self, name):
        raise AttributeError("Parameters are read-only")

    def __dir__(self):
        return sorted(set(super().__dir__()) | set(self._values))

    def as_dict(self):
        return dict(self._values)

    def __repr__(self):
        items = ", ".join(f"{k}={v!r}" for k, v in self._values.items())
        return f"Parameters({items})"


def parameters(system="T1a", *, examples=False):
    """Return the parameters of a target system.

    With examples=True, return the set the book's worked examples were computed with.
    """
    if system not in _SYSTEMS:
        raise ValueError(f"unknown system {system!r}; available: {', '.join(_SYSTEMS)}")
    name = f"{system}-examples.json" if examples else f"{system}.json"
    text = resources.files("rtcbook").joinpath("data", name).read_text(encoding="utf-8")
    data = json.loads(text)
    return Parameters(data["values"], data["doc"], data["source"])
