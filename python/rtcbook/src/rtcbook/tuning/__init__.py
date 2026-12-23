"""The PID tuner, which is the package pidtuner since rtcbook 0.9.0.

This module keeps the names of rtcbook 0.8 for programs that use them:
``rtcbook.tuning.check_loop`` is ``pidtuner.check_loop``, the module
``rtcbook.tuning.optimal`` is ``pidtuner.optimal``, and so on. ``pidtune`` is
``pidtuner.pid_tune``. New programs can import pidtuner itself.
"""

import sys
from importlib import import_module

from pidtuner import (PID, REFERENCES, LoopCheck, Model, Reference, TunedPID, amigo, check_loop, half_rule, least_error,
                      least_error_at, load_error, pid_tune, simc, step_model)

pidtune = pid_tune

for _name in ("controllers", "crossover", "designs", "margins", "models", "noise", "optimal", "references", "result",
              "rules", "tune"):
    _module = import_module(f"pidtuner.{_name}")
    sys.modules[f"{__name__}.{_name}"] = _module    # so that `import rtcbook.tuning.optimal` still works
    globals()[_name] = _module
del _name, _module

__all__ = ["PID", "REFERENCES", "LoopCheck", "Model", "Reference", "TunedPID", "amigo", "check_loop", "half_rule", "least_error",
           "least_error_at", "load_error", "pid_tune", "pidtune", "simc", "step_model"]
