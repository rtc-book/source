"""PID tuning by published methods.

:func:`pidtune` is the tuner. The parts it is made of can be used on their own:

- :mod:`~rtcbook.tuning.designs`: one short function per design method for a
  given crossover;
- :mod:`~rtcbook.tuning.crossover`: the least load error at a given crossover;
- :mod:`~rtcbook.tuning.optimal`: the least load error that a robust loop
  allows, for when no crossover is given;
- :mod:`~rtcbook.tuning.margins`: the analysis of a loop over all frequencies;
- :mod:`~rtcbook.tuning.references`: the publications behind them.

This package imports only numpy, scipy and control.
"""

from .controllers import PID
from .crossover import least_error_at
from .margins import LoopCheck, check_loop
from .optimal import least_error, load_error
from .references import REFERENCES, Reference
from .result import TunedPID
from .tune import pidtune

__all__ = ["PID", "REFERENCES", "LoopCheck", "Reference", "TunedPID", "check_loop", "least_error",
           "least_error_at", "load_error", "pidtune"]
