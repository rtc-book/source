"""PID tuning by published methods.

:func:`pidtune` is the tuner. The parts it is made of can be used on their own:

- :mod:`~rtcbook.tuning.designs`: one short function per design method;
- :mod:`~rtcbook.tuning.margins`: the analysis of a loop over all frequencies;
- :mod:`~rtcbook.tuning.references`: the publications behind both.

This package imports only numpy, scipy and control.
"""

from .controllers import PID
from .margins import LoopCheck, check_loop
from .references import REFERENCES, Reference
from .result import TunedPID
from .tune import pidtune

__all__ = ["PID", "REFERENCES", "LoopCheck", "Reference", "TunedPID", "check_loop", "pidtune"]
