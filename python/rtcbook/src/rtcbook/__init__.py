"""Python helpers for An Introduction to Real-Time Computing for Mechanical Engineers."""

from importlib.metadata import version as _version

from pidtuner import PID, amigo, pid_tune, simc

from .matfile import MatData, loadmat
from .parameters import Parameters, parameters
from .sos2header import sos2header, tf2sos

pidtune = pid_tune    # the book's name for the tuner, which is the package pidtuner's

__version__ = _version("rtcbook")

__all__ = ["PID", "MatData", "Parameters", "__version__", "amigo", "loadmat", "parameters", "pid_tune", "pidtune", "simc",
           "sos2header", "tf2sos"]
