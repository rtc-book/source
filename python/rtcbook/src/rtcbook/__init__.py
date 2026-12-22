"""Python helpers for An Introduction to Real-Time Computing for Mechanical Engineers."""

from importlib.metadata import version as _version

from .matfile import MatData, loadmat
from .parameters import Parameters, parameters
from .sos2header import sos2header, tf2sos
from .tuning import PID, amigo, pidtune, simc

__version__ = _version("rtcbook")

__all__ = ["PID", "MatData", "Parameters", "__version__", "amigo", "loadmat", "parameters", "pidtune", "simc", "sos2header", "tf2sos"]
