"""Python helpers for An Introduction to Real-Time Computing for Mechanical Engineers."""

from .matfile import MatData, loadmat
from .parameters import Parameters, parameters

__version__ = "0.1.1"

__all__ = ["MatData", "Parameters", "loadmat", "parameters", "__version__"]
