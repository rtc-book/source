"""The 16 test plants of the tuner's research, each with two crossovers.

They cover lags, integrators, an unstable plant, resonances, right-half-plane
zeros and delays (as Pade approximations).
"""
import control as ct
import numpy as np


def _lag(*taus):
    den = np.array([1.0])
    for tau in taus:
        den = np.polymul(den, [tau, 1.0])
    return den


def _delayed(T, order, den):
    num, pade_den = ct.pade(T, order)
    return ct.tf(num, np.polymul(pade_den, den))


PLANTS = {
    "motor": (ct.tf([0.06 * 0.0698], [1.1e-5, 5.336838761194645e-6, 0]), (50.0, 2 * np.pi * 10)),
    "intlag": (ct.tf([1], [0.01, 1, 0]), (20.0, 50.0)),
    "lag1": (ct.tf([1], _lag(1)), (1.0, 10.0)),
    "lag2": (ct.tf([1], _lag(1, 0.1)), (5.0, 10.0)),
    "lag3": (ct.tf([1], _lag(1, 1, 1)), (0.3, 0.8)),
    "lag4": (ct.tf([1], _lag(*[1] * 4)), (0.2, 0.5)),
    "lag8": (ct.tf([1], _lag(*[1] * 8)), (0.1, 0.2)),
    "fourpole": (ct.tf([1], _lag(1, 0.5, 0.25, 0.125)), (1.0, 2.0)),
    "reson": (ct.tf([1], [1, 0.2, 1]), (0.5, 3.0)),
    "osc": (ct.tf([1], np.polymul([1, 1], [1, 0.2, 1])), (0.3, 2.0)),
    "unst": (ct.tf([1], [1, -1]), (3.0, 5.0)),
    "nmp": (ct.tf([-1, 1], _lag(1, 1)), (0.3, 0.5)),
    "nmp2": (ct.tf([-2, 1], _lag(1, 1, 1)), (0.1, 0.2)),
    "delay": (_delayed(0.1, 3, [1, 1]), (2.0, 4.0)),
    "dtl": (_delayed(1.0, 5, _lag(1, 1)), (0.3, 0.6)),
    "intdelay": (_delayed(0.1, 3, [1, 0]), (1.0, 3.0)),
}
CASES = [(name, L, wc) for name, (L, wcs) in PLANTS.items() for wc in wcs]
