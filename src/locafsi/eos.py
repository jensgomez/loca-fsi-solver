"""Equation of state for water.

Two back ends behind one small interface, ``state(p, h) -> (rho, c)``:

* ``ConstantLiquid`` - fixed density and sound speed (verification tests,
  linear acoustics).
* ``IF97Water`` - IAPWS-IF97 via the ``iapws`` package, single-phase liquid
  and, from Stage 5, homogeneous equilibrium two-phase mixtures.

Units: SI throughout (Pa, K, J/kg, kg/m^3, m/s).  The ``iapws`` package works in
MPa, K and kJ/kg; conversions happen only inside this module.
"""
from __future__ import annotations

from dataclasses import dataclass


@dataclass(frozen=True)
class ConstantLiquid:
    rho: float
    c: float

    def state(self, p: float, h: float = 0.0):
        return self.rho, self.c


class IF97Water:
    """IAPWS-IF97 water properties (requires ``pip install iapws``)."""

    def __init__(self):
        try:
            from iapws import IAPWS97
        except ImportError as exc:  # pragma: no cover
            raise ImportError("IF97Water needs the 'iapws' package: pip install iapws") from exc
        self._IAPWS97 = IAPWS97

    def _ph(self, p, h):
        return self._IAPWS97(P=p * 1e-6, h=h * 1e-3)

    def state(self, p: float, h: float):
        """Density [kg/m^3] and sound speed [m/s] at pressure p [Pa], enthalpy h [J/kg]."""
        s = self._ph(p, h)
        if s.phase not in ("Liquid", "Compressed liquid") and 0.0 < s.x < 1.0:
            raise NotImplementedError("two-phase (HEM) sound speed arrives in Stage 5")
        return s.rho, s.w

    def liquid_pT(self, p: float, T: float):
        """(rho, c, h) for subcooled liquid at pressure p [Pa] and temperature T [K]."""
        s = self._IAPWS97(P=p * 1e-6, T=T)
        return s.rho, s.w, s.h * 1e3

    def t_sat(self, p: float) -> float:
        """Saturation temperature [K] at pressure p [Pa]."""
        return self._IAPWS97(P=p * 1e-6, x=0.0).T

    def p_sat(self, T: float) -> float:
        """Saturation pressure [Pa] at temperature T [K]."""
        return self._IAPWS97(T=T, x=0.0).P * 1e6
