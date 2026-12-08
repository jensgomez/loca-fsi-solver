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


class HEMWater:
    """Homogeneous equilibrium water (subcooled liquid and two-phase mixture).

    Vectorised ``props(p, h) -> (rho, c, T, x)`` for arrays of pressure [Pa]
    and specific enthalpy [J/kg].

    * Subcooled liquid (h < h_f(p)): bilinear interpolation of IF97 rho and c
      on a (log p, h) table.
    * Two-phase (h_f <= h < h_g): exact HEM mixture from the IF97 saturation
      curves: x = (h - h_f) / h_fg, v = v_f + x v_fg, and the equilibrium
      (isentropic) sound speed

          c^2 = -v^2 / (dv/dp)_s,
          (dv/dp)_s = v_f' + x v_fg' + v_fg dx/dp,
          dx/dp     = -(s_f' + x s_fg') / s_fg,

      with ' = d/dp along the saturation line.  c drops from ~1000 m/s in the
      liquid to tens of m/s just inside the two-phase region (the HEM
      discontinuity).
    * Vapour (x >= 1) is out of scope: x is clipped to 1.

    Table: src/locafsi/data/hem_table.npz, built by scripts/build_hem_table.py.
    """

    def __init__(self, path=None):
        import pathlib

        import numpy as np
        from scipy.interpolate import RegularGridInterpolator

        self._np = np
        path = pathlib.Path(path) if path else pathlib.Path(__file__).with_name("data") / "hem_table.npz"
        d = np.load(path)
        self._lp = np.log(d["p_sat"])
        self._sat = {k: d["sat_" + k] for k in ("T", "vf", "vg", "hf", "hg", "sf", "sg")}
        p = d["p_sat"]
        self._dsat = {k: np.gradient(self._sat[k], p) for k in ("vf", "vg", "sf", "sg")}
        self._liq_rho = RegularGridInterpolator((np.log(d["p_liq"]), d["h_liq"]), d["liq_rho"],
                                                bounds_error=False, fill_value=None)
        self._liq_c = RegularGridInterpolator((np.log(d["p_liq"]), d["h_liq"]), d["liq_c"],
                                              bounds_error=False, fill_value=None)
        self.p_min, self.p_max = float(p[0]), float(p[-1])

    def sat(self, p, key):
        np = self._np
        return np.interp(np.log(p), self._lp, self._sat[key])

    def _dsat_dp(self, p, key):
        np = self._np
        return np.interp(np.log(p), self._lp, self._dsat[key])

    def p_sat_of_T(self, T):
        np = self._np
        return np.exp(np.interp(T, self._sat["T"], self._lp))

    def p_sat_of_h(self, h):
        """Pressure at which h is saturated-liquid enthalpy (h_f increases with p)."""
        np = self._np
        return np.exp(np.interp(h, self._sat["hf"], self._lp))

    def props(self, p, h):
        np = self._np
        p = np.clip(np.asarray(p, float), self.p_min, self.p_max)
        h = np.asarray(h, float)
        p, h = np.broadcast_arrays(p, h)
        hf, hg = self.sat(p, "hf"), self.sat(p, "hg")
        x = np.clip((h - hf) / (hg - hf), 0.0, 1.0)
        two = h > hf
        rho = np.empty(p.shape)
        c = np.empty(p.shape)
        T = np.empty(p.shape)
        liq = ~two
        if np.any(liq):
            pts = np.column_stack([np.log(p[liq]), h[liq]])
            rho[liq] = self._liq_rho(pts)
            c[liq] = self._liq_c(pts)
            # temperature of subcooled liquid is not needed by the solver; report T_sat bound
            T[liq] = np.nan
        if np.any(two):
            pp, xx = p[two], x[two]
            vf, vg = self.sat(pp, "vf"), self.sat(pp, "vg")
            sf, sg = self.sat(pp, "sf"), self.sat(pp, "sg")
            dvf, dvg = self._dsat_dp(pp, "vf"), self._dsat_dp(pp, "vg")
            dsf, dsg = self._dsat_dp(pp, "sf"), self._dsat_dp(pp, "sg")
            v = vf + xx * (vg - vf)
            dxdp = -(dsf + xx * (dsg - dsf)) / (sg - sf)
            dvdp = dvf + xx * (dvg - dvf) + (vg - vf) * dxdp
            rho[two] = 1.0 / v
            c[two] = np.sqrt(-v * v / dvdp)
            T[two] = self.sat(pp, "T")
        return rho, c, T, x

    def state(self, p: float, h: float):
        rho, c, _, _ = self.props(p, h)
        return float(rho), float(c)
