"""2D sheet networks of 1D legs (Stage 6), after Takeuchi, NSE 72 (1979) 322-329.

A thin 2D fluid sheet of gap thickness D (a downcomer annulus unrolled, for
example) is represented by a rectangular lattice of legs: legs of length dx
along x and dy along y meet at four-leg joints.  The rules that make the
lattice equivalent to the 2D wave equation with fluid-structure interaction
to first order (Takeuchi 1979, Sec. II.B) are applied here:

  1. equal flow areas in the x and y legs, A_x = A_y = A (for dx = dy);
  2. the leg sound speed is the physical one times sqrt(2);
  3b. the coupling term (dA/dt)/A and the hydraulic force on the structure
      are both multiplied by 1/sqrt(2).

Leg areas (``areas=``):

  "isotropic" (default)  A_x = D dy / 2, A_y = D dx / 2.  Every x and y leg
      then has half the conductance of the sheet strip it represents in both
      directions, so the lattice is isotropic for any dx/dy, its volume equals
      the sheet volume, and rules 2 and 3b are exact in the long-wave limit.
      For dx = dy this is rule 1 (A_x = A_y = D dx / 2), and A_x dx = A_y dy
      (Cole's condition) always holds.
  "takeuchi"  A_x = A_y = D dx dy / (dx + dy) (eq. 29): rule 1 applied as in the
      paper also when dx != dy.  The lattice is then anisotropic: x and y
      conductances are scaled by 2 dx/(dx+dy) and 2 dy/(dx+dy) relative to the
      sheet, an O(1) error that does not vanish with mesh refinement unless
      dx = dy.  Kept to reproduce the paper's Fritz-Kiss mesh (dx = 53.6 mm,
      dy = 88.9 mm).

  "full"  A_x = D dy, A_y = D dx: every leg carries the whole sheet strip.  With
      rule 2 the lattice then has the sheet's plane-wave impedance and bulk
      compliance, so the pressure response to a mass source or sink (a break
      nozzle on a joint) is right; with "isotropic" it is twice too large
      (test V6.0c).  Rule 3 is not needed (sheet_wall uses scale 1 and the
      true wall area); wall-driven problems give identical results.  The
      lattice volume is twice the sheet volume (Sheet.overlap = 2), which
      matters only for long-term inventory.

Legs on a non-periodic edge of the sheet carry half the area (half a cell),
so the lattice volume equals the sheet volume exactly.

Rule 3b is applied through ``coupling.Wall(scale=RULE_3B)``; ``sheet_wall``
builds that wall with the per-leg wall areas W_i chosen so that a uniform
normal displacement changes every leg area by the same fraction (Takeuchi
eq. 30), and with optional direction cosines (eq. 31-32).
"""
from __future__ import annotations

from dataclasses import dataclass, field
from typing import Callable, Dict, List, Optional, Tuple

import numpy as np

from locafsi.coupling import Wall
from locafsi.network import Joint, Leg

SQRT2 = np.sqrt(2.0)
RULE_3B = 1.0 / SQRT2


@dataclass
class Sheet:
    """Legs, joints and geometry of a 2D lattice (see ``sheet_network``)."""
    legs: List[Leg]
    joints: List[Joint]
    x: np.ndarray                                  # node x coordinates (nx,)
    y: np.ndarray                                  # node y coordinates (ny,)
    gap: float
    periodic_x: bool
    node_joint: Dict[Tuple[int, int], Joint] = field(default_factory=dict)
    leg_geom: Dict[str, dict] = field(default_factory=dict)   # name -> i/j ends, mid, dir, length
    overlap: float = 1.0                           # lattice volume / sheet volume (2 for areas="full")

    def node_pressure(self, net, i, j):
        return self.node_joint[(i, j)].p if (i, j) in self.node_joint else None

    def set_pressure(self, net, func: Callable[[float, float], float]):
        """Initial pressure field p(x, y) on every leg node and joint (linear along legs)."""
        for leg in net.legs.values():
            g = self.leg_geom.get(leg.name)
            if g is None:
                continue
            s = np.linspace(0.0, 1.0, leg.n + 1)
            xs = g["x0"] + s * (g["x1"] - g["x0"])
            ys = g["y0"] + s * (g["y1"] - g["y0"])
            leg.p = np.array([func(a, b) for a, b in zip(xs, ys)], float)
        for (i, j), jt in self.node_joint.items():
            jt.p = float(func(self.x[i], self.y[j]))


def sheet_network(prefix: str, x: np.ndarray, y: np.ndarray, gap: float, rho: Optional[float],
                  c: Optional[float], *, periodic_x: bool = False, scale_c: bool = True,
                  eos=None, h0=None, fixed: Optional[Dict[Tuple[int, int], object]] = None,
                  areas: str = "isotropic") -> Sheet:
    """Build a 2D lattice over node lines x (nx,) and y (ny,), uniformly spaced.

    periodic_x : join the last x node line to the first (closed annulus); the
        x coordinates then run over one period, with x[-1] + dx = x[0] + period.
    scale_c : apply rule 2 (c x sqrt(2)); turn off only to demonstrate the rule.
    fixed : {(i, j): p or p(t)} nodes held at a pressure (e.g. open to a plenum).
    eos, h0 : HEM legs (Stage 5b) instead of constant rho, c.
    """
    x, y = np.asarray(x, float), np.asarray(y, float)
    nx, ny = len(x), len(y)
    dx = (x[-1] - x[0]) / (nx - 1) if not periodic_x else x[1] - x[0]
    dy = (y[-1] - y[0]) / (ny - 1)
    if not (np.allclose(np.diff(x), dx) and np.allclose(np.diff(y), dy)):
        raise ValueError("sheet_network needs uniform node spacing")
    if areas == "isotropic":
        Ax, Ay = 0.5 * gap * dy, 0.5 * gap * dx
    elif areas == "full":
        Ax, Ay = gap * dy, gap * dx
    elif areas == "takeuchi":
        Ax = Ay = gap * dx * dy / (dx + dy)
    else:
        raise ValueError("areas must be 'isotropic', 'full' or 'takeuchi'")
    c_leg = None if c is None else c * (SQRT2 if scale_c else 1.0)
    fixed = fixed or {}
    legs, geom = [], {}
    ends: Dict[Tuple[int, int], list] = {(i, j): [] for i in range(nx) for j in range(ny)}

    def add(name, i0, j0, i1, j1, area, x1=None):
        leg = Leg(name, float(np.hypot((x1 if x1 is not None else x[i1]) - x[i0], y[j1] - y[j0])),
                  float(area), rho, c_leg, eos=eos, h0=h0)
        if eos is not None:
            leg.c_scale = SQRT2 if scale_c else 1.0
            if c is not None:
                leg.c = c_leg
        legs.append(leg)
        ends[(i0, j0)].append((name, "start"))
        ends[(i1, j1)].append((name, "end"))
        xe = x1 if x1 is not None else x[i1]
        geom[name] = dict(i0=i0, j0=j0, i1=i1, j1=j1, x0=x[i0], y0=y[j0], x1=xe, y1=y[j1],
                          xm=0.5 * (x[i0] + xe), ym=0.5 * (y[j0] + y[j1]),
                          dir="x" if j0 == j1 else "y", length=leg.length, area=float(area))

    edge_y = lambda j: (j == 0 or j == ny - 1)                       # noqa: E731
    edge_x = lambda i: (not periodic_x) and (i == 0 or i == nx - 1)  # noqa: E731
    # x legs
    for j in range(ny):
        a = 0.5 * Ax if edge_y(j) else Ax
        for i in range(nx - 1):
            add(f"{prefix}x{i}_{j}", i, j, i + 1, j, a)
        if periodic_x:
            add(f"{prefix}x{nx - 1}_{j}", nx - 1, j, 0, j, a, x1=x[-1] + dx)
    # y legs
    for i in range(nx):
        a = 0.5 * Ay if edge_x(i) else Ay
        for j in range(ny - 1):
            add(f"{prefix}y{i}_{j}", i, j, i, j + 1, a)
    joints, node_joint = [], {}
    for (i, j), e in ends.items():
        jt = Joint(f"{prefix}n{i}_{j}", e, p_fixed=fixed.get((i, j)))
        joints.append(jt)
        node_joint[(i, j)] = jt
    return Sheet(legs, joints, x, y, gap, periodic_x, node_joint, geom, overlap=2.0 if areas == "full" else 1.0)


def sheet_wall(name: str, sheet: Sheet, g, *, side: float = 1.0, area: Optional[float] = None,
               cosine: Optional[Callable[[float, float], float]] = None,
               select: Optional[Callable[[dict], bool]] = None, rule_3b: Optional[bool] = None) -> Wall:
    """Wall over (part of) a sheet: one face of the gap.

    Per-leg wall areas W_i are proportional to the leg volume A_i L_i, so a
    uniform displacement changes every leg area by the same fraction
    (Takeuchi 1979 eq. 30); they sum to ``area`` (default: the plan area of
    the selected legs, V_sel / D).  ``cosine(x_mid, y_mid)`` multiplies each
    leg's coupling and force (eqs. 31-32), e.g. cos(theta) for a cylinder
    moving sideways in an annulus.  ``side=+1``: positive displacement closes
    the gap.  Rule 3b (scale 1/sqrt(2)) is applied unless ``rule_3b=False``.
    """
    chosen = [(n, gm) for n, gm in sheet.leg_geom.items() if select is None or select(gm)]
    vol = np.array([gm["area"] * gm["length"] for _, gm in chosen])
    W_tot = vol.sum() / sheet.gap / sheet.overlap if area is None else float(area)
    if rule_3b is None:                       # full-area legs carry the physical pressure: no rule 3
        rule_3b = sheet.overlap == 1.0
    attach = []
    for (n, gm), v in zip(chosen, vol):
        f = side * (cosine(gm["xm"], gm["ym"]) if cosine else 1.0)
        attach.append((n, None, f, W_tot * v / vol.sum()))
    return Wall(name, W_tot, g, attach=attach, scale=RULE_3B if rule_3b else 1.0)
