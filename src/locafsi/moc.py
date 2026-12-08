"""Method of Characteristics (MOC) fluid solver.

Stage 1/4 subset: a linear acoustic pipe (constant rho, c) on a fixed grid at
Courant number 1, with closed (dead-end) boundaries and the flexible-wall
area-change source term used by MULTIFLEX.

Along dz/dt = +/- c the continuity and momentum equations
    dp/dt + rho c^2 du/dz = -rho c^2 (dA/dt)/A
    rho du/dt + dp/dz     = 0
reduce to
    d(p +/- rho c u)/dt = -rho c^2 (dA/dt)/A,
integrated from the foot of each characteristic (one cell away when
dt = dz/c) to the new node. The source is integrated along that path with the
trapezoidal rule, using its values at the foot node and the arrival node.

Benchmark V4.2 shows why the path average matters: applying the arrival-node
value to both characteristics (a one-point rule) makes the coupled system
gain energy in the gap acoustic modes (|lambda| = 1.006 per step), while the
path average is neutrally stable (|lambda| = 1.000) with explicit, lagged
(weak) coupling.
"""
from __future__ import annotations

import numpy as np


class AcousticPipe:
    """Single pipe of length L split into n cells; nodes 0..n.

    Parameters
    ----------
    length, n_cells : pipe length [m] and number of cells.
    rho, c : fluid density [kg/m^3] and sound speed [m/s].
    p0 : initial uniform pressure [Pa].
    """

    def __init__(self, length: float, n_cells: int, rho: float, c: float, p0: float = 0.0):
        self.L = float(length)
        self.n = int(n_cells)
        self.rho = float(rho)
        self.c = float(c)
        self.dz = self.L / self.n
        self.dt = self.dz / self.c          # Courant number 1
        self.z = np.linspace(0.0, self.L, self.n + 1)
        self.p = np.full(self.n + 1, float(p0))
        self.u = np.zeros(self.n + 1)

    def step(self, area_rate: np.ndarray | float = 0.0) -> None:
        """Advance one dt.

        area_rate : (dA/dt)/A at each node [1/s], held constant over the step
            (taken from the structure at the start of the step: weak coupling).
        Both ends are closed (u = 0).
        """
        rc = self.rho * self.c
        s = -self.rho * self.c**2 * np.broadcast_to(np.asarray(area_rate, float), self.p.shape) * self.dt
        cp = self.p + rc * self.u          # Riemann variable carried by C+
        cm = self.p - rc * self.u          # Riemann variable carried by C-
        # interior: C+ from node i-1, C- from node i+1
        a = cp[:-2] + 0.5 * (s[:-2] + s[1:-1])
        b = cm[2:] + 0.5 * (s[2:] + s[1:-1])
        p_new = np.empty_like(self.p)
        u_new = np.empty_like(self.u)
        p_new[1:-1] = 0.5 * (a + b)
        u_new[1:-1] = (a - b) / (2 * rc)
        # left closed end: only C- arrives
        p_new[0] = cm[1] + 0.5 * (s[1] + s[0])
        u_new[0] = 0.0
        # right closed end: only C+ arrives
        p_new[-1] = cp[-2] + 0.5 * (s[-2] + s[-1])
        u_new[-1] = 0.0
        self.p, self.u = p_new, u_new
