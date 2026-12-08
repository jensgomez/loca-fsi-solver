"""Method of Characteristics (MOC) fluid solver, single leg.

Stage 1 scope: one leg of constant nominal area with constant rho and c (taken
from ``locafsi.eos`` at the initial state), wall friction, gravity, three kinds
of boundary, and the flexible-wall area-change source used by MULTIFLEX.
Fluid velocity is assumed small against c (acoustic limit, |u| << c), so the
characteristics are dz/dt = +/- c on a fixed grid at Courant number 1.

Governing equations, z along the leg, alpha = angle of the leg to the
vertical (z upward when alpha = 0):

    dp/dt + rho c^2 du/dz = -rho c^2 (dA/dt)/A
    rho du/dt + dp/dz     = -rho F,   F = f u|u| / (2 D) + g cos(alpha)

On the characteristics dz/dt = +/- c these become

    d(p + rho c u)/dt = -rho c F - rho c^2 (dA/dt)/A      (C+)
    d(p - rho c u)/dt = +rho c F - rho c^2 (dA/dt)/A      (C-)

Source terms are integrated from the foot of each characteristic (one cell
away) to the new node with the trapezoidal rule, except friction, which uses
the foot value (explicit).  Benchmark V4.2 shows that the trapezoidal path
average of the area source is what keeps weak coupling neutrally stable: the
one-point (arrival-node) rule lets the gap acoustic modes grow
(|lambda| = 1.006 per step).
"""
from __future__ import annotations

from typing import Callable, Union

import numpy as np

G = 9.80665

Bc = Union[str, tuple]


def _parse_bc(bc: Bc):
    if bc == "closed":
        return "velocity", (lambda t: 0.0)
    kind, value = bc
    if kind not in ("pressure", "velocity"):
        raise ValueError(f"unknown boundary kind {kind!r}")
    func = value if callable(value) else (lambda t, v=float(value): v)
    return kind, func


class Pipe:
    """One MOC leg with nodes 0..n.

    Parameters
    ----------
    length, n_cells : leg length [m] and number of cells.
    rho, c : density [kg/m^3] and sound speed [m/s].
    diameter : hydraulic diameter [m] (needed only when friction > 0).
    friction : Darcy friction factor f [-].
    alpha : angle to the vertical [rad]; pi/2 = horizontal (default).
    left, right : boundary at node 0 / node n:
        "closed", ("pressure", p or p(t)), ("velocity", u or u(t)).
    p0, u0 : initial pressure at node 0 [Pa] and uniform velocity [m/s].
        With gravity the initial pressure is hydrostatic along the leg.
    """

    def __init__(self, length, n_cells, rho, c, *, diameter=1.0, friction=0.0,
                 alpha=np.pi / 2, left: Bc = "closed", right: Bc = "closed",
                 p0=0.0, u0=0.0):
        self.L = float(length)
        self.n = int(n_cells)
        self.rho = float(rho)
        self.c = float(c)
        self.D = float(diameter)
        self.f = float(friction)
        self.g_axial = G * np.cos(alpha) if abs(np.cos(alpha)) > 1e-12 else 0.0
        self.dz = self.L / self.n
        self.dt = self.dz / self.c          # Courant number 1
        self.z = np.linspace(0.0, self.L, self.n + 1)
        self.t = 0.0
        self.left = _parse_bc(left)
        self.right = _parse_bc(right)
        self.p = float(p0) - self.rho * self.g_axial * self.z
        self.u = np.full(self.n + 1, float(u0))

    # ------------------------------------------------------------------
    def _F(self, u):
        """Friction + gravity force per unit mass along +z [m/s^2]."""
        out = self.g_axial + (self.f / (2 * self.D)) * u * np.abs(u) if self.f else self.g_axial + 0.0 * u
        return out

    def step(self, area_rate: Union[np.ndarray, float] = 0.0) -> None:
        """Advance one dt.

        area_rate : (dA/dt)/A at each node [1/s], held over the step and taken
            from the structure at the start of the step (weak coupling).
        """
        rho, c, dt = self.rho, self.c, self.dt
        rc = rho * c
        S = -rho * c * c * np.broadcast_to(np.asarray(area_rate, float), self.p.shape) * dt
        F = self._F(self.u)
        cp = self.p + rc * self.u - rc * F * dt        # C+ invariant incl. foot friction/gravity
        cm = self.p - rc * self.u + rc * F * dt        # C- invariant
        p_new = np.empty_like(self.p)
        u_new = np.empty_like(self.u)
        a = cp[:-2] + 0.5 * (S[:-2] + S[1:-1])          # arrives at i from i-1
        b = cm[2:] + 0.5 * (S[2:] + S[1:-1])            # arrives at i from i+1
        p_new[1:-1] = 0.5 * (a + b)
        u_new[1:-1] = (a - b) / (2 * rc)
        t1 = self.t + dt
        # node 0: only C- arrives, p - rc u = b0
        b0 = cm[1] + 0.5 * (S[1] + S[0])
        kind, fn = self.left
        if kind == "velocity":
            u_new[0] = fn(t1)
            p_new[0] = b0 + rc * u_new[0]
        else:
            p_new[0] = fn(t1)
            u_new[0] = (p_new[0] - b0) / rc
        # node n: only C+ arrives, p + rc u = an
        an = cp[-2] + 0.5 * (S[-2] + S[-1])
        kind, fn = self.right
        if kind == "velocity":
            u_new[-1] = fn(t1)
            p_new[-1] = an - rc * u_new[-1]
        else:
            p_new[-1] = fn(t1)
            u_new[-1] = (an - p_new[-1]) / rc
        self.p, self.u, self.t = p_new, u_new, t1

    def run(self, t_end: float, record: Callable[["Pipe"], object] | None = None):
        """Step to t_end; returns times and the list of record(self) outputs."""
        n_steps = int(round(t_end / self.dt))
        times, rec = [self.t], [record(self) if record else None]
        for _ in range(n_steps):
            self.step()
            times.append(self.t)
            rec.append(record(self) if record else None)
        return np.array(times), rec


class AcousticPipe(Pipe):
    """Closed-ended, frictionless, horizontal leg (kept for benchmark V4.2)."""

    def __init__(self, length, n_cells, rho, c, p0=0.0):
        super().__init__(length, n_cells, rho, c, p0=p0)
