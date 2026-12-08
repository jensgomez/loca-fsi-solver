"""Weak (explicit staggered) fluid-structure coupling (Stage 4).

A ``Wall`` is a flexible surface of area W whose normal displacement is a
linear combination of structural DOFs, x_w = g . x.  It interfaces one or
more stretches of network legs.  For each stretch, ``side = +1`` means a
positive wall displacement moves INTO that leg (reduces its area).

Per interfaced node i of a leg with flow area A, the wall changes the area at

    (dA/dt)/A = -side * scale * (W / L_c) * x_w' / A

where L_c is the leg length that face of the wall covers (trapezoid node
weights), so W / L_c is the wall width.  W is the area of ONE face: a wall
wetted on both sides is attached with side +1 to the legs on one face and
side -1 to the legs on the other.  This is Takeuchi's eq. (24) distributed over the
MOC nodes.  The wall force (positive in the wall's +x direction) is

    F_w = -side * scale * sum_i (p_i - p_back) (W / L_c) dz_i

``scale`` is 1 for ordinary legs and 1/sqrt(2) for 2D downcomer network legs
(rule 3b of Takeuchi, NSE 72, 1979).  ``p_back`` is the pressure on the dry
side of a one-sided wall (default 0; walls wetted on both sides cancel it).

Each step of ``CoupledSystem``: wall velocities from the structure at the
start of the step -> leg area rates -> network step -> wall forces from the
new pressures -> structure step.  Benchmark V4.2 shows this weak scheme is
neutrally stable when the MOC area source is integrated along the
characteristics (locafsi.moc).
"""
from __future__ import annotations

from dataclasses import dataclass, field
from typing import Callable, List, Optional, Sequence

import numpy as np


@dataclass
class Wall:
    name: str
    area: float                      # W [m^2]
    g: np.ndarray                    # structural DOF projection, x_w = g . x
    # (leg name, node indices or None, side): the face area W is spread over the attached
    # nodes in proportion to length; or (leg name, nodes, factor, W_i): explicit wall
    # area W_i for that leg, factor = side * direction cosine (2D networks)
    attach: List[tuple] = field(default_factory=list)
    scale: float = 1.0
    p_back: float = 0.0

    def __post_init__(self):
        self.g = np.asarray(self.g, float)


def _node_weights(n, dz):
    w = np.full(n + 1, dz)
    w[0] = w[-1] = 0.5 * dz
    return w


class CoupledSystem:
    def __init__(self, network, structure, walls: Sequence[Wall],
                 f_ext: Optional[Callable[[float], np.ndarray]] = None):
        self.net = network
        self.st = structure
        self.walls = list(walls)
        self.f_ext = f_ext
        self.t = network.t
        # pre-compute per-wall node maps: list of (leg, idx, weights, side)
        # (each face of a wall has area W: a wall wetted on both sides has
        # attachments with side +1 on one face and -1 on the other)
        self._maps = []
        for w in self.walls:
            raw, covered, parts = [], {}, []
            for entry in w.attach:
                leg_name, nodes, side = entry[:3]
                leg = network.legs[leg_name]
                dz = leg.length / leg.n
                idx = np.arange(leg.n + 1) if nodes is None else np.asarray(nodes, int)
                wts = _node_weights(leg.n, dz)[idx]
                if len(entry) == 4:
                    # explicit wall area W_i on this leg (Takeuchi 1979 eqs. 31-32); side may
                    # carry a direction cosine
                    parts.append((leg, idx, wts * float(entry[3]) / wts.sum(), float(side)))
                    continue
                raw.append((leg, idx, wts, float(side)))
                covered[float(side)] = covered.get(float(side), 0.0) + wts.sum()
            parts += [(leg, idx, wts * w.area / covered[side], side) for leg, idx, wts, side in raw]
            self._maps.append((w, parts))

        # assemble per-leg linear maps (dense; legs are short):
        #   area_rate_leg = R_leg @ v_struct,   f_struct = sum_leg Fm_leg @ p_leg + f_back
        ndof = self.st.x.shape[0]
        self._R = {name: np.zeros((leg.n + 1, ndof)) for name, leg in network.legs.items()}
        self._Fm = {name: np.zeros((ndof, leg.n + 1)) for name, leg in network.legs.items()}
        self._f_back = np.zeros(ndof)
        self._Fw = []   # per wall: list of (leg name, idx, coefficient row) for wall_forces()
        for w, parts in self._maps:
            rows = []
            for leg, idx, aw, side in parts:
                dz = leg.length / leg.n
                wts = _node_weights(leg.n, dz)[idx]
                self._R[leg.name][idx, :] += np.outer(-side * w.scale * (aw / wts) / leg.area, w.g)
                coef = -side * w.scale * aw
                self._Fm[leg.name][:, idx] += np.outer(w.g, coef)
                self._f_back -= w.g * np.sum(coef) * w.p_back
                rows.append((leg.name, idx, coef))
            self._Fw.append(rows)
        self._R = {k: v for k, v in self._R.items() if np.any(v)}
        self._Fm = {k: v for k, v in self._Fm.items() if np.any(v)}

    def wall_displacements(self):
        return np.array([w.g @ self.st.x for w in self.walls])

    def wall_forces(self):
        """Force on each wall [N], positive in the wall's +x direction."""
        F = np.zeros(len(self.walls))
        for k, (w, rows) in enumerate(zip(self.walls, self._Fw)):
            F[k] = sum(np.sum(coef * (self.net.legs[name].p[idx] - w.p_back)) for name, idx, coef in rows)
        return F

    def step(self):
        for name, leg in self.net.legs.items():
            if name in self._R:
                leg.area_rate[:] = self._R[name] @ self.st.v
            else:
                leg.area_rate[:] = 0.0
        self.net.step()
        dt = getattr(self.net, "dt_last", self.net.dt)
        f = self._f_back.copy()
        for name, Fm in self._Fm.items():
            f += Fm @ self.net.legs[name].p
        if self.f_ext is not None:
            f = f + self.f_ext(self.net.t)
        self.st.step(f, dt)
        self.t = self.net.t

    def run(self, t_end, record: Optional[Callable[["CoupledSystem"], object]] = None):
        times, rec = [self.t], [record(self) if record else None]
        if getattr(self.net, "adaptive", False):
            while self.t < t_end - 1e-12:
                self.step()
                times.append(self.t)
                rec.append(record(self) if record else None)
            return np.array(times), rec
        n_steps = int(round(t_end / self.net.dt))
        for _ in range(n_steps):
            self.step()
            times.append(self.t)
            rec.append(record(self) if record else None)
        return np.array(times), rec
