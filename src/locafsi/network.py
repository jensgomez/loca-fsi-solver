"""Leg/joint network solved by the Method of Characteristics (Stage 2).

A network is a set of legs (1D pipes, each with its own flow area, density
and sound speed) whose ends meet at joints or end in boundaries.  This is the
MULTIFLEX topology (Takeuchi 1982, refs. in docs/PLAN.md), with up to any
number of legs per joint.

Time step
---------
All legs advance with one dt at Courant number 1.  Each leg gets
n_i = max(1, round(L_i / (c_i dt))) cells and its sound speed is adjusted to
c_i' = L_i / (n_i dt) (wave-speed adjustment).  The relative adjustment is
reported in ``Network.wave_speed_adjustment``; choose dt so it stays small.

Joint model (acoustic limit, dynamic head neglected)
----------------------------------------------------
For leg i at a joint, let v_i be the velocity INTO the joint and Z_i = rho_i c_i.
The characteristic arriving from the leg gives p_i + Z_i v_i = R_i.  The joint
has one pressure p_J, with a loss on each leg:

    p_i = p_J + K_i rho_i v_i |v_i| / 2        (inflow loses pressure)
    sum_i rho_i A_i v_i = 0                    (mass balance)

With all K_i = 0 this is the linear junction rule
p_J = sum(A_i R_i / c_i) / sum(A_i / c_i); otherwise p_J is found by Newton
iteration on the monotone mass balance.

Boundaries at free leg ends: "closed", ("pressure", p or p(t)),
("velocity", u or u(t)) with u the fluid velocity along the leg's +z axis
(the same convention as locafsi.moc.Pipe).

Flexible-wall area source and friction/gravity follow locafsi.moc: the area
source is integrated along each characteristic with the trapezoidal rule.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from typing import Callable, Dict, List, Optional, Union

import numpy as np

from locafsi.moc import G, _parse_bc


@dataclass
class Leg:
    name: str
    length: float
    area: float
    rho: float
    c: float
    diameter: float = 1.0
    friction: float = 0.0
    alpha: float = np.pi / 2
    # filled by Network
    n: int = 0
    c_eff: float = 0.0
    p: np.ndarray = field(default=None, repr=False)
    u: np.ndarray = field(default=None, repr=False)
    area_rate: np.ndarray = field(default=None, repr=False)

    @property
    def Z(self):
        return self.rho * self.c_eff

    @property
    def z(self):
        return np.linspace(0.0, self.length, self.n + 1)


@dataclass
class Joint:
    name: str
    ends: List[tuple]                 # (leg name, "start" | "end")
    loss: Dict[str, float] = field(default_factory=dict)   # K per leg name
    p: float = 0.0


Bc = Union[str, tuple]


class Network:
    def __init__(self, legs: List[Leg], joints: List[Joint], boundaries: Dict[tuple, Bc], dt: float,
                 p0: float = 0.0, u0: Optional[Dict[str, float]] = None):
        self.legs = {leg.name: leg for leg in legs}
        self.joints = list(joints)
        self.dt = float(dt)
        self.t = 0.0
        self.wave_speed_adjustment = {}
        for leg in legs:
            leg.n = max(1, int(round(leg.length / (leg.c * self.dt))))
            leg.c_eff = leg.length / (leg.n * self.dt)
            self.wave_speed_adjustment[leg.name] = leg.c_eff / leg.c - 1.0
            g_ax = G * np.cos(leg.alpha) if abs(np.cos(leg.alpha)) > 1e-12 else 0.0
            leg.p = float(p0) - leg.rho * g_ax * leg.z
            leg.u = np.full(leg.n + 1, float((u0 or {}).get(leg.name, 0.0)))
            leg.area_rate = np.zeros(leg.n + 1)
        # every leg end must be either in a joint or have a boundary
        used = {}
        for j in self.joints:
            for e in j.ends:
                if e in used:
                    raise ValueError(f"leg end {e} used twice")
                used[e] = j.name
        self.boundaries = {}
        for leg in legs:
            for end in ("start", "end"):
                key = (leg.name, end)
                if key in used:
                    continue
                self.boundaries[key] = _parse_bc(boundaries.get(key, "closed"))
        for key in boundaries:
            if key in used:
                raise ValueError(f"leg end {key} has both a joint and a boundary")
        for j in self.joints:
            j.p = float(np.mean([self._end_value(self.legs[n].p, e) for n, e in j.ends]))

    # ------------------------------------------------------------------
    @staticmethod
    def _end_value(arr, end):
        return arr[0] if end == "start" else arr[-1]

    def _g_axial(self, leg):
        return G * np.cos(leg.alpha) if abs(np.cos(leg.alpha)) > 1e-12 else 0.0

    def step(self) -> None:
        dt = self.dt
        arrivals = {}          # (leg, end) -> R with p + Z v_in = R
        new = {}
        for leg in self.legs.values():
            rc = leg.Z
            F = self._g_axial(leg) + (leg.friction / (2 * leg.diameter)) * leg.u * np.abs(leg.u)
            S = -leg.rho * leg.c_eff**2 * leg.area_rate * dt
            cp = leg.p + rc * leg.u - rc * F * dt
            cm = leg.p - rc * leg.u + rc * F * dt
            p_new = np.empty_like(leg.p)
            u_new = np.empty_like(leg.u)
            if leg.n > 1:
                a = cp[:-2] + 0.5 * (S[:-2] + S[1:-1])
                b = cm[2:] + 0.5 * (S[2:] + S[1:-1])
                p_new[1:-1] = 0.5 * (a + b)
                u_new[1:-1] = (a - b) / (2 * rc)
            # start end: C- arrives: p - rc u = b0; inflow velocity into joint v = -u
            arrivals[(leg.name, "start")] = cm[1] + 0.5 * (S[1] + S[0])
            # end end: C+ arrives: p + rc u = an; v = +u
            arrivals[(leg.name, "end")] = cp[-2] + 0.5 * (S[-2] + S[-1])
            new[leg.name] = (p_new, u_new)
        t1 = self.t + dt

        def set_end(leg, end, p, v_in):
            p_new, u_new = new[leg.name]
            idx = 0 if end == "start" else -1
            p_new[idx] = p
            u_new[idx] = -v_in if end == "start" else v_in

        for j in self.joints:
            legs = [self.legs[n] for n, _ in j.ends]
            R = np.array([arrivals[e] for e in j.ends])
            Z = np.array([leg.Z for leg in legs])
            rA = np.array([leg.rho * leg.area for leg in legs])
            K = np.array([j.loss.get(leg.name, 0.0) for leg in legs])
            rho = np.array([leg.rho for leg in legs])
            pj = float(np.sum(rA * R / Z) / np.sum(rA / Z))
            if np.any(K > 0):
                pj = self._solve_joint(pj, R, Z, rA, K, rho)
            v = self._v_in(pj, R, Z, K, rho)
            p_leg = R - Z * v
            for (leg, (name, end)), pi, vi in zip(zip(legs, j.ends), p_leg, v):
                set_end(leg, end, pi, vi)
            j.p = pj

        for (name, end), (kind, fn) in self.boundaries.items():
            leg = self.legs[name]
            R = arrivals[(name, end)]
            sgn = -1.0 if end == "start" else 1.0        # v_in = sgn * u
            if kind == "velocity":
                v_in = sgn * fn(t1)
                set_end(leg, end, R - leg.Z * v_in, v_in)
            else:
                p = fn(t1)
                set_end(leg, end, p, (R - p) / leg.Z)

        for leg in self.legs.values():
            leg.p, leg.u = new[leg.name]
        self.t = t1

    @staticmethod
    def _v_in(pj, R, Z, K, rho):
        # solve K rho v|v|/2 + Z v = R - pj for each leg (monotone in v)
        rhs = R - pj
        v = rhs / Z
        m = K > 0
        if np.any(m):
            k = 0.5 * K[m] * rho[m]
            r = rhs[m]
            # k v|v| + Z v = r  ->  v = sign(r) * (-Z + sqrt(Z^2 + 4 k |r|)) / (2k)
            v[m] = np.sign(r) * (-Z[m] + np.sqrt(Z[m] ** 2 + 4 * k * np.abs(r))) / (2 * k)
        return v

    def _solve_joint(self, pj, R, Z, rA, K, rho, tol=1e-12, maxit=50):
        for _ in range(maxit):
            v = self._v_in(pj, R, Z, K, rho)
            f = np.sum(rA * v)
            dv = -1.0 / (Z + K * rho * np.abs(v))            # dv/dpj
            df = np.sum(rA * dv)
            d = f / df
            pj -= d
            if abs(d) <= tol * (abs(pj) + 1.0):
                break
        return pj

    def run(self, t_end: float, record: Optional[Callable[["Network"], object]] = None):
        n_steps = int(round(t_end / self.dt))
        times, rec = [self.t], [record(self) if record else None]
        for _ in range(n_steps):
            self.step()
            times.append(self.t)
            rec.append(record(self) if record else None)
        return np.array(times), rec

    def fluid_mass(self) -> float:
        """Acoustic mass perturbation sum A (p / c^2) dz (trapezoid) [kg], for conservation checks."""
        tot = 0.0
        for leg in self.legs.values():
            dz = leg.length / leg.n
            w = np.full(leg.n + 1, dz)
            w[0] = w[-1] = 0.5 * dz
            tot += leg.area * np.sum(w * leg.p) / leg.c_eff**2
        return tot
