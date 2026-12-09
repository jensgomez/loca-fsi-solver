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

Distributor (one leg end spread over several joints)
----------------------------------------------------
A leg end may feed several joints k with weights w_k (sum 1), e.g. a break nozzle
entering a 2D sheet over a finite patch instead of at one lattice node.  The end
sees the weighted pressure p_n = sum w_k p_k and its mass flow m_n splits as
w_k m_n into joint k.  This is power-consistent (p_n m_n = sum p_k w_k m_n) and,
with no losses at the patch joints, has the closed form

    m_n = a (R_n - sum w_k S_k / Y_k) / (1 + a sum w_k^2 / Y_k),  a = rho_n A_n / Z_n
    p_k = (S_k + w_k m_n) / Y_k,   S_k = sum_i rA_i R_i / Z_i,  Y_k = sum_i rA_i / Z_i

Boundaries at free leg ends: "closed", ("pressure", p or p(t)),
("velocity", u or u(t)) with u the fluid velocity along the leg's +z axis
(the same convention as locafsi.moc.Pipe).

Flexible-wall area source and friction/gravity follow locafsi.moc: the area
source is integrated along each characteristic with the trapezoidal rule.
"""
from __future__ import annotations

from dataclasses import dataclass, field
import warnings
from typing import Callable, Dict, List, Optional, Union

import numpy as np

from locafsi.moc import G, Break, LOCA_VALID_WINDOW, LOCAWindowWarning, _parse_bc, break_end_state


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
    eos: object = None                # Stage 5b: HEM leg if set (rho, c then from eos at p0, h0)
    h0: float = None                  # initial specific enthalpy [J/kg] for an eos leg
    c_scale: float = 1.0              # eos legs: multiply the eos sound speed (2D network rule 2: sqrt 2)
    n_max: int = None                 # eos legs: cap on the cell count (coarser = more numerical dissipation)
    # filled by Network
    n: int = 0
    c_eff: float = 0.0
    p: np.ndarray = field(default=None, repr=False)
    u: np.ndarray = field(default=None, repr=False)
    area_rate: np.ndarray = field(default=None, repr=False)
    h: np.ndarray = field(default=None, repr=False)        # eos legs only
    rho_n: np.ndarray = field(default=None, repr=False)    # nodal density, eos legs only
    c_n: np.ndarray = field(default=None, repr=False)      # nodal sound speed, eos legs only

    @property
    def variable(self):
        return self.eos is not None

    def mass(self):
        """Fluid mass in the leg [kg] (eos legs; trapezoid)."""
        dz = self.length / self.n
        w = np.full(self.n + 1, dz)
        w[0] = w[-1] = 0.5 * dz
        rho = self.rho_n if self.variable else np.full(self.n + 1, self.rho)
        return self.area * float(np.sum(w * rho))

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
    p_fixed: object = None            # constant or p(t): joint held at this pressure (reservoir)


class FlashingWarning(UserWarning):
    """Two-phase fluid reached a leg listed in ``Network(flash_guard=...)``.

    The 2D lattice and the explicit fluid-structure coupling are verified for
    subcooled fluid only: once a guarded leg flashes, the fixed-step solver can
    run away (HDR study, benchmarks/hdr_v31_1 findings 5-7)."""


@dataclass
class Distributor:
    """Leg end ``end`` = (leg, "start"|"end") spread over ``joints`` with ``weights``."""
    end: tuple
    joints: List[str]
    weights: List[float]


Bc = Union[str, tuple]


class Network:
    def __init__(self, legs: List[Leg], joints: List[Joint], boundaries: Dict[tuple, Bc], dt: float,
                 p0: float = 0.0, u0: Optional[Dict[str, float]] = None,
                 adaptive: Optional[bool] = None, cfl: float = 0.9, dt_max: Optional[float] = None,
                 distributors: List[Distributor] = (), flash_guard=()):
        self.legs = {leg.name: leg for leg in legs}
        self.joints = list(joints)
        self.dt = float(dt)
        self.t = 0.0
        # adaptive time step (all-eos networks only): dt = cfl * min dz / (|u| + c),
        # recomputed every step.  ``dt`` then only sets the grid (cells per leg).
        # default: adaptive when every leg is an eos leg.  A fixed dt with flashed legs
        # gives local Courant numbers << 1 and heavy interpolation diffusion (mass
        # error ~60% at 0.3 s in the Edwards pipe, against ~10% adaptive).
        if adaptive is None:
            adaptive = all(leg.variable for leg in legs)
        self.adaptive = bool(adaptive)
        self.cfl = float(cfl)
        self.dt_max = dt_max
        self.dt_last = self.dt
        if self.adaptive and not all(leg.variable for leg in legs):
            raise ValueError("adaptive time stepping needs every leg to be an eos leg")
        self.wave_speed_adjustment = {}
        self.break_mass_out = {}
        for leg in legs:
            if leg.variable:
                if leg.h0 is None:
                    raise ValueError(f"eos leg {leg.name!r} needs h0")
                r0, c0 = leg.eos.state(float(p0), float(leg.h0))
                leg.rho = r0 if leg.rho is None else leg.rho
                leg.c = c0 * leg.c_scale if leg.c is None else leg.c
                # Courant number <= 1 at the initial sound speed (no wave-speed adjustment:
                # the eos legs use interpolated characteristics)
                leg.n = max(1, int(np.floor(leg.length / (leg.c * self.dt) + 1e-9)))
                if leg.n_max is not None:
                    leg.n = max(1, min(leg.n, int(leg.n_max)))   # Courant < 1: interpolated, stable
                leg.c_eff = leg.length / (leg.n * self.dt)
                self.wave_speed_adjustment[leg.name] = 0.0
            else:
                leg.n = max(1, int(round(leg.length / (leg.c * self.dt))))
                leg.c_eff = leg.length / (leg.n * self.dt)
                self.wave_speed_adjustment[leg.name] = leg.c_eff / leg.c - 1.0
            g_ax = G * np.cos(leg.alpha) if abs(np.cos(leg.alpha)) > 1e-12 else 0.0
            leg.p = float(p0) - leg.rho * g_ax * leg.z
            leg.u = np.full(leg.n + 1, float((u0 or {}).get(leg.name, 0.0)))
            leg.area_rate = np.zeros(leg.n + 1)
            if leg.variable:
                leg.h = np.full(leg.n + 1, float(leg.h0))
                leg.rho_n, leg.c_n, _, _ = leg.eos.props(leg.p, leg.h)
                leg.c_n = leg.c_n * leg.c_scale
        # every leg end must be either in a joint or have a boundary
        used = {}
        for j in self.joints:
            for e in j.ends:
                if e in used:
                    raise ValueError(f"leg end {e} used twice")
                used[e] = j.name
        self.distributors = list(distributors)
        # legs that must stay subcooled: name or name prefix
        self.flash_guard = tuple(flash_guard)
        self.flash_time = None
        self.flash_legs = []
        jnames = {j.name: j for j in self.joints}
        self._dist_of = {}                   # joint name -> (distributor index, weight)
        for d_i, d in enumerate(self.distributors):
            if d.end in used:
                raise ValueError(f"leg end {d.end} used twice")
            used[d.end] = f"distributor{d_i}"
            w = np.asarray(d.weights, float)
            if len(w) != len(d.joints) or np.any(w < 0) or w.sum() <= 0:
                raise ValueError("distributor weights must be non-negative, one per joint")
            d.weights = list(w / w.sum())
            for jn, wk in zip(d.joints, d.weights):
                j = jnames[jn]
                if j.p_fixed is not None or any(v > 0 for v in j.loss.values()):
                    raise ValueError(f"distributor joint {jn!r} must have no losses and no fixed pressure")
                if jn in self._dist_of:
                    raise ValueError(f"joint {jn!r} in two distributors")
                if self.legs[j.ends[0][0]].variable != self.legs[d.end[0]].variable:
                    raise ValueError(f"distributor at {jn!r} mixes eos and constant-property legs")
                self._dist_of[jn] = (d_i, wk)
        self.boundaries = {}
        for leg in legs:
            for end in ("start", "end"):
                key = (leg.name, end)
                if key in used:
                    continue
                bc = boundaries.get(key, "closed")
                if isinstance(bc, Break):
                    if not leg.variable:
                        raise ValueError(f"break at {key} needs an eos leg")
                    self.boundaries[key] = ("break", bc)
                    self.break_mass_out[key] = 0.0
                else:
                    self.boundaries[key] = _parse_bc(bc)
        for key in boundaries:
            if key in used:
                raise ValueError(f"leg end {key} has both a joint and a boundary")
        for j in self.joints:
            kinds = {self.legs[n].variable for n, _ in j.ends}
            if len(kinds) > 1:
                raise ValueError(f"joint {j.name!r} mixes eos and constant-property legs")
        for j in self.joints:
            j.p = float(np.mean([self._end_value(self.legs[n].p, e) for n, e in j.ends]))
            if j.p_fixed is not None and not callable(j.p_fixed):
                j.p = float(j.p_fixed)

    # ------------------------------------------------------------------
    @staticmethod
    def _end_value(arr, end):
        return arr[0] if end == "start" else arr[-1]

    def _g_axial(self, leg):
        return G * np.cos(leg.alpha) if abs(np.cos(leg.alpha)) > 1e-12 else 0.0

    def _step_constant(self, leg, dt, arrivals, new):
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
        arrivals[(leg.name, "start")] = dict(R=cm[1] + 0.5 * (S[1] + S[0]), Z=rc, rho=leg.rho)
        # end end: C+ arrives: p + rc u = an; v = +u
        arrivals[(leg.name, "end")] = dict(R=cp[-2] + 0.5 * (S[-2] + S[-1]), Z=rc, rho=leg.rho)
        new[leg.name] = (p_new, u_new, None)

    def _step_variable(self, leg, dt, arrivals, new):
        """HEM leg: interpolated characteristics with local rho, c (as moc.BlowdownPipe)."""
        n = leg.n
        dz = leg.length / n
        p, u, h, rho, c = leg.p, leg.u, leg.h, leg.rho_n, leg.c_n
        Fn = self._g_axial(leg) + (leg.friction / (2 * leg.diameter)) * u * np.abs(u)
        S = -rho * c**2 * leg.area_rate * dt

        def foot(q, i, s):
            j = np.clip(i - np.sign(s).astype(int), 0, n)
            return q[i] + np.abs(s) * (q[j] - q[i])

        def feet(i, lam):
            s = np.clip(lam * dt / dz, -1.0, 1.0)
            return [foot(q, i, s) for q in (p, u, rho, c, Fn, S, h)]

        p_new, u_new, h_new = p.copy(), u.copy(), h.copy()
        if n > 1:
            i = np.arange(1, n)
            pR, uR, rR, cR, FR, SR, _ = feet(i, u[i] + c[i])
            pS, uS, rS, cS, FS, SS, _ = feet(i, u[i] - c[i])
            ZR, ZS = rR * cR, rS * cS
            a = pR + ZR * uR - ZR * FR * dt + 0.5 * (SR + S[i])
            b = pS - ZS * uS + ZS * FS * dt + 0.5 * (SS + S[i])
            u_new[i] = (a - b) / (ZR + ZS)
            p_new[i] = a - ZR * u_new[i]
            pO, _, rO, _, _, _, hO = feet(i, u[i])
            h_new[i] = hO + (p_new[i] - pO) / rO
        # ends: arriving characteristic and particle path (used when fluid leaves the leg)
        for end, i0, sgn in (("start", np.array([0]), -1.0), ("end", np.array([n]), 1.0)):
            lam = u[i0] + sgn * c[i0]              # C- at the start, C+ at the end
            pf, uf, rf, cf, Ff, Sf, hf = (q[0] for q in feet(i0, lam))
            Z = float(rf * cf)
            # p + Z v_in = R, v_in = sgn * u
            R = float(pf + sgn * Z * uf - Z * sgn * Ff * dt + 0.5 * (Sf + S[i0[0]]))
            pO, _, rO, _, _, _, hO = (q[0] for q in feet(i0, np.where(sgn * u[i0] > 0, u[i0], 0.0)))
            arrivals[(leg.name, end)] = dict(
                R=R, Z=Z, rho=float(rho[i0[0]]),
                foot=(float(pf), float(sgn * (uf - Ff * dt)), float(hf)),
                path=(float(hO), float(pO), float(rO)), h_end=float(h[i0[0]]))
        new[leg.name] = (p_new, u_new, h_new)

    def _adaptive_dt(self):
        dt = np.inf
        for leg in self.legs.values():
            dz = leg.length / leg.n
            dt = min(dt, self.cfl * dz / float(np.max(np.abs(leg.u) + leg.c_n)))
        return min(dt, self.dt_max) if self.dt_max else dt

    def step(self) -> None:
        dt = self._adaptive_dt() if self.adaptive else self.dt
        self.dt_last = dt
        arrivals = {}          # (leg, end) -> dict(R, Z, rho, ...) with p + Z v_in = R
        new = {}
        for leg in self.legs.values():
            if leg.variable:
                self._step_variable(leg, dt, arrivals, new)
            else:
                self._step_constant(leg, dt, arrivals, new)
        t1 = self.t + dt

        def set_end(leg, end, p, v_in, h=None):
            p_new, u_new, h_new = new[leg.name]
            idx = 0 if end == "start" else -1
            p_new[idx] = p
            u_new[idx] = -v_in if end == "start" else v_in
            if h_new is not None:
                if h is None:                      # isentropic change of the end node
                    hO, pO, rO = arrivals[(leg.name, end)]["path"]
                    h = hO + (p - pO) / rO
                h_new[idx] = h

        # distributors: solve the coupled patch first (closed form, see module docstring)
        jmap = {j.name: j for j in self.joints}
        m_dist = []
        for d in self.distributors:
            a_n = arrivals[d.end]
            rA_n = a_n["rho"] * self.legs[d.end[0]].area
            num, den = a_n["R"], 1.0
            for jn, wk in zip(d.joints, d.weights):
                arr = [arrivals[e] for e in jmap[jn].ends]
                rA = np.array([a["rho"] * self.legs[n].area for a, (n, _) in zip(arr, jmap[jn].ends)])
                Y = float(np.sum(rA / np.array([a["Z"] for a in arr])))
                S = float(np.sum(rA * np.array([a["R"] for a in arr]) / np.array([a["Z"] for a in arr])))
                num -= wk * S / Y
                den += rA_n / a_n["Z"] * wk * wk / Y
            m_dist.append(rA_n / a_n["Z"] * num / den)
        h_joint = {}

        for j in self.joints:
            legs = [self.legs[n] for n, _ in j.ends]
            arr = [arrivals[e] for e in j.ends]
            R = np.array([a["R"] for a in arr])
            Z = np.array([a["Z"] for a in arr])
            rho = np.array([a["rho"] for a in arr])
            rA = rho * np.array([leg.area for leg in legs])
            K = np.array([j.loss.get(leg.name, 0.0) for leg in legs])
            m_x = 0.0                                   # extra mass inflow from a distributor
            if j.name in self._dist_of:
                d_i, wk = self._dist_of[j.name]
                m_x = wk * m_dist[d_i]
                pj = float((np.sum(rA * R / Z) + m_x) / np.sum(rA / Z))
            elif j.p_fixed is not None:
                pj = float(j.p_fixed(t1) if callable(j.p_fixed) else j.p_fixed)
            else:
                pj = float(np.sum(rA * R / Z) / np.sum(rA / Z))
                if np.any(K > 0):
                    pj = self._solve_joint(pj, R, Z, rA, K, rho)
            v = self._v_in(pj, R, Z, K, rho)
            p_leg = R - Z * v
            if legs[0].variable:
                # mixing: inflowing legs carry their (isentropically adjusted) enthalpy to p_J;
                # legs the fluid leaves the joint through receive the mixed enthalpy
                h_in = np.array([a["path"][0] + (pi - a["path"][1]) / a["path"][2] for a, pi in zip(arr, p_leg)])
                m_in = np.where(v > 0, rA * v, 0.0)
                num_h = float(np.sum(m_in * (h_in + (pj - p_leg) / rho)))
                den_h = float(m_in.sum())
                if m_x > 0:                             # distributor fluid flowing into the joint
                    d = self.distributors[self._dist_of[j.name][0]]
                    a_n = arrivals[d.end]
                    num_h += m_x * (a_n["path"][0] + (pj - a_n["path"][1]) / a_n["path"][2])
                    den_h += m_x
                h_j = num_h / den_h if den_h > 0 else None
                h_joint[j.name] = (h_j if h_j is not None else float(np.mean(h_in)), pj, float(np.mean(rho)))
                for (leg, (name, end)), pi, vi, a, hi in zip(zip(legs, j.ends), p_leg, v, arr, h_in):
                    h = hi if (vi > 0 or h_j is None) else h_j + (pi - pj) / a["rho"]
                    set_end(leg, end, pi, vi, h)
            else:
                for (leg, (name, end)), pi, vi in zip(zip(legs, j.ends), p_leg, v):
                    set_end(leg, end, pi, vi)
            j.p = pj

        for d, m_n in zip(self.distributors, m_dist):
            leg = self.legs[d.end[0]]
            a_n = arrivals[d.end]
            p_n = float(sum(wk * jmap[jn].p for jn, wk in zip(d.joints, d.weights)))
            v_n = (a_n["R"] - p_n) / a_n["Z"]
            h = None
            if leg.variable and v_n < 0:                # fluid leaves the patch into the leg
                hs = [h_joint[jn] for jn in d.joints]
                h = float(sum(wk * (hj + (p_n - pk) / rk) for (hj, pk, rk), wk in zip(hs, d.weights)))
            set_end(leg, d.end[1], p_n, v_n, h)

        for (name, end), (kind, fn) in self.boundaries.items():
            leg = self.legs[name]
            a = arrivals[(name, end)]
            R, Z = a["R"], a["Z"]
            sgn = -1.0 if end == "start" else 1.0        # v_in = sgn * u
            if kind == "velocity":
                v_in = sgn * fn(t1)
                set_end(leg, end, R - Z * v_in, v_in)
            elif kind == "pressure":
                p = fn(t1)
                set_end(leg, end, p, (R - p) / Z)
            else:                                          # break
                brk = fn
                Ab = brk.area_at(t1)
                pf, vf, hf = a["foot"]
                st = break_end_state(leg.eos, brk, Ab, leg.area, pf, vf, hf, getattr(leg.eos, "p_min", 1e3))
                if st is None:                             # not open, or no driving pressure
                    set_end(leg, end, R, 0.0)
                else:
                    pe, ve, he = st
                    set_end(leg, end, pe, ve, he)
                    re = float(leg.eos.props(pe, he)[0])
                    self.break_mass_out[(name, end)] += re * ve * leg.area * dt

        for leg in self.legs.values():
            leg.p, leg.u, h_new = new[leg.name]
            if leg.variable:
                leg.h = h_new
                leg.rho_n, leg.c_n, _, x_n = leg.eos.props(leg.p, leg.h)
                if leg.c_scale != 1.0:
                    leg.c_n = leg.c_n * leg.c_scale
                if (self.flash_guard and self.flash_time is None and np.any(x_n > 0)
                        and leg.name.startswith(self.flash_guard)):
                    self.flash_legs.append(leg.name)
        self.t = t1
        if self.flash_legs and self.flash_time is None:
            self.flash_time = t1
            warnings.warn(f"two-phase fluid in guarded leg(s) {self.flash_legs[:5]} at t = {t1 * 1e3:.1f} ms: "
                          "the solver is verified for subcooled fluid there; later results are not reliable.",
                          FlashingWarning, stacklevel=2)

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
        if self.break_mass_out and t_end > LOCA_VALID_WINDOW:
            warnings.warn(f"Network blowdown run to t = {t_end:.3g} s: results after {LOCA_VALID_WINDOW} s are "
                          "outside the verified window.", LOCAWindowWarning, stacklevel=2)
        times, rec = [self.t], [record(self) if record else None]
        if self.adaptive:
            while self.t < t_end - 1e-12:
                self.step()
                times.append(self.t)
                rec.append(record(self) if record else None)
            return np.array(times), rec
        n_steps = int(round(t_end / self.dt))
        for _ in range(n_steps):
            self.step()
            times.append(self.t)
            rec.append(record(self) if record else None)
        return np.array(times), rec

    def fluid_mass(self) -> float:
        """Acoustic mass perturbation sum A (p / c^2) dz (trapezoid) [kg], for conservation checks."""
        tot = 0.0
        for leg in self.legs.values():
            if leg.variable:
                continue
            dz = leg.length / leg.n
            w = np.full(leg.n + 1, dz)
            w[0] = w[-1] = 0.5 * dz
            tot += leg.area * np.sum(w * leg.p) / leg.c_eff**2
        return tot
