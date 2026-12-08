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

import warnings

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


# ----------------------------------------------------------------------------
#: Transient window [s] over which blowdown results are verified.  Internals loads
#: come mostly from the first ~100 ms (subcooled decompression), which converges
#: well; later results carry the first-order mass error of the two-phase MOC.
LOCA_VALID_WINDOW = 0.5


class LOCAWindowWarning(UserWarning):
    """Results requested beyond LOCA_VALID_WINDOW."""


class Break:
    """Break to ambient at a leg end (Stage 5).

    Opening area A_b(t) ramps linearly from 0 to ``area`` over ``t_open``.
    The pipe-end state (p_e, h_e) is the stagnation state of the flow through
    the opening; its mass flux G [kg/m^2 s] comes from ``model``:

      "hem"        homogeneous equilibrium critical flow: isentropic nozzle
                   expansion, G = max over throat pressures p_t >= p_amb of
                   rho(p_t) sqrt(2 (h_e - h(p_t))).  Chokes automatically.
      "subcooled"  max(Bernoulli to saturation, HEM):
                   G = max(sqrt(2 rho_e (p_e - p_sat(h_e))), G_hem).  The
                   Bernoulli-to-p_sat term approximates subcooled critical flow
                   (Zaloudek; close to Henry-Fauske for strongly subcooled water)
                   and gives more flow than HEM while the break sees liquid.
      "bernoulli"  incompressible orifice to ambient, G = sqrt(2 rho_e (p_e - p_amb)),
                   no choking (an upper bound).

    All are multiplied by the discharge coefficient ``cd``.  The pipe end
    itself cannot exceed the local sound speed (see ``break_end_state``).

    ASSUMPTION A4 (docs/PLAN.md): MULTIFLEX's own critical-flow model is not
    documented in the papers; "hem" is the default because it is consistent
    with the HEM fluid.  "subcooled" is the recommended sensitivity case for
    loads, since lower break flow can mean lower (non-conservative) loads.
    """

    MODELS = ("hem", "subcooled", "bernoulli")

    def __init__(self, area, p_amb=1.0e5, t_open=0.0, cd=1.0, model="hem"):
        if model not in self.MODELS:
            raise ValueError(f"unknown break model {model!r}; choose from {self.MODELS}")
        self.area, self.p_amb, self.t_open, self.cd = float(area), float(p_amb), float(t_open), float(cd)
        self.model = model

    def area_at(self, t):
        if self.t_open <= 0.0:
            return self.area
        return self.area * min(1.0, max(0.0, t / self.t_open))

    def flux_along_isentrope(self, eos, pg, rho, h):
        """G for each stagnation state k on one isentrope (pg descending to p_amb)."""
        dp_amb = np.maximum(pg - self.p_amb, 0.0)
        if self.model == "bernoulli":
            return self.cd * np.sqrt(2.0 * rho * dp_amb)
        # HEM nozzle: from state k, throat at any j >= k (lower pressure, same isentrope)
        dh = h[:, None] - h[None, :]
        k_idx = np.arange(len(pg))
        mask = k_idx[None, :] >= k_idx[:, None]
        G2 = np.where(mask & (dh > 0), 2.0 * dh, 0.0) * rho[None, :] ** 2
        G = np.sqrt(G2.max(axis=1))
        if self.model == "subcooled":
            p_sat = getattr(eos, "p_sat_of_h")(h)
            sub = np.where(pg > p_sat, np.sqrt(2.0 * rho * np.maximum(pg - np.maximum(p_sat, self.p_amb), 0.0)), 0.0)
            G = np.maximum(G, sub)
        return self.cd * G


class BlowdownPipe:
    """Single leg with variable fluid properties (HEM water), Stage 5.

    Nonlinear MOC on a fixed grid with interpolated characteristics
    (specified time intervals): dt = cfl * min dz / (|u| + c), first order.
    Unknowns per node: p, u, h; rho and c come from the equation of state.

        C+/C-: dp +/- rho c du = (-/+ rho c F - rho c^2 (dA/dt)/A) dt
               along dz/dt = u +/- c, coefficients at the foot;
        path : dh = dp / rho                       along dz/dt = u
               (isentropic; heat input and friction heating neglected).

    Left end closed; right end "closed" or a ``Break``.
    """

    def __init__(self, length, n_cells, area, eos, p0, h0, *, diameter=None, friction=0.0,
                 right="closed", cfl=0.9, p_floor=None):
        self.L, self.n, self.A = float(length), int(n_cells), float(area)
        self.D = float(diameter) if diameter else np.sqrt(4 * self.A / np.pi)
        self.f = float(friction)
        self.eos = eos
        self.dz = self.L / self.n
        self.z = np.linspace(0, self.L, self.n + 1)
        self.p = np.full(self.n + 1, float(p0))
        self.h = np.full(self.n + 1, float(h0))
        self.u = np.zeros(self.n + 1)
        self.right = right
        self.cfl = float(cfl)
        self.t = 0.0
        self.break_mass_out = 0.0          # integrated break outflow [kg]
        self.p_floor = p_floor if p_floor is not None else getattr(eos, "p_min", 1e3)
        self._update_props()

    def _update_props(self):
        self.rho, self.c, _, self.x = self.eos.props(self.p, self.h)

    def mass(self):
        w = np.full(self.n + 1, self.dz)
        w[0] = w[-1] = 0.5 * self.dz
        return self.A * np.sum(w * self.rho)

    def _F(self, u, rho):
        return (self.f / (2 * self.D)) * u * np.abs(u)

    def step(self):
        p, u, h, rho, c = self.p, self.u, self.h, self.rho, self.c
        dz = self.dz
        dt = self.cfl * dz / np.max(np.abs(u) + c)
        n = self.n

        def foot(q, i, s):
            # value at z_i - s*dz (|s| <= 1): signed foot of a characteristic
            # or particle path with speed lambda, s = lambda dt / dz.
            j = np.clip(i - np.sign(s).astype(int), 0, n)
            return q[i] + np.abs(s) * (q[j] - q[i])

        p_new, u_new, h_new = p.copy(), u.copy(), h.copy()
        i = np.arange(1, n)
        sR = np.clip(dt * (u[i] + c[i]) / dz, -1, 1)     # C+ : speed u + c
        sS = np.clip(dt * (u[i] - c[i]) / dz, -1, 1)     # C- : speed u - c
        sO = np.clip(dt * u[i] / dz, -1, 1)              # particle path
        pR, uR, rR, cR = (foot(q, i, sR) for q in (p, u, rho, c))
        pS, uS, rS, cS = (foot(q, i, sS) for q in (p, u, rho, c))
        ZR, ZS = rR * cR, rS * cS
        a = pR + ZR * uR - ZR * self._F(uR, rR) * dt
        b = pS - ZS * uS + ZS * self._F(uS, rS) * dt
        u_new[i] = (a - b) / (ZR + ZS)
        p_new[i] = a - ZR * u_new[i]
        hO, pO, rO = (foot(q, i, sO) for q in (h, p, rho))
        h_new[i] = hO + (p_new[i] - pO) / rO

        # left end: closed (u = 0), C- from node 1 side
        th = np.clip(dt * c[0] / dz, 0, 1)
        pS0, uS0, rS0, cS0 = (q[0] + th * (q[1] - q[0]) for q in (p, u, rho, c))
        u_new[0] = 0.0
        p_new[0] = pS0 - rS0 * cS0 * uS0
        h_new[0] = h[0] + (p_new[0] - p[0]) / rho[0]

        # right end, C+ from node n-1 side
        th = np.clip(dt * (u[n] + c[n]) / dz, 0, 1)
        pR1, uR1, rR1, cR1 = (q[n] + th * (q[n - 1] - q[n]) for q in (p, u, rho, c))
        Z = rR1 * cR1
        Rn = pR1 + Z * uR1 - Z * self._F(uR1, rR1) * dt
        thO = np.clip(dt * max(u[n], 0.0) / dz, 0, 1)
        hO = h[n] + thO * (h[n - 1] - h[n])
        pO = p[n] + thO * (p[n - 1] - p[n])
        rO = rho[n] + thO * (rho[n - 1] - rho[n])
        t1 = self.t + dt
        if self.right == "closed":
            u_new[n] = 0.0
            p_new[n] = Rn
            h_new[n] = hO + (p_new[n] - pO) / rO
        else:
            brk = self.right
            Ab = brk.area_at(t1)
            hR1 = h[n] + th * (h[n - 1] - h[n])
            st = break_end_state(self.eos, brk, Ab, self.A, pR1, uR1 - self._F(uR1, rR1) * dt,
                                 hR1, self.p_floor)
            if st is None:                     # break not open, or no driving pressure
                u_new[n] = 0.0 if Ab <= 0.0 else u[n]
                p_new[n] = Rn - Z * u_new[n]
                h_new[n] = hO + (p_new[n] - pO) / rO
            else:
                p_new[n], u_new[n], h_new[n] = st
            r_e = float(self.eos.props(p_new[n], h_new[n])[0])
            self.break_mass_out += r_e * u_new[n] * self.A * dt

        p_new = np.maximum(p_new, self.p_floor)
        self.p, self.u, self.h = p_new, u_new, h_new
        self._update_props()
        self.t = t1
        return dt

    def run(self, t_end, record=None):
        if t_end > LOCA_VALID_WINDOW:
            warnings.warn(
                f"Blowdown run to t = {t_end:.3g} s: results after {LOCA_VALID_WINDOW} s are outside the "
                "verified window (MOC mass balance is first order once the pipe flashes; see "
                "benchmarks/edwards_pipe). Use them with care.", LOCAWindowWarning, stacklevel=2)
        times, rec = [self.t], [record(self) if record else None]
        while self.t < t_end:
            self.step()
            times.append(self.t)
            rec.append(record(self) if record else None)
        return np.array(times), rec



def _isentrope(eos, p_c, h_c, pg):
    """Enthalpy along the HEM isentrope through (p_c, h_c) at pressures pg <= p_c.

    Subcooled liquid: dh = dp / rho with rho frozen at the start value (the
    liquid is nearly incompressible).  Two-phase: constant mixture entropy,
    x = (s - s_f)/(s_g - s_f), h = h_f + x (h_g - h_f), from the saturation
    table, so the flashing point and the mixture branch are exact.
    """
    sat = eos.sat
    hf_c = float(sat(p_c, "hf"))
    if h_c > hf_c:                                  # already two-phase
        x_c = (h_c - hf_c) / (float(sat(p_c, "hg")) - hf_c)
        s0 = float(sat(p_c, "sf")) + x_c * (float(sat(p_c, "sg")) - float(sat(p_c, "sf")))
        liq = np.zeros(pg.shape, bool)
        hl = None
    else:
        rho_c = float(eos.props(p_c, h_c)[0])
        hl = h_c + (pg - p_c) / rho_c
        liq = hl <= sat(pg, "hf")
        k = int(np.argmin(liq)) if not liq.all() else len(pg)
        if k == len(pg):
            return hl
        # flash point between pg[k-1] (liquid) and pg[k]: refine by bisection
        a, b = pg[k - 1], pg[k]
        for _ in range(50):
            m = 0.5 * (a + b)
            if h_c + (m - p_c) / rho_c <= float(sat(m, "hf")):
                a = m
            else:
                b = m
        s0 = float(sat(a, "sf"))
    sf, sg = sat(pg, "sf"), sat(pg, "sg")
    hf, hg = sat(pg, "hf"), sat(pg, "hg")
    x = np.clip((s0 - sf) / (sg - sf), 0.0, 1.0)
    h2 = hf + x * (hg - hf)
    return np.where(liq, hl, h2) if liq.any() else h2


def break_end_state(eos, brk, Ab, A, p_c, u_c, h_c, p_floor, n_grid=200):
    """End state (p_e, u_e, h_e) of a pipe end discharging through ``brk`` (Stage 5).

    The end state lies on the outgoing simple wave from the interior state
    (p_c, u_c, h_c):  u_e = u_c + integral_{p_e}^{p_c} dp / (rho c)  along the
    isentrope h = h_c + integral dp / rho.  The integral is taken numerically,
    so the jump of the HEM sound speed at saturation (about 1000 -> 20 m/s)
    is handled exactly; a single linearised impedance would grossly under-
    predict the exit velocity once the fluid flashes.

    The pressure is the subsonic root of rho_e u_e A = G(p_e) A_b, with
    p_e >= p_star where u_e = c_e.  If the break would take more than the
    sonic end state delivers, the end is choked at p_star.
    """
    lo = max(brk.p_amb, p_floor)
    if Ab <= 0.0 or p_c <= lo:
        return None
    pg = np.geomspace(p_c, lo, n_grid)                      # descending
    h = _isentrope(eos, p_c, h_c, pg)
    rho, c, _, _ = eos.props(pg, h)
    w = 1.0 / (rho * c)
    u = u_c + np.concatenate([[0.0], np.cumsum(0.5 * (w[1:] + w[:-1]) * -np.diff(pg))])
    G = brk.flux_along_isentrope(eos, pg, rho, h)
    supersonic = u >= c
    k_star = int(np.argmax(supersonic)) if supersonic.any() else n_grid - 1
    resid = rho * u * A - G * Ab                             # < 0 at p_c (if u_c small)
    sub = resid[: k_star + 1]
    cross = np.nonzero(sub >= 0.0)[0]
    if cross.size == 0:
        k = k_star                                           # choked at the sonic state
        return float(pg[k]), float(u[k]), float(h[k])
    k = int(cross[0])
    if k == 0:
        return float(pg[0]), float(u[0]), float(h[0])
    f = sub[k - 1] / (sub[k - 1] - sub[k])                   # linear interpolation of the root
    return tuple(float(q[k - 1] + f * (q[k] - q[k - 1])) for q in (pg, u, h))
