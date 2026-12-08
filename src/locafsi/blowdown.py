"""Conservative finite-volume blowdown leg (Stage 5 cross-check).

The MOC leg in ``moc.BlowdownPipe`` is the MULTIFLEX-style solver, but it
works on primitive variables and so is not conservative: across a flashing
front, where the HEM sound speed drops from ~1000 to ~20 m/s, it loses mass
at first order in dz (about 12% at 100 cells for an Edwards-type pipe).

``FVBlowdownPipe`` solves the same 1D HEM equations in conservation form

    d/dt [rho, rho u, rho E] + d/dz [rho u, rho u^2 + p, rho u H] = [0, -rho F, 0]

with an HLL flux, MUSCL (minmod) reconstruction of (p, u, h) and SSP-RK2 in
time.  Mass and energy are conserved to round-off, so it is the reference
for mass balance and the cross-check for MOC pressure histories.  F is the
Darcy friction term f u|u| / (2D); friction work is returned to the fluid as
heat, so the pipe is adiabatic and the energy equation has no source.

Left end is a closed wall (mirror ghost cell).  The right end is closed or
a ``moc.Break``; the break face flux uses the same end-state solver as the
MOC leg (outgoing characteristic + isentrope, subsonic root or choked).
"""
from __future__ import annotations

import numpy as np

from .moc import break_end_state


def _minmod(a, b):
    return np.where(a * b > 0, np.sign(a) * np.minimum(np.abs(a), np.abs(b)), 0.0)


class FVBlowdownPipe:
    def __init__(self, length, n_cells, area, eos, p0, h0, *, diameter=None, friction=0.0,
                 right="closed", cfl=0.8, order=2, p_floor=None):
        self.L, self.n, self.A = float(length), int(n_cells), float(area)
        self.D = float(diameter) if diameter else np.sqrt(4 * self.A / np.pi)
        self.f = float(friction)
        self.eos = eos
        self.dz = self.L / self.n
        self.zc = (np.arange(self.n) + 0.5) * self.dz
        self.right = right
        self.cfl = float(cfl)
        self.order = int(order)
        self.p_floor = p_floor if p_floor is not None else getattr(eos, "p_min", 1e3)
        self.t = 0.0
        self.break_mass_out = 0.0
        self.break_energy_out = 0.0
        self._s_bnd = 0.0              # fastest wave at the break face (last step)
        p = np.full(self.n, float(p0))
        h = np.full(self.n, float(h0))
        u = np.zeros(self.n)
        rho, c, _, x = eos.props(p, h)
        self.p, self.u, self.h, self.rho, self.c, self.x = p, u, h, rho, c, x
        self.U = self._cons(rho, u, p, h)

    # -- state conversions -------------------------------------------------
    @staticmethod
    def _cons(rho, u, p, h):
        E = h - p / rho + 0.5 * u * u
        return np.array([rho, rho * u, rho * E])

    def _prim(self, U, p_guess):
        """(rho, rho u, rho E) -> p, u, h by safeguarded Newton on p at fixed (rho, e)."""
        rho = U[0]
        u = U[1] / rho
        e = U[2] / rho - 0.5 * u * u
        eos = self.eos
        lo = np.full_like(rho, self.p_floor)
        hi = np.full_like(rho, eos.p_max)
        p = np.clip(p_guess, lo, hi)
        for _ in range(60):
            r = eos.props(p, e + p / rho)[0] - rho
            lo = np.where(r < 0, p, lo)             # rho_eos increases with p at fixed e
            hi = np.where(r > 0, p, hi)
            dp = 1e-6 * p
            drdp = (eos.props(p + dp, e + (p + dp) / rho)[0] - rho - r) / dp
            with np.errstate(divide="ignore", invalid="ignore"):
                pn = p - r / drdp
            bad = ~np.isfinite(pn) | (pn <= lo) | (pn >= hi)
            pn = np.where(bad, np.sqrt(lo * hi), pn)
            done = np.abs(pn - p) <= 1e-10 * p
            p = pn
            if np.all(done):
                break
        # states that would need p below the floor (deep expansion) are held there
        h = e + p / rho
        return p, u, h

    # -- fluxes --------------------------------------------------------------
    @staticmethod
    def _flux(rho, u, p, h):
        H = h + 0.5 * u * u
        return np.array([rho * u, rho * u * u + p, rho * u * H])

    def _hll(self, WL, WR):
        pL, uL, hL = WL
        pR, uR, hR = WR
        rL, cL, _, _ = self.eos.props(pL, hL)
        rR, cR, _, _ = self.eos.props(pR, hR)
        UL, UR = self._cons(rL, uL, pL, hL), self._cons(rR, uR, pR, hR)
        FL, FR = self._flux(rL, uL, pL, hL), self._flux(rR, uR, pR, hR)
        SL = np.minimum(uL - cL, uR - cR)
        SR = np.maximum(uL + cL, uR + cR)
        Fs = (SR * FL - SL * FR + SL * SR * (UR - UL)) / np.where(SR - SL > 0, SR - SL, 1.0)
        return np.where(SL >= 0, FL, np.where(SR <= 0, FR, Fs))

    def _rhs(self, U, p, u, h, rho, c, t):
        n = self.n
        W = np.array([p, u, h])
        # left ghost: mirror wall; right ghost: mirror (used only for slopes when a break is present)
        Wg = np.concatenate([(W[:, :1] * [[1], [-1], [1]]), W, (W[:, -1:] * [[1], [-1], [1]])], axis=1)
        if self.order >= 2:
            d = _minmod(Wg[:, 1:-1] - Wg[:, :-2], Wg[:, 2:] - Wg[:, 1:-1])
        else:
            d = np.zeros_like(W)
        WLf = W + 0.5 * d          # state on the right face of each cell
        WRf = W - 0.5 * d          # state on the left face of each cell
        WRf[0] = np.maximum(WRf[0], self.p_floor)
        WLf[0] = np.maximum(WLf[0], self.p_floor)
        F = np.empty((3, n + 1))
        # interior faces 1..n-1
        F[:, 1:n] = self._hll(WLf[:, :-1], WRf[:, 1:])
        # left wall face: mirror state
        wl = WRf[:, :1]
        F[:, :1] = self._hll(wl * [[1], [-1], [1]], wl)
        # right face
        if self.right == "closed":
            wr = WLf[:, -1:]
            F[:, n:] = self._hll(wr, wr * [[1], [-1], [1]])
        else:
            brk = self.right
            Ab = brk.area_at(t)
            st = break_end_state(self.eos, brk, Ab, self.A, p[-1], u[-1], h[-1], self.p_floor)
            if st is None:
                wr = WLf[:, -1:]
                F[:, n:] = self._hll(wr, wr * [[1], [-1], [1]])
            else:
                pe, ue, he = st
                re, ce, _, _ = self.eos.props(pe, he)
                re = float(re)
                self._s_bnd = max(self._s_bnd, abs(ue) + float(ce))
                F[:, n] = self._flux(re, ue, pe, he)
        dU = -(F[:, 1:] - F[:, :-1]) / self.dz
        dU[1] -= rho * (self.f / (2 * self.D)) * u * np.abs(u)
        return dU, F[:, n] * self.A

    def _decode(self, U, p_guess):
        p, u, h = self._prim(U, p_guess)
        rho, c, _, x = self.eos.props(p, h)
        return p, u, h, rho, c, x

    def step(self):
        s_max = max(float(np.max(np.abs(self.u) + self.c)), self._s_bnd)
        dt = self.cfl * self.dz / s_max
        self._s_bnd = 0.0
        U0 = self.U
        k1, g1 = self._rhs(U0, self.p, self.u, self.h, self.rho, self.c, self.t)
        U1 = U0 + dt * k1
        p1, u1, h1, r1, c1, _ = self._decode(U1, self.p)
        k2, g2 = self._rhs(U1, p1, u1, h1, r1, c1, self.t + dt)
        U2 = 0.5 * (U0 + U1 + dt * k2)
        self.U = U2
        self.p, self.u, self.h, self.rho, self.c, self.x = self._decode(U2, p1)
        gout = 0.5 * (g1 + g2) * dt
        self.break_mass_out += gout[0]
        self.break_energy_out += gout[2]
        self.t += dt
        return dt

    def mass(self):
        return self.A * self.dz * np.sum(self.U[0])

    def energy(self):
        return self.A * self.dz * np.sum(self.U[2])

    def run(self, t_end, record=None):
        times, rec = [self.t], [record(self) if record else None]
        while self.t < t_end - 1e-15:
            self.step()
            times.append(self.t)
            rec.append(record(self) if record else None)
        return np.array(times), rec
