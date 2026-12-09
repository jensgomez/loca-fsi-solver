"""Thin cylindrical shell modes per circumferential harmonic (Stage 7b).

Semi-analytic finite elements: for harmonic n the displacements are

    u = U(z) cos(n theta),  v = V(z) sin(n theta),  w = W(z) cos(n theta)

(axial, tangential, radial outward), and U, V, W are cubic Hermite
interpolated along the axis (6 DOF per node: U, U', V, V', W, W').
Love's thin-shell strains:

    eps_z = U',  eps_t = (n V + W)/R,  gamma = -n U/R + V'
    kap_z = -W'', kap_t = (n V + n^2 W)/R^2,  kap_zt = 2 (V' + n W')/R

    strain energy = 1/2 int [ K (eps_z^2 + eps_t^2 + 2 nu eps_z eps_t + (1-nu)/2 gamma^2)
                            + D (kap_z^2 + kap_t^2 + 2 nu kap_z kap_t + (1-nu)/2 kap_zt^2) ] dA
    K = E t / (1 - nu^2),  D = E t^3 / (12 (1 - nu^2))

with the circumferential integrals pi (n >= 1) or 2 pi (n = 0, where V is the
uncoupled torsion and is dropped).  An optional added mass per unit area acts on W
(e.g. interior water, rho R / n for an incompressible fluid inside the cylinder).

This replaces Takeuchi's WECAN flat-shell model reduced by Guyan condensation
(T82-HDR sec. 3.3); the beam (n = 1) part stays with the beam model, as in his
projector method (sec. 3.4): the harmonics are orthogonal, so P (n = 1) and
Q (n != 1) separate exactly for an axisymmetric cylinder.
"""
from __future__ import annotations

import numpy as np
from scipy.linalg import eigh

_GP, _GW = np.polynomial.legendre.leggauss(5)


def _hermite(xi, h):
    """Cubic Hermite shape functions and their first two derivatives on [0, h]."""
    N = np.array([1 - 3 * xi**2 + 2 * xi**3, h * (xi - 2 * xi**2 + xi**3), 3 * xi**2 - 2 * xi**3, h * (-xi**2 + xi**3)])
    d1 = np.array([-6 * xi + 6 * xi**2, h * (1 - 4 * xi + 3 * xi**2), 6 * xi - 6 * xi**2, h * (-2 * xi + 3 * xi**2)]) / h
    d2 = np.array([-6 + 12 * xi, h * (-4 + 6 * xi), 6 - 12 * xi, h * (-2 + 6 * xi)]) / h**2
    return N, d1, d2


def shell_matrices(R, t, L, E, nu, rho, n, n_el, added_mass=0.0):
    """Global M, K for harmonic n.  Node 0 at z = 0, node n_el at z = L.
    DOF order per node: U, U', V, V', W, W'."""
    Kc = E * t / (1 - nu**2)
    Dc = E * t**3 / (12 * (1 - nu**2))
    cn = 2 * np.pi if n == 0 else np.pi
    sn = 0.0 if n == 0 else np.pi
    h = L / n_el
    nd = 6 * (n_el + 1)
    K = np.zeros((nd, nd))
    M = np.zeros((nd, nd))
    for e in range(n_el):
        idx = np.arange(6 * e, 6 * e + 12)
        Ke = np.zeros((12, 12))
        Me = np.zeros((12, 12))
        for gp, gw in zip(_GP, _GW):
            xi = 0.5 * (gp + 1)
            N, d1, d2 = _hermite(xi, h)
            w = 0.5 * gw * h * R
            # element DOF order: node a (U,U',V,V',W,W'), node b (...)
            def field(vals, comp):
                row = np.zeros(12)
                for a in range(2):
                    row[6 * a + 2 * comp] = vals[2 * a]
                    row[6 * a + 2 * comp + 1] = vals[2 * a + 1]
                return row
            U, Ud = field(N, 0), field(d1, 0)
            V, Vd = field(N, 1), field(d1, 1)
            W, Wd, Wdd = field(N, 2), field(d1, 2), field(d2, 2)
            ez = Ud
            et = (n * V + W) / R
            g = -n * U / R + Vd
            kz = -Wdd
            kt = (n * V + n**2 * W) / R**2
            kzt = 2 * (Vd + n * Wd) / R
            Ke += w * (cn * Kc * (np.outer(ez, ez) + np.outer(et, et) + nu * (np.outer(ez, et) + np.outer(et, ez)))
                       + sn * Kc * (1 - nu) / 2 * np.outer(g, g)
                       + cn * Dc * (np.outer(kz, kz) + np.outer(kt, kt) + nu * (np.outer(kz, kt) + np.outer(kt, kz)))
                       + sn * Dc * (1 - nu) / 2 * np.outer(kzt, kzt))
            Me += w * (cn * rho * t * (np.outer(U, U) + np.outer(W, W)) + sn * rho * t * np.outer(V, V)
                       + cn * added_mass * np.outer(W, W))
        K[np.ix_(idx, idx)] += Ke
        M[np.ix_(idx, idx)] += Me
    return M, K


def shell_modes(R, t, L, E, nu, rho, n, n_el, *, top="clamped", bottom="simple", added_mass=0.0,
                n_modes=7, f_max=None, end_ring_mass=0.0):
    """Radial mode shapes of harmonic n.

    Returns (freqs_hz, gen_mass, W_nodes) with W_nodes (n_el + 1, n_modes) the radial
    amplitude at the nodes (node 0 at the ``top`` end), mass-normalised to gen_mass = phi' M phi
    (kg, including the circumferential integral, so the generalized force is
    int p W cos(n theta) dA).  top/bottom: "clamped" (U = V = W = W' = 0),
    "simple" (V = W = 0), "free".  ``end_ring_mass`` [kg]: a ring at the bottom end
    moving axially with U (its share for harmonic n is m * c_n / 2 pi)."""
    M, K = shell_matrices(R, t, L, E, nu, rho, n, n_el, added_mass)
    nn = n_el + 1
    M[6 * (nn - 1), 6 * (nn - 1)] += end_ring_mass * (1.0 if n == 0 else 0.5)
    fixed = set()

    def bc(node, kind):
        base = 6 * node
        if kind == "clamped":
            fixed.update([base, base + 2, base + 4, base + 5])
        elif kind == "simple":
            fixed.update([base + 2, base + 4])

    bc(0, top)
    bc(nn - 1, bottom)
    if n == 0:                                    # torsion uncoupled and massless here: drop V
        for k in range(nn):
            fixed.update([6 * k + 2, 6 * k + 3])
    free = np.array([i for i in range(6 * nn) if i not in fixed])
    lam, vec = eigh(K[np.ix_(free, free)], M[np.ix_(free, free)])
    f = np.sqrt(np.maximum(lam, 0)) / (2 * np.pi)
    full = np.zeros((6 * nn, len(lam)))
    full[free] = vec
    # keep modes with radial participation (drop almost pure axial/torsion modes)
    Wn = full[4::6]
    radial = np.array([np.sum(Wn[:, j] ** 2) / max(np.sum(full[:, j] ** 2), 1e-300) for j in range(len(lam))])
    keep = [j for j in range(len(lam)) if radial[j] > 1e-3 and (f_max is None or f[j] <= f_max)][:n_modes]
    gm = np.array([full[:, j] @ M @ full[:, j] for j in keep])
    return f[keep], gm, Wn[:, keep]
