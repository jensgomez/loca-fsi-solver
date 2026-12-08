"""Benchmark V6.2: Fritz-Kiss cylinder in a narrow annulus (Takeuchi, NSE 72, 1979, Sec. IV).

A rigid aluminium cylinder (diameter 202.4 mm, height 177.8 mm) on a
cantilever moves sideways inside a cover cylinder (inner diameter 207.0 mm).
The 2.3 mm water annulus is a 2D sheet (circumference x height), modelled
by a periodic lattice of legs with the Takeuchi (1979) rules (locafsi.network2d).
Measured frequencies: 35.5 Hz in air, 17.0 Hz in water; MULTIFLEX 17.39 Hz.

Paper data: the quarter model has mass 3.843 kg and stiffness 191.2 kN/m
(35.5 Hz in air).  A quarter of the aluminium cylinder is 3.86 kg, so these
are quarter values; the full model here uses 4 x both.

ASSUMPTION: the annulus is open to large fluid volumes at its top and bottom
(the lower plenum and the region above the cylinder), so p = 0 there.  The
paper models a 63.5 mm lower plenum explicitly, but its leg areas are not
given.

Reference (thin-gap theory, same assumptions, incompressible): with the gap
closing as -X cos(theta), g d2p = rho X'' cos(theta) ... gives
    M_H = pi rho R^3 H / g * [1 - tanh(H/2R) / (H/2R)] = 50.2 kg (full)
    f   = sqrt(k / (M + M_H)) / 2 pi = 17.18 Hz,
against 17.0 Hz measured.  The lattice converges to it at first order in
the mesh size, as Takeuchi's derivation predicts.
"""
from __future__ import annotations

import numpy as np

from locafsi.coupling import CoupledSystem
from locafsi.network import Network
from locafsi.network2d import RULE_3B, sheet_network, sheet_wall
from locafsi.structure import LinearStructure

R1, R2, H = 0.2024 / 2, 0.2070 / 2, 0.1778
GAP = R2 - R1
RM = 0.5 * (R1 + R2)
RHO, C = 998.0, 1480.0
M_FULL, K_FULL = 4 * 3.843, 4 * 191.2e3
F_AIR_PAPER, F_WATER_TEST, F_WATER_MULTIFLEX = 35.5, 17.0, 17.39


def thin_gap_reference():
    lam = H / (2 * RM)
    mh = np.pi * RHO * RM**3 * H / GAP * (1 - np.tanh(lam) / lam)
    return mh, np.sqrt(K_FULL / (M_FULL + mh)) / (2 * np.pi)


def build(nt, ny, rule3=True, scale_c=True, areas="isotropic"):
    x = np.arange(nt) * 2 * np.pi * RM / nt
    y = np.linspace(0.0, H, ny + 1)
    fixed = {(i, j): 0.0 for i in range(nt) for j in (0, ny)}
    sh = sheet_network("a", x, y, GAP, RHO, C, periodic_x=True, fixed=fixed, scale_c=scale_c, areas=areas)
    wall = sheet_wall("cylinder", sh, [1.0], cosine=lambda xm, ym: np.cos(xm / RM), rule_3b=rule3)
    return sh, wall


def simulate(nt=12, ny=2, t_end=0.6, rule3=True, x0=1e-4, areas="isotropic"):
    """MOC time history of the cylinder displacement (initial offset x0)."""
    sh, wall = build(nt, ny, rule3, areas=areas)
    dt = min(sh.x[1] - sh.x[0], sh.y[1] - sh.y[0]) / (C * np.sqrt(2))
    net = Network(sh.legs, sh.joints, {}, dt=dt, p0=0.0)
    st = LinearStructure(np.array([[M_FULL]]), np.array([[K_FULL]]))
    st.x[:] = x0
    sys_ = CoupledSystem(net, st, [wall])
    t, rec = sys_.run(t_end, record=lambda s: s.st.x[0])
    return t, np.array(rec)


def peak_frequency(t, x, f_max=100.0):
    r = x - x.mean()
    nf = 1 << 20
    sp = np.abs(np.fft.rfft(r * np.hanning(len(r)), nf))
    f = np.fft.rfftfreq(nf, t[1] - t[0])
    m = f < f_max
    return float(f[m][np.argmax(sp[m])])


def lattice_hydrodynamic_mass(nt, ny, rule3=True, areas="isotropic"):
    """Incompressible limit of the same lattice: node pressures from the leg
    conductances A/(rho L) for a unit cylinder acceleration (sparse solve).
    This is the network's own spatial discretisation without the MOC time
    integration, so it can be refined far beyond what the time-domain run allows."""
    import scipy.sparse as sp
    import scipy.sparse.linalg as spla

    sh, wall = build(nt, ny, rule3, areas=areas)
    s = wall.scale
    nodes = {key: k for k, key in enumerate(sh.node_joint)}
    N = len(nodes)
    Wl = {name: (f, Wi) for name, _, f, Wi in wall.attach}
    rows, cols, vals = [], [], []
    rhs = np.zeros(N)
    for name, gm in sh.leg_geom.items():
        a, b = nodes[(gm["i0"], gm["j0"])], nodes[(gm["i1"], gm["j1"])]
        g = gm["area"] / (RHO * gm["length"])
        rows += [a, a, b, b]
        cols += [a, b, b, a]
        vals += [g, -g, g, -g]
        f, Wi = Wl[name]
        # leg area rate per unit wall velocity: -s f W_i / L; volume rate split to the end nodes.
        # Incompressible node balance (sum of outflows = volume source) for unit acceleration:
        # sum_l g (p_n - p_m) = d/dt(volume squeezed out at n) = s f W_i / 2
        rhs[a] += 0.5 * s * f * Wi
        rhs[b] += 0.5 * s * f * Wi
    Lap = sp.csr_matrix((vals, (rows, cols)), shape=(N, N)).tolil()
    fixed = [nodes[(i, j)] for (i, j), jt in sh.node_joint.items() if jt.p_fixed is not None]
    for k in fixed:
        Lap.rows[k], Lap.data[k] = [k], [1.0]
        rhs[k] = 0.0
    p = spla.spsolve(Lap.tocsr(), rhs)
    # force on the cylinder for unit acceleration: F = -s sum f W_i <p>_leg = -M_H
    F = 0.0
    for name, gm in sh.leg_geom.items():
        f, Wi = Wl[name]
        F -= s * f * Wi * 0.5 * (p[nodes[(gm["i0"], gm["j0"])]] + p[nodes[(gm["i1"], gm["j1"])]])
    mh = -F
    return mh, np.sqrt(K_FULL / (M_FULL + mh)) / (2 * np.pi)
