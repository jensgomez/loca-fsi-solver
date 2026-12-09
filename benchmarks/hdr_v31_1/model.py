"""Stage 7: HDR blowdown test V31.1 with a beam-only core barrel (pre-test style).

Sources: K. Takeuchi, Nucl. Eng. Des. 70 (1982) 357-372 (T82-HDR) and
L. Wolf, Nucl. Eng. Des. 70 (1982) 269-308 (W82-HDR).

Data taken from the papers
--------------------------
* Initial state: 110 bar, uniform, fluid at rest; downcomer 268 C, core
  (barrel interior) 308 C (Wolf table 3, test V31.1).
* Break nozzle at theta = 90 deg, z = 8850 mm; length 1.369 m (Wolf table 3),
  diameter 0.2 m (Wolf table 1; Takeuchi table 1: 7.87 in); 100% open in
  about 1 ms (Takeuchi Sec. 4).
* Core barrel: outside diameter 104.7 in (2.66 m), wall 23 mm, length 7570 mm,
  clamped at the top flange (z = 9750 mm, Takeuchi fig. 5), free at the
  bottom with a 13 500 kg mass ring.  Downcomer gap 5.9 in (150 mm).
* Vessel top cover z = 10 810 mm, vessel bottom z = 0 (Takeuchi fig. 5).

ASSUMPTIONS (not in the papers, or simplified)
----------------------------------------------
A7.1  Barrel bottom (mass ring) at z = 9750 - 7570 = 2180 mm; the downcomer
      annulus runs from there to the top flange at 9750 mm and is closed at the top.
A7.2  Lower plenum: flat-bottomed cylinder of the vessel inner diameter
      (2.96 m) from z = 0 to 2180 mm, modelled by radial legs from each
      bottom downcomer node to a central joint.  The real bottom head shape
      is not given.
A7.3  Barrel interior plus upper plenum: one vertical leg of the barrel inner
      area from the lower-plenum joint to the closed top (z = 10 810 mm).
A7.4  Intact loops, hot/cold water lines and S/T lines omitted (closed in the
      test; dead ends in Takeuchi's model).  No gravity (uniform 110 bar, as in
      Takeuchi's pre-test analysis).
A7.5  Temperatures: downcomer, lower plenum and break nozzle 268 C; barrel
      interior and upper plenum 308 C.  The measured axial distributions are
      only shown graphically.
A7.6  Break nozzle: straight pipe, 0.2 m bore; HEM critical flow; opening
      linear over 1 ms.
A7.7  Barrel: stainless steel, E = 177 GPa (about 290 C), nu = 0.3,
      7900 kg/m^3; Timoshenko beam (shear coefficient 0.5 for a thin tube);
      water inside the barrel moves with it in the beam mode and is added to
      the beam mass (as in Takeuchi Sec. 5.2).  The vessel is rigid (Takeuchi
      includes vessel motion; his coupled mode 1 is 13.36 Hz in air).
A7.8  Beam-only: the barrel responds only to the n = 1 (cos theta) part of the
      downcomer pressure; it is rigid for all other circumferential shapes.
      The beam is integrated by modal superposition with the lowest 7 modes
      (up to about 360 Hz, as in Takeuchi's table 2), no damping.  Keeping all
      FE modes makes the explicit (weak) coupling unstable on the coarse 8 x 7
      mesh: the high beam modes have little mass against the fluid added mass.
A7.10 Nozzle connection: single lattice node (default, patch=None).  Option
      patch=a spreads the nozzle over a tent-weighted patch of half-width a
      (``network.Distributor``); the nozzle probe then reads the patch-weighted
      pressure.  With a = 0.6 m the runs flash the downcomer to saturation and
      blow up at 22-26 ms on 16x17, 24x25 and 32x33 (see README, finding 5).
A7.12 Nozzle losses (default on: K = 0.5, f = 0.015): inlet loss coefficient nozzle_k at
      the downcomer/nozzle joint (sharp-edged inlet ~0.5) and Darcy friction
      factor nozzle_f along the nozzle (~0.015 for a 0.2 m steel pipe at
      Re ~ 1e7).  Wolf (1982) table 2 lists friction and orifice losses at the
      downcomer-to-nozzle transition as a damping mechanism.  The inlet loss
      needs the single-node connection (patch=None).
A7.13 Nozzle cell cap (option nozzle_cells, default None = cells set by the
      time step).  A fixed coarse nozzle (Takeuchi's post-test "increased
      numerical dissipation") was tried and is not robust here: a 4-cell cap
      flashes the downcomer on 24 x 25, a 6-cell cap on 32 x 33 (README
      finding 9).
A7.14 Structural damping: modal damping ratio zeta (default 0, as in the
      pre-test comparison; 1-2% studied as a sensitivity).
A7.15 Shell modes (option shell=(0, 2, 3, 4)): the barrel's n != 1 radial
      modes from a thin-shell (Love) semi-analytic FE model (locafsi.shell),
      clamped at the top, simply supported at the bottom (Takeuchi sec. 3.3),
      with the 13 500 kg ring moving axially at the bottom; shell_modes modes
      per harmonic (7 as in Takeuchi table 2).  The beam keeps n = 1 (projector
      method, sec. 3.4: the harmonics are orthogonal for an axisymmetric
      cylinder).  Each harmonic couples to every downcomer leg of a row with
      cos(n (theta - 90 deg)); n = 0 also changes the barrel-interior (core)
      leg area.  interior_mass=True adds the interior water as an incompressible
      added mass rho R / n per unit area for n >= 2 (Takeuchi's 1D barrel interior
      has no such term; he tuned SRATIO instead).
A7.16 Revised inputs (2026-12-09, from the comparison-code papers in the same NED issue):
      * Break pipe length NOZ_L = 1.506 m to the rupture disc: FLUX (Ludwig & Schumann 1982,
        table 1) uses 1.50 m; K-FIX post-test (Rivard et al. 1982) adds 13.7 cm for the disc holder
        to Takeuchi's 1.369 m.  Option noz_l.
      * Disc opening T_OPEN = 1.2 ms (K-FIX post-test: measured 1.2 ms; FLUX best fit 1.3 ms).
      * Graded initial temperatures (temps="graded", Au-Yang et al. 1983 table 1): downcomer
        268 C at the top to 263 C at the bottom, lower plenum 261 C, barrel interior 298 C at
        the barrel bottom to 308 C at the top flange and above.  temps="uniform" keeps A7.5.
      * Break-pipe friction NOZ_F = 0.021 (cast-iron roughness, 0.26 mm: K-FIX doubled its
        commercial-steel value to match the measured pressure drop along the pipe).
A7.17 Vessel wall flexibility (vessel_flex=True): the hoop compliance of the vessel wall
      (thickness T_VES = 0.112 m, FLUX sec. 3.3; E_VES = 1.9e11 Pa, ferritic steel at 270 C)
      lowers the downcomer sound speed by the Korteweg factor 1/sqrt(1 + rho c^2 D), with
      D = dA/(A dp) = R_VES R_vm^2 / (E t R_DC GAP) for the annulus.  This is how FLUX treats
      it (23% lower); here 24%.  Applied as a constant factor on the downcomer legs (c_scale),
      i.e. for subcooled fluid; the flash guard flags any run where it would not hold.
A7.18 Nozzle Courant number (nozzle_courant, default 0.9).  The HEM nozzle is sensitive to its
      cell count: with the 1.506 m pipe the time step gives 7 cells at Courant 0.995 on 24 x 25
      (almost no interpolation dissipation) and the two-phase plug reaches the downcomer at 4.7 ms;
      Takeuchi's 1.369 m gave 6 cells at Courant 0.94 and no flashing.  The cell count is now
      set from a target Courant number rather than left to the length, so that a small length
      change does not flip the run.  This is numerical dissipation, as in MULTIFLEX (FLUX paper:
      the wave damping seen in HEM codes is "essentially of numerical nature").
A7.19 Shell modes per harmonic by a frequency cutoff (shell_f_max = 700 Hz, in-water frequencies;
      shell_n_modes=None).  The earlier fixed 7 modes per harmonic (Takeuchi table 2) captured only
      about 10% of the static hoop compliance of the n = 0 (breathing) harmonic: its membrane modes
      cluster around the ring frequency (about 560-650 Hz) and a uniform pressure needs about 20 of
      them.  With the 700 Hz cutoff n = 0 keeps 21-22 modes (97-99% of the static compliance) and
      n = 2-4 keep about 27-33 (100%).  shell_n_modes=7, shell_f_max=None gives the old model.
A7.20 Attached lines (option lines=LINES, default None = omitted as in A7.4).  The papers show the lines
      but give no dimensions: Takeuchi (1982) figs. 2-4 models a loop C-D-E-F joining the downcomer at the
      nozzle elevation at 0 and 180 deg (the two mixed-water withdrawal nozzles, Wolf sec. 3), dead-end
      T-lines at 135 and 315 deg and an S-line at 225 deg near the barrel bottom, a hot-water line on top
      of the barrel interior and a cold-water line into the lower plenum; Au-Yang et al. (1983) model
      the cold-water line, two mixed-water lines and three valve test lines.  ASSUMED dimensions
      (LINES): 0.2 m bore for the mixed-water loop (as the break nozzle at the same elevation) and the
      cold-water line, 0.1 m for the hot-water, S- and T-lines; loop length 15 m, other lines 10 m
      (S, T: 5 m), closed at the far end, rigid walls, downcomer temperature (hot line: 308 C).
      lines_scale=(area factor, length factor) and mixed="dead" (two 7.5 m dead ends instead of a loop)
      are the sensitivity options.
A7.21 Lattice leg areas (option areas="full", default "isotropic" = Takeuchi's rules; trial, finding 16).
      The half-area lattice with rule 3b is exact for wall-driven pressure but gives twice the
      pressure drop for a mass sink such as the break nozzle; areas="full" removes that factor.
A7.9  Probe elevations not given in the papers: BP9102 at the top node row of the
      downcomer, KP0009 at the nozzle row, KSI010 at z = 6.0 m.
"""
from __future__ import annotations

import numpy as np

from locafsi.coupling import CoupledSystem
from locafsi.eos import HEMWater, IF97Water
from locafsi.moc import Break
from locafsi.network import Distributor, Joint, Leg, Network
from locafsi.network2d import sheet_network, sheet_wall
from locafsi.coupling import Wall
from locafsi.shell import shell_modes
from locafsi.structure import LinearStructure, ModalStructure, cantilever_beam, natural_frequencies

EOS = HEMWater()
P0 = 110e5
T_DC, T_CORE = 268.0 + 273.15, 308.0 + 273.15
Z_TOP, Z_BOT, Z_NOZ, Z_COVER = 9.750, 9.750 - 7.570, 8.850, 10.810
R_OUT, T_WALL, GAP = 2.66 / 2, 0.023, 0.150
R_MID = R_OUT - T_WALL / 2
R_IN = R_OUT - T_WALL
R_DC = R_OUT + GAP / 2                     # mean radius of the downcomer annulus
R_VES = R_OUT + GAP
NOZ_L, NOZ_D = 1.506, 0.200                # A7.16 (Takeuchi: 1.369 m)
NOZ_L_TAKEUCHI = 1.369
T_OPEN = 1.2e-3                            # A7.16
T_VES, E_VES = 0.112, 1.9e11               # A7.17
NOZ_COURANT = 0.9                          # A7.18
SHELL_F_MAX = 700.0                        # A7.19 [Hz]
# A7.20 attached lines: name -> (where, bore [m], length [m]).  where: ("dc", theta_deg, z) / "lp" / "up"
LINES = {"mixed": (("dc", 0.0, 8.850), ("dc", 180.0, 8.850), 0.20, 15.0),     # loop between two downcomer nodes
         "T1": (("dc", 135.0, 2.850), None, 0.10, 5.0), "T2": (("dc", 315.0, 2.850), None, 0.10, 5.0),
         "S": (("dc", 225.0, 2.180), None, 0.10, 5.0),
         "cold": ("lp", None, 0.20, 10.0), "hot": ("up", None, 0.10, 10.0)}
THETA_BREAK = np.pi / 2
E_ST, NU_ST, RHO_ST = 177e9, 0.3, 7900.0
M_RING = 13500.0
NOZ_K, NOZ_F, NOZ_CELLS = 0.5, 0.021, None  # A7.12, A7.13 (None: cells set by the time step)
PATCH_A = None                              # A7.10 nozzle patch half-width [m]; None = single node
PAPER_INAIR_MODE1 = 13.36                  # Takeuchi table 2, beam model incl. vessel


def h_of(T):
    return IF97Water().liquid_pT(P0, T)[2]


def T_dc(z, temps="graded"):
    """Downcomer temperature [K] at elevation z (A7.16)."""
    if temps == "uniform":
        return T_DC
    return T_DC - 5.0 * float(np.clip((Z_TOP - z) / (Z_TOP - Z_BOT), 0, 1))


def T_core(z, temps="graded"):
    """Barrel-interior / upper-plenum temperature [K] at elevation z (A7.16)."""
    if temps == "uniform":
        return T_CORE
    return T_CORE - 10.0 * float(np.clip((Z_TOP - z) / (Z_TOP - Z_BOT), 0, 1))


def vessel_c_factor():
    """Korteweg factor for the downcomer sound speed from vessel hoop compliance (A7.17)."""
    rho, c, _ = IF97Water().liquid_pT(P0, T_DC)
    r_vm = R_VES + T_VES / 2
    D = R_VES * r_vm**2 / (E_VES * T_VES * R_DC * GAP)
    return 1.0 / np.sqrt(1.0 + rho * c**2 * D)


def barrel_beam(n_el):
    """Timoshenko cantilever of the barrel (clamped at the top), x = displacement towards 90 deg."""
    I = np.pi * R_MID**3 * T_WALL
    A = 2 * np.pi * R_MID * T_WALL
    G = E_ST / (2 * (1 + NU_ST))
    rho_in = IF97Water().liquid_pT(P0, T_CORE)[0]
    mu = RHO_ST * A + rho_in * np.pi * R_IN**2
    M, K, s, _, Kf, free = cantilever_beam(Z_TOP - Z_BOT, n_el, E_ST * I, mu, tip_mass=M_RING,
                                           kGA=0.5 * G * A, return_full=True)
    z = Z_TOP - s                            # node elevations, node 0 clamped at the top
    barrel_beam.reaction = Kf[np.ix_([0, 1], free)]   # clamp shear and moment = -this @ x
    return M, K, z


def patch_weights(x, z, a, circ):
    """Tent weights of half-width a around the nozzle centre on the (periodic) lattice."""
    xc = THETA_BREAK * R_DC
    w = {}
    for i, xi in enumerate(x):
        dx = abs((xi - xc + circ / 2) % circ - circ / 2)
        for j, zj in enumerate(z):
            wk = max(0.0, 1 - dx / a) * max(0.0, 1 - abs(zj - Z_NOZ) / a)
            if wk > 1e-12:
                w[(i, j)] = wk
    tot = sum(w.values())
    return {k: v / tot for k, v in w.items()}


def build(n_theta=16, n_z=17, model="hem", t_open=T_OPEN, cd=1.0, n_modes=7, rigid=False, patch=PATCH_A, dt_factor=1.0,
          nozzle_k=NOZ_K, nozzle_f=NOZ_F, nozzle_cells=NOZ_CELLS, zeta=0.0,
          shell=None, shell_n_modes=None, shell_f_max=SHELL_F_MAX, interior_mass=True, noz_l=NOZ_L, temps="graded", vessel_flex=True,
          nozzle_courant=NOZ_COURANT, lines=None, lines_scale=(1.0, 1.0), mixed="loop", areas="isotropic"):
    """Network, structure and walls.  n_z is chosen so that a node row lies at the nozzle."""
    h_dc, h_core = h_of(T_DC), h_of(T_CORE)
    x = np.arange(n_theta) * 2 * np.pi * R_DC / n_theta
    z = np.linspace(Z_BOT, Z_TOP, n_z + 1)
    j_noz = int(np.argmin(abs(z - Z_NOZ)))
    i_noz = int(round(THETA_BREAK / (2 * np.pi) * n_theta)) % n_theta
    sh = sheet_network("dc", x, z, GAP, None, None, periodic_x=True, eos=EOS, h0=h_dc, areas=areas)
    legs, joints = list(sh.legs), list(sh.joints)
    f_ves = vessel_c_factor() if vessel_flex else 1.0
    for leg in sh.legs:
        leg.h0 = h_of(T_dc(sh.leg_geom[leg.name]["ym"], temps))
        leg.c_scale *= f_ves
    # break nozzle: start = break, end = downcomer node at 90 deg
    a_noz = np.pi * NOZ_D**2 / 4
    legs.append(Leg("nozzle", noz_l, a_noz, None, None, diameter=NOZ_D, friction=nozzle_f, eos=EOS, h0=h_dc,
                    n_max=nozzle_cells))
    if patch is None:
        weights = {(i_noz, j_noz): 1.0}
        sh.node_joint[(i_noz, j_noz)].ends.append(("nozzle", "end"))
        if nozzle_k > 0:
            sh.node_joint[(i_noz, j_noz)].loss["nozzle"] = nozzle_k
        dist = []
    else:
        weights = patch_weights(x, z, patch, 2 * np.pi * R_DC)
        dist = [Distributor(("nozzle", "end"), [sh.node_joint[k].name for k in weights],
                            list(weights.values()))]
    # lower plenum: radial legs from the bottom downcomer nodes to a central joint
    v_lp = np.pi * R_VES**2 * Z_BOT
    l_lp = R_DC
    lp_ends = []
    for i in range(n_theta):
        name = f"lp{i}"
        legs.append(Leg(name, l_lp, v_lp / (n_theta * l_lp), None, None, eos=EOS,
                        h0=h_dc if temps == "uniform" else h_of(261.0 + 273.15)))
        sh.node_joint[(i, 0)].ends.append((name, "start"))
        lp_ends.append((name, "end"))
    # barrel interior + upper plenum
    legs.append(Leg("core", Z_COVER - Z_BOT, np.pi * R_IN**2, None, None, eos=EOS, h0=h_core))
    lp_extra, up_ends = [], [("core", "end")]
    if lines:                                 # A7.20 attached lines (rigid, closed far ends)
        fa, fl = lines_scale

        def dc_joint(where):
            _, th, zz = where
            return sh.node_joint[(int(round(th / 360.0 * n_theta)) % n_theta, int(np.argmin(abs(z - zz))))]

        def line(name, length, bore, h0):
            legs.append(Leg(name, length * fl, fa * np.pi * bore**2 / 4, None, None, diameter=bore, eos=EOS, h0=h0))
            return name

        for name, (a, b, bore, length) in lines.items():
            if a == "lp":
                lp_extra.append((line("line_" + name, length, bore, h_dc), "start"))
            elif a == "up":
                up_ends.append((line("line_" + name, length, bore, h_core), "start"))
            elif b is None:
                dc_joint(a).ends.append((line("line_" + name, length, bore, h_dc), "start"))
            elif mixed == "loop":
                nm = line("line_" + name, length, bore, h_dc)
                dc_joint(a).ends.append((nm, "start"))
                dc_joint(b).ends.append((nm, "end"))
            else:                              # two dead ends of half the loop length
                dc_joint(a).ends.append((line("line_" + name + "a", length / 2, bore, h_dc), "start"))
                dc_joint(b).ends.append((line("line_" + name + "b", length / 2, bore, h_dc), "start"))
    joints.append(Joint("lower_plenum", lp_ends + [("core", "start")] + lp_extra))
    if len(up_ends) > 1:
        joints.append(Joint("upper_plenum_top", up_ends))
    brk = Break(a_noz, t_open=t_open, model=model, cd=cd)
    c_max = max(EOS.state(P0, h_dc)[1], EOS.state(P0, h_core)[1]) * np.sqrt(2)
    dz_min = min(x[1] - x[0], z[1] - z[0])
    if nozzle_cells is None and nozzle_courant is not None:   # A7.18: cells from a target Courant number
        dt0 = dt_factor * dz_min / c_max
        noz_leg = next(lg for lg in legs if lg.name == "nozzle")
        noz_leg.n_max = max(1, int(np.floor(nozzle_courant * noz_l / (EOS.state(P0, h_dc)[1] * dt0) + 1e-9)))
    net = Network(legs, joints, {("nozzle", "start"): brk}, dt=dt_factor * dz_min / c_max, p0=P0, adaptive=False,
                  distributors=dist, flash_guard=("dc",))
    if temps != "uniform":                    # graded core: set the nodal enthalpy along the leg
        core = net.legs["core"]
        zc = Z_BOT + core.z
        core.h = np.array([h_of(T_core(zz, temps)) for zz in zc])
        core.rho_n, core.c_n, _, _ = core.eos.props(core.p, core.h)
        core.c_n = core.c_n * core.c_scale
    # beam with a node at every sheet row; one wall per beam node (tributary rows)
    M, K, zb = barrel_beam(n_z)
    assert np.allclose(np.sort(zb), z)
    walls = []
    ndof_b = M.shape[0]
    harmonics = tuple(shell or ())
    nn = n_z + 1                                       # shell nodes 0..n_z (node 0 at the top)
    ndof = ndof_b + len(harmonics) * nn
    for k in range(1, n_z + 1):                       # free nodes 1..n_z (node 0 clamped)
        zk = zb[k]
        lo = zk - 0.5 * (z[1] - z[0]) - 1e-9
        hi = zk + 0.5 * (z[1] - z[0]) - 1e-9       # half-open: each leg in one wall
        g = np.zeros(ndof)
        g[2 * k - 2] = 1.0                            # deflection DOF of node k
        walls.append(sheet_wall(f"barrel{k}", sh, g, side=1.0,
                                cosine=lambda xm, ym: np.cos(xm / R_DC - THETA_BREAK),
                                select=lambda gm, lo=lo, hi=hi: lo <= gm["ym"] < hi))
    f, Phi_b = natural_frequencies(K, M)
    Phi_b = Phi_b[:, :n_modes]
    freqs = list(f[:n_modes])
    gms = list(np.einsum("im,ij,jm->m", Phi_b, M, Phi_b))
    blocks = [Phi_b]
    shell_info = {}
    rho_core = IF97Water().liquid_pT(P0, T_CORE)[0]
    core = net.legs["core"]
    for h_i, n in enumerate(harmonics):
        ma = rho_core * R_IN / n if (interior_mass and n >= 2) else 0.0
        fs, gs, Ws = shell_modes(R_MID, T_WALL, Z_TOP - Z_BOT, E_ST, NU_ST, RHO_ST, n, n_z,
                                 added_mass=ma, n_modes=shell_n_modes or 10**6, f_max=shell_f_max, end_ring_mass=M_RING)
        shell_info[n] = fs
        freqs += list(fs)
        gms += list(gs)
        blocks.append(Ws)
        off = ndof_b + h_i * nn
        for k in range(1, n_z):                       # W = 0 at the clamped top and the simple bottom
            zk = zb[k]
            lo = zk - 0.5 * (z[1] - z[0]) - 1e-9
            hi = zk + 0.5 * (z[1] - z[0]) - 1e-9
            g = np.zeros(ndof)
            g[off + k] = 1.0
            wl = sheet_wall(f"shell{n}_{k}", sh, g, side=1.0, area=2 * np.pi * R_OUT * (z[1] - z[0]),
                            cosine=lambda xm, ym, n=n: np.cos(n * (xm / R_DC - THETA_BREAK)),
                            select=lambda gm, lo=lo, hi=hi: lo <= gm["ym"] < hi)
            wl.p_back = P0          # initial state is in equilibrium: only pressure changes load the shell
            walls.append(wl)
        if n == 0:                                    # breathing changes the barrel-interior volume
            dzc = core.length / core.n
            for i in range(core.n + 1):
                zc = Z_BOT + i * dzc
                a, b = max(zc - 0.5 * dzc, Z_BOT), min(zc + 0.5 * dzc, Z_TOP)
                if b <= a:
                    continue
                g = np.zeros(ndof)
                zz = Z_TOP - np.clip(zc, Z_BOT, Z_TOP)     # distance from the top: shell node coordinate
                s_k = zz / ((Z_TOP - Z_BOT) / n_z)
                k0 = min(int(np.floor(s_k)), n_z - 1)
                wgt = s_k - k0
                g[off + k0] += 1 - wgt
                g[off + k0 + 1] += wgt
                area = 2 * np.pi * R_IN * (b - a)
                walls.append(Wall(f"shell0_core{i}", area, g, attach=[("core", [i], -1.0, area)], p_back=P0))
    Phi = np.zeros((ndof, len(freqs)))
    Phi[:ndof_b, :n_modes] = Phi_b
    col = n_modes
    for h_i, Ws in enumerate(blocks[1:]):
        Phi[ndof_b + h_i * nn: ndof_b + (h_i + 1) * nn, col:col + Ws.shape[1]] = Ws
        col += Ws.shape[1]
    st = ModalStructure(np.array(freqs) * (1e3 if rigid else 1.0), np.array(gms), Phi, zeta=zeta, hold="zoh")
    return net, st, walls, sh, dict(i_noz=i_noz, j_noz=j_noz, z=z, zb=zb, patch=weights, ndof_b=ndof_b,
                                    harmonics=harmonics, nn=nn, shell_freqs=shell_info)


def inair_frequencies(n_el=17):
    M, K, _ = barrel_beam(n_el)
    return natural_frequencies(K, M)[0]


def simulate(t_end=0.1, n_theta=16, n_z=17, rigid=False, model="hem", cd=1.0, z_disp=6.0, patch=PATCH_A, dt_factor=1.0,
             nozzle_k=NOZ_K, nozzle_f=NOZ_F, nozzle_cells=NOZ_CELLS, zeta=0.0,
             shell=None, shell_n_modes=None, shell_f_max=SHELL_F_MAX, interior_mass=True, t_open=T_OPEN, noz_l=NOZ_L, temps="graded",
             vessel_flex=True, nozzle_courant=NOZ_COURANT, lines=None, lines_scale=(1.0, 1.0), mixed="loop", areas="isotropic"):
    """Run the coupled transient.  Probes (ASSUMPTION A7.9 for elevations not given):
    BP9102 pressure at 90 deg, top of the downcomer; KP0009 pressure difference
    downcomer (patch-weighted, A7.10) - barrel interior at 90 deg, nozzle elevation; KSI010 radial barrel
    displacement at 120 deg, z = z_disp ("upper middle elevation")."""
    net, st, walls, sh, info = build(n_theta, n_z, model, t_open=t_open, cd=cd, rigid=rigid, patch=patch,
                                  dt_factor=dt_factor, nozzle_k=nozzle_k, nozzle_f=nozzle_f,
                                  nozzle_cells=nozzle_cells, zeta=zeta,
                                  shell=shell, shell_n_modes=shell_n_modes, shell_f_max=shell_f_max,
                                  interior_mass=interior_mass,
                                  noz_l=noz_l, temps=temps, vessel_flex=vessel_flex,
                                  nozzle_courant=nozzle_courant, lines=lines, lines_scale=lines_scale, mixed=mixed, areas=areas)
    R = barrel_beam.reaction * (1e6 if rigid else 1.0)
    sys_ = CoupledSystem(net, st, walls)
    i0, j0, z = info["i_noz"], info["j_noz"], info["z"]
    top = sh.node_joint[(i0, len(z) - 1)]
    opp = sh.node_joint[((i0 + n_theta // 2) % n_theta, j0)]     # BP9117: 270 deg, nozzle elevation
    # probe-location check: the 4 neighbours and the 3 x 3 patch around the nozzle node, and the dynamic
    # pressure of the gap flow converging on the nozzle (the KP0009 tap on the barrel faces the nozzle mouth)
    nbr = [sh.node_joint[((i0 + di) % n_theta, j0 + dj)] for di, dj in ((1, 0), (-1, 0), (0, 1), (0, -1))]
    p33 = [sh.node_joint[((i0 + di) % n_theta, j0 + dj)] for di in (-1, 0, 1) for dj in (-1, 0, 1)]
    noz_jt = sh.node_joint[(i0, j0)]
    gap_ends = [(net.legs[nm], 0 if end == "start" else -1) for nm, end in noz_jt.ends if nm.startswith("dc")]
    pw = [(sh.node_joint[k], w) for k, w in info["patch"].items()]
    core = net.legs["core"]
    zb = info["zb"]
    k_disp = int(np.argmin(abs(zb - z_disp)))
    s_noz = (z[j0] - Z_BOT) / core.length
    grid = np.linspace(0, 1, core.n + 1)

    nb, nn = info["ndof_b"], info["nn"]
    noz = net.legs["nozzle"]
    i_mid = noz.n // 2                      # measuring ring: nozzle mid-length (ASSUMPTION)
    th = np.deg2rad(120.0) - THETA_BREAK
    n_beam_walls = n_z

    def rec(s):
        x = s.st.x
        V, Mo = -(R @ x[:nb])
        d_beam = x[2 * k_disp - 2] * np.cos(th)
        d_shell = sum(x[nb + h * nn + k_disp] * np.cos(n * th) for h, n in enumerate(info["harmonics"]))
        return (top.p, sum(w * jn.p for jn, w in pw) - float(np.interp(s_noz, grid, core.p)),
                d_beam + d_shell, float(np.sum(s.wall_forces()[:n_beam_walls])), V, Mo,
                s.net.legs["nozzle"].p[0], d_shell, -noz.rho_n[i_mid] * noz.u[i_mid] * noz.area,
                sum(w * jn.p for jn, w in pw), float(np.interp(s_noz, grid, core.p)), opp.p,
                float(np.mean([j.p for j in nbr])), float(np.mean([j.p for j in p33])),
                float(np.mean([0.5 * lg.rho_n[k] * lg.u[k] ** 2 for lg, k in gap_ends])), core.p[-1])

    t, r = sys_.run(t_end, record=rec)
    r = np.array(r)
    return dict(t=t, p_top90=r[:, 0], dp_noz90=r[:, 1], disp_120=r[:, 2], F_hyd=r[:, 3],
                V_support=r[:, 4], M_support=r[:, 5], p_break=r[:, 6], disp_120_shell=r[:, 7], m_nozzle=r[:, 8],
                p_dc_noz=r[:, 9], p_in_noz=r[:, 10], p_dc_opp=r[:, 11],
                p_dc_nbr=r[:, 12], p_dc_3x3=r[:, 13], q_gap=r[:, 14], p_up=r[:, 15],
                break_out=net.break_mass_out[("nozzle", "start")], z_disp=zb[k_disp],
                flash_time=net.flash_time)
