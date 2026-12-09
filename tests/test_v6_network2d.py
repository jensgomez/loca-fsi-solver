"""Stage 6: 2D sheet networks (Takeuchi, NSE 72, 1979).

V6.0a  closed rectangular sheet: lattice acoustic modes (axial and diagonal) vs c/2 sqrt((m/Lx)^2+(n/Ly)^2)
V6.0b  flexible wall on a closed sheet: piston mode vs k + rho c^2 W^2 / V; without rule 3 the
       fluid stiffness doubles
V6.0c  mass sink on a closed rigid sheet: dp/dt vs -rho c^2 Q / V; the half-area lattice gives about 2x,
       areas="full" gives 1x; a piston wall on the full-area lattice (no rule 3) keeps k + rho c^2 W^2 / V
V6.2   Fritz-Kiss annulus: lattice converges to thin-gap theory; MOC matches the lattice
"""
import importlib.util
import pathlib

import numpy as np
import pytest

from locafsi.coupling import CoupledSystem
from locafsi.network import Network
from locafsi.network2d import sheet_network, sheet_wall
from locafsi.structure import LinearStructure

LX, LY, D, RHO, C = 2.0, 1.0, 0.01, 1000.0, 1000.0
ROOT = pathlib.Path(__file__).resolve().parents[1]


def _peak(t, x, f_max=None):
    r = x - x.mean()
    nf = 1 << 20
    sp = np.abs(np.fft.rfft(r * np.hanning(len(r)), nf))
    f = np.fft.rfftfreq(nf, t[1] - t[0])
    if f_max:
        sp, f = sp[f < f_max], f[f < f_max]
    return f[np.argmax(sp)]


def _sheet(nx=20, ny=10, **kw):
    x, y = np.linspace(0, LX, nx + 1), np.linspace(0, LY, ny + 1)
    sh = sheet_network("s", x, y, D, RHO, C, **kw)
    return sh, (LX / nx) / (C * np.sqrt(2))


@pytest.mark.parametrize("mode", [(1, 0), (0, 1), (1, 1), (2, 1)])
def test_v6_0a_cavity_modes(mode):
    sh, dt = _sheet()
    net = Network(sh.legs, sh.joints, {}, dt=dt)
    m, n = mode
    sh.set_pressure(net, lambda a, b: np.cos(m * np.pi * a / LX) * np.cos(n * np.pi * b / LY))
    fe = 0.5 * C * np.hypot(m / LX, n / LY)
    probe = sh.node_joint[(0, 0)]
    t, rec = net.run(20 / fe, record=lambda s: probe.p)
    assert _peak(t, np.array(rec)) == pytest.approx(fe, rel=3e-3)


def test_v6_0a_without_sqrt2_waves_are_slow():
    sh, _ = _sheet(scale_c=False)
    net = Network(sh.legs, sh.joints, {}, dt=(LX / 20) / C)
    sh.set_pressure(net, lambda a, b: np.cos(np.pi * a / LX) * np.cos(np.pi * b / LY))
    fe = 0.5 * C * np.hypot(1 / LX, 1 / LY)
    probe = sh.node_joint[(0, 0)]
    t, rec = net.run(20 / fe, record=lambda s: probe.p)
    assert _peak(t, np.array(rec)) == pytest.approx(fe / np.sqrt(2), rel=3e-3)


def test_v6_0a_lattice_volume_equals_sheet_volume():
    for areas in ("isotropic", "takeuchi"):
        sh, _ = _sheet(nx=7, ny=3, areas=areas)
        vol = sum(g["area"] * g["length"] for g in sh.leg_geom.values())
        assert vol == pytest.approx(LX * LY * D, rel=1e-12)


@pytest.mark.parametrize("rule3, fluid_factor", [(True, 1.0), (False, 2.0)])
def test_v6_0b_piston_mode(rule3, fluid_factor):
    M, k = 1e5, 1e11
    sh, dt = _sheet(nx=10, ny=5)
    net = Network(sh.legs, sh.joints, {}, dt=(LX / 10) / (C * np.sqrt(2)))
    wall = sheet_wall("w", sh, [1.0], rule_3b=rule3)
    assert wall.area == pytest.approx(LX * LY)
    st = LinearStructure(np.array([[M]]), np.array([[k]]))
    st.x[:] = 1e-6
    sys_ = CoupledSystem(net, st, [wall])
    fe = np.sqrt((k + fluid_factor * RHO * C**2 * wall.area / D) / M) / (2 * np.pi)
    t, rec = sys_.run(30 / fe, record=lambda s: s.st.x[0])
    assert _peak(t, np.array(rec)) == pytest.approx(fe, rel=3e-3)


def _fk():
    spec = importlib.util.spec_from_file_location("fritz_kiss_model", ROOT / "benchmarks/fritz_kiss/model.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def test_v6_2_fritz_kiss_reference_and_paper_data():
    m = _fk()
    mh, f = m.thin_gap_reference()
    assert np.sqrt(m.K_FULL / m.M_FULL) / (2 * np.pi) == pytest.approx(m.F_AIR_PAPER, rel=2e-3)
    assert f == pytest.approx(m.F_WATER_TEST, rel=0.02)          # theory vs measured 17.0 Hz


def test_v6_2_lattice_converges_to_thin_gap_theory():
    m = _fk()
    _, f_ref = m.thin_gap_reference()
    errs = [abs(m.lattice_hydrodynamic_mass(12 * k, 4 * k)[1] / f_ref - 1) for k in (2, 4, 8)]
    assert errs[-1] < 1e-3
    assert errs[1] < 0.3 * errs[0] and errs[2] < 0.3 * errs[1]   # second order
    # without rule 3 the hydrodynamic mass doubles
    mh3 = m.lattice_hydrodynamic_mass(48, 16)[0]
    mh0 = m.lattice_hydrodynamic_mass(48, 16, rule3=False)[0]
    assert mh0 == pytest.approx(2 * mh3, rel=1e-10)


def test_v6_2_moc_matches_lattice():
    m = _fk()
    t, x = m.simulate(12, 4, t_end=0.2)
    r = x - x.mean()
    i = np.nonzero(np.sign(r[:-1]) != np.sign(r[1:]))[0]
    tz = t[i] - r[i] * (t[i + 1] - t[i]) / (r[i + 1] - r[i])
    f_moc = 0.5 / np.mean(np.diff(tz[1:]))
    assert f_moc == pytest.approx(m.lattice_hydrodynamic_mass(12, 4)[1], rel=3e-3)


def _sink_rate(areas):
    from locafsi.network import Leg
    rho, c, gap, n = 780.0, 1000.0, 0.15, 13
    x = y = np.linspace(0, 3.0, n)
    sh = sheet_network("s", x, y, gap, rho, c, areas=areas)
    a_pipe, u = 0.03, 1.0
    pipe = Leg("pipe", 1.0, a_pipe, rho, c)
    sh.node_joint[(6, 6)].ends.append(("pipe", "start"))
    net = Network(sh.legs + [pipe], sh.joints, {("pipe", "end"): ("velocity", lambda t: u)},
                  dt=0.25 / (c * np.sqrt(2)), p0=1e7)
    ps = []
    while net.t < 0.2:
        net.step()
        ps.append(np.mean([j.p for j in sh.joints]))
    k = len(ps) // 4
    rate = np.polyfit(np.arange(len(ps))[k:] * net.dt, ps[k:], 1)[0]
    return rate / (-rho * c * c * a_pipe * u / (3.0 * 3.0 * gap))


def test_v6_0c_mass_sink_compliance():
    """A constant withdrawal from a closed rigid sheet must depressurize it at -rho c^2 Q / V."""
    assert _sink_rate("isotropic") == pytest.approx(2.0, rel=0.08)     # documented defect of the half-area lattice
    assert _sink_rate("full") == pytest.approx(1.0, rel=0.05)


def test_v6_0c_full_area_piston():
    """Full-area lattice without rule 3 gives the same piston frequency as the half-area lattice with rule 3b."""
    M, k = 1e5, 1e11
    sh, dt = _sheet(nx=10, ny=5, areas="full")
    net = Network(sh.legs, sh.joints, {}, dt=dt)
    wall = sheet_wall("w", sh, [1.0])
    assert wall.area == pytest.approx(LX * LY) and wall.scale == 1.0
    st = LinearStructure(np.array([[M]]), np.array([[k]]))
    st.x[:] = 1e-6
    fe = np.sqrt((k + RHO * C**2 * wall.area / D) / M) / (2 * np.pi)
    t, rec = CoupledSystem(net, st, [wall]).run(30 / fe, record=lambda s: s.st.x[0])
    assert _peak(t, np.array(rec)) == pytest.approx(fe, rel=3e-3)
