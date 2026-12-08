"""Stage 5b: HEM legs, breaks and critical-flow models inside the network and coupling.

V5b.1  HEM critical mass flux vs an independent IAPWS calculation; model ordering
V5b.2  Network with eos legs reproduces the standalone BlowdownPipe (same dt) and
       is unchanged by splitting a leg at a joint
V5b.3  Subcooled eos leg in the acoustic limit: Joukowsky surge rho c du
V5b.4  Cold-leg break driving the Takeuchi (1982) slab model (benchmarks/slab_cold_leg_break):
       mass balance converges, loads bounded, barrel flexibility reduces the hydraulic load
"""
import importlib.util
import pathlib

import numpy as np
import pytest

iapws = pytest.importorskip("iapws")
from iapws import IAPWS97  # noqa: E402

from locafsi.eos import HEMWater, IF97Water  # noqa: E402
from locafsi.moc import BlowdownPipe, Break, _isentrope  # noqa: E402
from locafsi.network import Joint, Leg, Network  # noqa: E402

HEM = HEMWater()
ROOT = pathlib.Path(__file__).resolve().parents[1]


def _bench():
    spec = importlib.util.spec_from_file_location("slab_break_model", ROOT / "benchmarks/slab_cold_leg_break/model.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def test_v5b_1_hem_critical_flux_matches_iapws():
    p0 = 6.894757e6                                   # 1000 psia, saturated liquid
    st = IAPWS97(P=p0 / 1e6, x=0.0)
    pg = np.geomspace(p0, 1e5, 200)
    h = _isentrope(HEM, p0, st.h * 1e3, pg)
    rho = HEM.props(pg, h)[0]
    G = {mdl: Break(1.0, model=mdl).flux_along_isentrope(HEM, pg, rho, h)[0] for mdl in Break.MODELS}
    ref = max(s.rho * np.sqrt(2e3 * (st.h - s.h))
              for s in (IAPWS97(P=p / 1e6, s=st.s) for p in pg[1:]))
    assert G["hem"] == pytest.approx(ref, rel=2e-3)
    assert G["bernoulli"] >= G["subcooled"] >= G["hem"]


def test_v5b_1_break_model_validation():
    with pytest.raises(ValueError):
        Break(1.0, model="moody")


def _edwards_parts(splits, dt, n_total):
    _, c0, h0 = IF97Water().liquid_pT(7e6, 502.0)
    L, A = 4.096, np.pi * 0.0732**2 / 4
    legs, joints = [], []
    for k, frac in enumerate(splits):
        legs.append(Leg(f"l{k}", L * frac, A, None, None, eos=HEM, h0=h0))
        if k:
            joints.append(Joint(f"j{k}", [(f"l{k - 1}", "end"), (f"l{k}", "start")]))
    net = Network(legs, joints, {(legs[-1].name, "end"): Break(A)}, dt=dt, p0=7e6, adaptive=False)
    return net


def test_v5b_2_network_matches_blowdown_pipe_and_split():
    _, c0, h0 = IF97Water().liquid_pT(7e6, 502.0)
    L, A, n = 4.096, np.pi * 0.0732**2 / 4, 20
    dt = L / (n * c0) * 0.999
    one = _edwards_parts([1.0], dt, n)
    two = _edwards_parts([0.4, 0.6], dt, n)
    pipe = BlowdownPipe(L, n, A, HEM, 7e6, h0, right=Break(A))
    for _ in range(60):
        one.step()
        two.step()
        pipe.cfl = dt * np.max(np.abs(pipe.u) + pipe.c) / pipe.dz
        pipe.step()
    p_one = one.legs["l0"].p
    p_two = np.concatenate([two.legs["l0"].p, two.legs["l1"].p[1:]])
    assert np.allclose(p_one, pipe.p, rtol=1e-10)
    assert np.allclose(p_one, p_two, rtol=1e-10)
    assert one.break_mass_out[("l0", "end")] == pytest.approx(pipe.break_mass_out, rel=1e-10)


def test_v5b_3_eos_leg_joukowsky():
    p0, T0 = 14.479e6, 285 + 273.15
    rho0, c0, h0 = IF97Water().liquid_pT(p0, T0)
    du = 0.5
    leg = Leg("pipe", 50.0, 0.1, None, None, eos=HEM, h0=h0)
    net = Network([leg], [], {("pipe", "end"): "closed", ("pipe", "start"): ("velocity", du)}, dt=50.0 / (100 * c0), p0=p0,
                  u0={"pipe": du})
    net.run(0.5 * 50.0 / c0)
    surge = leg.p[-1] - p0
    assert surge == pytest.approx(rho0 * c0 * du, rel=0.01)


def test_v5b_4_slab_break_mass_balance_and_loads():
    m = _bench()
    errs = []
    for n in (20, 40):
        r = m.simulate("hem", t_end=0.05, n_per_side=n)
        errs.append(abs(r["mass_loss"] - r["break_out"]) / r["m0"])
    assert errs[1] < 0.1 and errs[1] < 0.7 * errs[0]
    flex = m.simulate("hem", t_end=0.03, n_per_side=40)
    rigid = m.simulate("hem", t_end=0.03, n_per_side=40, rigid=True)
    bound = (m.P0 - 1e5) * m.slab.W * m.slab.L          # whole barrel face at full depressurisation
    f_flex, f_rigid = np.max(np.abs(flex["F_barrel"])), np.max(np.abs(rigid["F_barrel"]))
    assert f_rigid < bound
    assert f_flex < 0.6 * f_rigid                       # fluid-structure interaction relieves the load
    # decompression reaches the top of gap 1 after the cold-leg transit time
    _, c0, _ = IF97Water().liquid_pT(m.P0, m.T0)
    t_arr = flex["t"][np.argmax(flex["p_gap1_top"] < m.P0 - 1e6)]
    assert t_arr == pytest.approx(m.L_COLD / c0, abs=0.6e-3)


def test_v5b_4_bernoulli_break_flows_more_than_hem():
    m = _bench()
    hem = m.simulate("hem", t_end=0.03, n_per_side=20)
    ber = m.simulate("bernoulli", t_end=0.03, n_per_side=20)
    assert ber["break_out"] > hem["break_out"]


def test_v5b_window_warning_for_network_breaks():
    from locafsi.moc import LOCAWindowWarning
    net = _edwards_parts([1.0], 1e-4, 10)
    net.step = lambda: setattr(net, "t", net.t + 0.1)    # skip the physics, test the guard only
    with pytest.warns(LOCAWindowWarning):
        net.run(0.6)
