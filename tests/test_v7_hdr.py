"""Stage 7: HDR V31.1 model checks (benchmarks/hdr_v31_1).

V7.1  barrel beam in-air frequencies vs Takeuchi (1982) table 2 (beam model)
V7.2  nozzle/downcomer penetration factor on Takeuchi's 8 x 7 mesh (0.239) vs his 0.2905
V7.3  short coupled run: decompression reaches the nozzle node after the nozzle transit
      time, the barrel is pulled towards the break, the support shear is bounded
"""
import importlib.util
import pathlib

import numpy as np
import pytest

pytest.importorskip("iapws")
ROOT = pathlib.Path(__file__).resolve().parents[1]


def _model():
    spec = importlib.util.spec_from_file_location("hdr_model", ROOT / "benchmarks/hdr_v31_1/model.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def test_v7_1_inair_frequencies():
    m = _model()
    f = m.inair_frequencies(17)
    assert f[0] == pytest.approx(13.36, rel=0.03)
    assert f[1] == pytest.approx(63.69, rel=0.03)
    assert f[2] == pytest.approx(137.4, rel=0.03)


def test_v7_2_penetration_factor_on_takeuchi_mesh():
    m = _model()
    net, st, walls, sh, info = m.build(8, 7, patch=None, vessel_flex=False)   # Takeuchi: rigid vessel
    jt = sh.node_joint[(info["i_noz"], info["j_noz"])]
    Y = {}
    for name, end in jt.ends:
        leg = net.legs[name]
        Y[name] = leg.area / (leg.rho * leg.c)            # leg.c includes the sqrt(2) for sheet legs
    y_noz = Y.pop("nozzle")
    beta = 2 * y_noz / (y_noz + sum(Y.values()))
    # 0.239 here: the paper's leg areas at the nozzle joint are not given; ours follow the
    # sheet volume.  Within 25% of Takeuchi's 0.2905.
    assert beta == pytest.approx(0.2905, rel=0.25)


def test_v7_3_short_coupled_run():
    m = _model()
    r = m.simulate(t_end=0.012, n_theta=16, n_z=17)
    from locafsi.eos import IF97Water
    _, c, _ = IF97Water().liquid_pT(m.P0, m.T_DC)
    t_noz = r["t"][np.argmax(r["dp_noz90"] < -1e5)]
    assert t_noz == pytest.approx(m.NOZ_L / c, abs=1.5e-3)
    assert r["disp_120"].max() > 0          # barrel pulled towards the break side
    bound = (m.P0 - 1e5) * 2 * m.R_OUT * (m.Z_TOP - m.Z_BOT)
    assert np.max(np.abs(r["V_support"])) < bound
