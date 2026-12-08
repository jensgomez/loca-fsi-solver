"""V0.1: water properties at the papers' conditions (IAPWS-IF97)."""
import pytest

iapws = pytest.importorskip("iapws")
from locafsi.eos import ConstantLiquid, IF97Water  # noqa: E402

W = IF97Water()


def test_constant_liquid():
    assert ConstantLiquid(1000.0, 1400.0).state(1e5) == (1000.0, 1400.0)


@pytest.mark.parametrize(
    "p, T, rho_ref, c_ref",
    [   # reference values: IAPWS-IF97 region 1 (iapws), rounded
        (14.479e6, 285 + 273.15, 753.85, 1043.4),   # Takeuchi (1982) cold leg
        (14.479e6, 324 + 273.15, 666.03, 802.5),    # Takeuchi (1982) hot leg
        (11.0e6, 273 + 273.15, 770.05, 1081.0),     # HDR V31.1 downcomer (Wolf 1982)
    ],
)
def test_liquid_states(p, T, rho_ref, c_ref):
    rho, c, h = W.liquid_pT(p, T)
    assert rho == pytest.approx(rho_ref, rel=1e-4)
    assert c == pytest.approx(c_ref, rel=1e-3)
    rho2, c2 = W.state(p, h)                       # (p, h) round trip
    assert (rho2, c2) == pytest.approx((rho, c), rel=1e-5)


def test_paper_density_close_to_if97():
    # Takeuchi (1982) used rho = 749.7 kg/m^3 for 285 C water at 14.479 MPa;
    # IF97 gives 753.8 (0.55% higher; older steam tables).
    rho, _, _ = W.liquid_pT(14.479e6, 285 + 273.15)
    assert rho == pytest.approx(749.7, rel=1e-2)


def test_saturation():
    assert W.t_sat(14.479e6) - 273.15 == pytest.approx(339.34, abs=0.05)
    assert W.p_sat(W.t_sat(11.0e6)) == pytest.approx(11.0e6, rel=1e-6)
