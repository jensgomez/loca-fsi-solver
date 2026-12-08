"""Stage 5: HEM water properties, isentrope, MOC blowdown leg with a break.

V5.1  HEM table vs IAPWS-IF97 (subcooled and two-phase rho, quality, isentropic c)
V5.2  HEM isentrope through the flash point vs IAPWS (p, s) states
V5.3  Edwards-type pipe blowdown (L = 4.096 m, D = 73.2 mm, 7 MPa / 502 K, full
      area instant break): decompression front at the subcooled sound speed,
      closed-end plateau near p_sat(T0), outflow consistent with mass loss and
      the mass error shrinking with the mesh (MOC is not conservative).
V5.4  A break that never opens behaves as a closed end.
"""
import numpy as np
import pytest

iapws = pytest.importorskip("iapws")
from iapws import IAPWS97  # noqa: E402

from locafsi.eos import HEMWater, IF97Water  # noqa: E402
from locafsi.moc import BlowdownPipe, Break, _isentrope  # noqa: E402

HEM = HEMWater()
L, D = 4.096, 0.0732
A = np.pi * D**2 / 4
P0, T0 = 7.0e6, 502.0
RHO0, C0, H0 = IF97Water().liquid_pT(P0, T0)


@pytest.mark.parametrize("p_mpa, h_kj", [(7.0, 985.7), (14.5, 1260.0), (2.0, 600.0)])
def test_v5_1_subcooled(p_mpa, h_kj):
    ref = IAPWS97(P=p_mpa, h=h_kj)
    rho, c, _, x = HEM.props(p_mpa * 1e6, h_kj * 1e3)
    assert float(rho) == pytest.approx(ref.rho, rel=1e-4)
    assert float(c) == pytest.approx(ref.w, rel=2e-3)
    assert float(x) == 0.0


@pytest.mark.parametrize("p_mpa, x", [(2.7, 0.01), (1.0, 0.1), (0.2, 0.3)])
def test_v5_1_two_phase(p_mpa, x):
    ref = IAPWS97(P=p_mpa, x=x)
    rho, c, T, xx = HEM.props(p_mpa * 1e6, ref.h * 1e3)
    assert float(rho) == pytest.approx(ref.rho, rel=1e-4)
    assert float(xx) == pytest.approx(x, rel=1e-4)
    assert float(T) == pytest.approx(ref.T, abs=0.05)
    # HEM sound speed: c^2 = dp/drho at constant entropy, central difference with iapws
    dp = 1e-3 * p_mpa
    r1 = IAPWS97(P=p_mpa - dp, s=ref.s).rho
    r2 = IAPWS97(P=p_mpa + dp, s=ref.s).rho
    c_ref = np.sqrt(2 * dp * 1e6 / (r2 - r1))
    assert float(c) == pytest.approx(c_ref, rel=1e-2)


def test_v5_2_isentrope_through_flash_point():
    s0 = IAPWS97(P=P0 / 1e6, T=T0).s
    pg = np.geomspace(P0, 1e5, 12)
    h = _isentrope(HEM, P0, H0, pg)
    ref = np.array([IAPWS97(P=p / 1e6, s=s0).h * 1e3 for p in pg])
    assert np.max(np.abs(h - ref)) < 50.0            # J/kg, i.e. < 0.05 kJ/kg


def _edwards(n, t_end, right=None):
    pipe = BlowdownPipe(L, n, A, HEM, P0, H0, friction=0.0,
                        right=Break(A) if right is None else right)
    m0 = pipe.mass()
    t, rec = pipe.run(t_end, record=lambda s: (s.p[0], s.p[n // 2]))
    return pipe, m0, t, np.array(rec)


def test_v5_3_edwards_wave_timing_and_plateau():
    pipe, m0, t, rec = _edwards(100, 0.06)
    # decompression front reaches mid-pipe after (L/2)/c0
    t_mid = t[np.argmax(rec[:, 1] < 0.9 * P0)]
    assert t_mid == pytest.approx(0.5 * L / C0, rel=0.05)
    # closed end: undisturbed until about L/c0 (interpolation smears the front), then drops to about p_sat(T0)
    assert np.all(rec[t < 0.8 * L / C0, 0] == pytest.approx(P0, rel=1e-3))
    p_sat = float(HEM.p_sat_of_T(T0))
    plateau = rec[(t > 0.03) & (t < 0.06), 0]
    assert np.median(plateau) == pytest.approx(p_sat, rel=0.05)


def test_v5_3_edwards_mass_balance_converges():
    errs = []
    for n in (50, 100):
        pipe, m0, _, _ = _edwards(n, 0.3)
        loss = m0 - pipe.mass()
        assert pipe.break_mass_out > 0.5 * m0          # most of the inventory has left
        errs.append(abs(loss - pipe.break_mass_out) / m0)
    assert errs[1] < 0.15
    assert errs[1] < 0.7 * errs[0]                     # first-order convergence


def test_v5_4_unopened_break_is_closed_end():
    shut, _, _, _ = _edwards(40, 0.02, right=Break(0.0))
    closed, _, _, _ = _edwards(40, 0.02, right="closed")
    assert shut.break_mass_out == 0.0
    assert np.allclose(shut.p, closed.p, rtol=1e-9)


def test_v5_5_warning_beyond_500_ms():
    from locafsi.moc import LOCA_VALID_WINDOW, LOCAWindowWarning
    assert LOCA_VALID_WINDOW == 0.5
    pipe = BlowdownPipe(L, 10, A, HEM, P0, H0, right="closed")
    with pytest.warns(LOCAWindowWarning):
        pipe.run(0.5005)
    import warnings
    with warnings.catch_warnings():
        warnings.simplefilter("error", LOCAWindowWarning)
        BlowdownPipe(L, 10, A, HEM, P0, H0, right="closed").run(0.01)
