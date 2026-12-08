"""V7.2: Distributor (one leg end spread over several joints)."""
import numpy as np
import pytest

from locafsi.network import Distributor, Joint, Leg, Network

RHO, C = 1000.0, 1000.0


def _tee(distributed, weights=(0.5, 0.5), areas=(0.05, 0.05)):
    legs = [Leg("a", 10.0, 0.1, RHO, C), Leg("b1", 7.0, areas[0], RHO, C), Leg("b2", 7.0, areas[1], RHO, C)]
    bcs = {("a", "start"): ("pressure", 1.0e5)}
    if distributed:
        joints = [Joint("j1", [("b1", "start")]), Joint("j2", [("b2", "start")])]
        dist = [Distributor(("a", "end"), ["j1", "j2"], list(weights))]
    else:
        joints = [Joint("j", [("a", "end"), ("b1", "start"), ("b2", "start")])]
        dist = []
    return Network(legs, joints, bcs, dt=1e-3, distributors=dist)


def _run(net, n=60):
    out = []
    for _ in range(n):
        net.step()
        out.append((net.legs["a"].p[-1], net.legs["b1"].p[0], net.legs["b2"].p[0],
                    net.legs["a"].u[-1] * 0.1, net.legs["b1"].u[0] * net.legs["b1"].area
                    + net.legs["b2"].u[0] * net.legs["b2"].area))
    return np.array(out)


def test_symmetric_distributor_equals_tee():
    a, b = _run(_tee(False)), _run(_tee(True))
    assert np.allclose(a[:, :3], b[:, :3], rtol=0, atol=1e-6 * 1e5)


def test_distributor_conserves_volume_flow_and_power():
    r = _run(_tee(True, weights=(0.8, 0.2), areas=(0.03, 0.07)))
    assert np.allclose(r[:, 3], r[:, 4], atol=1e-12)          # patch mass balance
    net = _tee(True, weights=(0.8, 0.2), areas=(0.03, 0.07))
    for _ in range(25):
        net.step()
        pn = net.legs["a"].p[-1]
        assert pn == pytest.approx(0.8 * net.legs["b1"].p[0] + 0.2 * net.legs["b2"].p[0])


def test_distributor_validation():
    legs = [Leg("a", 10.0, 0.1, RHO, C), Leg("b", 10.0, 0.1, RHO, C)]
    with pytest.raises(ValueError):
        Network(legs, [Joint("j", [("b", "start")], loss={"b": 1.0})], {}, dt=1e-3,
                distributors=[Distributor(("a", "end"), ["j"], [1.0])])


def test_symmetric_distributor_equals_tee_with_flashing_break():
    pytest.importorskip("iapws")
    from locafsi.eos import HEMWater, IF97Water
    from locafsi.moc import Break
    eos = HEMWater()
    h = IF97Water().liquid_pT(110e5, 541.15)[2]

    def mk(dist):
        legs = [Leg("a", 1.4, 0.0314, None, None, eos=eos, h0=h),
                Leg("b1", 3.0, 0.05, None, None, eos=eos, h0=h), Leg("b2", 3.0, 0.05, None, None, eos=eos, h0=h)]
        if dist:
            J = [Joint("j1", [("b1", "start")]), Joint("j2", [("b2", "start")])]
            D = [Distributor(("a", "end"), ["j1", "j2"], [0.5, 0.5])]
        else:
            J, D = [Joint("j", [("a", "end"), ("b1", "start"), ("b2", "start")])], []
        return Network(legs, J, {("a", "start"): Break(0.0314, t_open=1e-3)}, dt=0.35 / 1500,
                       p0=110e5, adaptive=False, distributors=D)

    A, B = mk(False), mk(True)
    for _ in range(150):
        A.step()
        B.step()
    assert A.legs["a"].p[0] < 60e5                       # flashed at the break
    for n in ("a", "b1", "b2"):
        assert np.allclose(A.legs[n].p, B.legs[n].p, rtol=1e-9)
        assert np.allclose(A.legs[n].h, B.legs[n].h, rtol=1e-9)


def test_flash_guard_warns_when_guarded_leg_flashes():
    pytest.importorskip("iapws")
    from locafsi.eos import HEMWater, IF97Water
    from locafsi.moc import Break
    from locafsi.network import FlashingWarning
    eos = HEMWater()
    h = IF97Water().liquid_pT(110e5, 541.15)[2]
    legs = [Leg("noz", 1.0, 0.03, None, None, eos=eos, h0=h), Leg("dc", 3.0, 0.03, None, None, eos=eos, h0=h)]
    net = Network(legs, [Joint("j", [("noz", "end"), ("dc", "start")])], {("noz", "start"): Break(0.03, t_open=1e-4)},
                  dt=0.25 / 1500, p0=110e5, adaptive=False, flash_guard=("dc",))
    with pytest.warns(FlashingWarning):
        while net.t < 0.01 and net.flash_time is None:
            net.step()
    assert net.flash_legs == ["dc"] and net.flash_time > 0.6e-3     # nozzle flashes first, not guarded
