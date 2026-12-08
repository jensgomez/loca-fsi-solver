"""V2.x: leg/joint networks against acoustic junction theory."""
import numpy as np
import pytest

from locafsi.moc import Pipe
from locafsi.network import Joint, Leg, Network

RHO, C = 750.0, 1000.0


def _step_wave(net, src_leg, dp):
    """Impose a pressure step at the start of src_leg."""
    net.boundaries[(src_leg, "start")] = ("pressure", lambda t, p=dp: p)


def junction_case(areas_out, a_in=1.0, c_out=None, K=None):
    c_out = c_out or [C] * len(areas_out)
    legs = [Leg("in", 10.0, a_in, RHO, C)]
    legs += [Leg(f"o{i}", 10.0, a, RHO, c) for i, (a, c) in enumerate(zip(areas_out, c_out))]
    j = Joint("J", [("in", "end")] + [(f"o{i}", "start") for i in range(len(areas_out))], loss=K or {})
    bcs = {("in", "start"): ("pressure", 1.0e5)}
    for i in range(len(areas_out)):
        bcs[(f"o{i}", "end")] = ("pressure", 0.0)      # far ends: wave leaves before reflecting back
    net = Network(legs, [j], bcs, dt=0.001)
    return net


def test_v2_1_series_area_change_transmission_and_reflection():
    a1, a2 = 1.0, 3.0
    net = junction_case([a2], a_in=a1)
    t, rec = net.run(0.0185, record=lambda s: (s.legs["in"].p[5], s.legs["o0"].p[5]))
    p_in, p_out = np.array([r for r in rec]).T
    Y1, Y2 = a1 / (RHO * C), a2 / (RHO * C)
    tau, refl = 2 * Y1 / (Y1 + Y2), (Y1 - Y2) / (Y1 + Y2)
    assert p_out[-1] == pytest.approx(tau * 1e5, rel=1e-12)
    assert p_in[-1] == pytest.approx((1 + refl) * 1e5, rel=1e-12)


def test_v2_1_takeuchi_penetration_factor():
    """Cold leg 0.1431 m2 into downcomer leg 0.2968 m2 (Takeuchi 1982): 0.65."""
    net = junction_case([0.2968], a_in=0.1431)
    _, rec = net.run(0.0185, record=lambda s: s.legs["o0"].p[5])
    assert rec[-1] / 1e5 == pytest.approx(0.65, abs=5e-3)


def test_v2_1_tee_with_unequal_sound_speeds():
    areas, cs = [0.5, 2.0], [1000.0, 1400.0]
    net = junction_case(areas, a_in=1.0, c_out=cs)
    _, rec = net.run(0.0165, record=lambda s: (s.legs["o0"].p[3], s.legs["o1"].p[3]))
    # junction admittances use the adjusted (Courant-1) sound speeds
    Y = np.array([net.legs[n].area / net.legs[n].c_eff for n in ("in", "o0", "o1")])
    tau = 2 * Y[0] / Y.sum()
    assert rec[-1] == pytest.approx((tau * 1e5, tau * 1e5), rel=1e-12)


def test_v2_2_joint_loss_steady_flow():
    """Two legs, loss K at the joint, reservoirs: dp = K rho u^2 / 2."""
    K, dp = 4.0, 5.0e4
    legs = [Leg("a", 20.0, 0.1, RHO, C), Leg("b", 20.0, 0.1, RHO, C)]
    j = Joint("J", [("a", "end"), ("b", "start")], loss={"a": K})
    net = Network(legs, [j], {("a", "start"): ("pressure", 1e6 + dp), ("b", "end"): ("pressure", 1e6)},
                  dt=0.002, p0=1e6)
    net.run(30.0)
    u = net.legs["a"].u.mean()
    assert u == pytest.approx(np.sqrt(2 * dp / (K * RHO)), rel=2e-3)
    assert net.legs["b"].u.mean() == pytest.approx(u, rel=2e-3)


def test_v2_3_hdr_like_acoustic_loop_30hz():
    """Downcomer -> lower plenum -> barrel interior closed ring, 30.5 m at 914 m/s:
    fundamental c/L = 30.0 Hz (Takeuchi 1982 HDR rigid-wall analysis)."""
    c = 914.0
    legs = [Leg("downcomer", 10.0, 1.5, RHO, c), Leg("plenum", 4.5, 1.5, RHO, c), Leg("barrel", 16.0, 1.5, RHO, c)]
    joints = [Joint("J1", [("downcomer", "end"), ("plenum", "start")]),
              Joint("J2", [("plenum", "end"), ("barrel", "start")]),
              Joint("J3", [("barrel", "end"), ("downcomer", "start")])]
    net = Network(legs, joints, {}, dt=30.5 / c / 305)
    net.legs["downcomer"].p[1:4] = 1e4                         # local pulse
    t, rec = net.run(2.0, record=lambda s: s.legs["plenum"].p[2])
    x = np.array(rec) - np.mean(rec)
    spec = np.abs(np.fft.rfft(x * np.hanning(len(x)), 1 << 20))
    f = np.fft.rfftfreq(1 << 20, net.dt)
    band = (f > 5) & (f < 45)
    assert f[band][np.argmax(spec[band])] == pytest.approx(c / 30.5, rel=5e-3)
    assert max(abs(v) for v in net.wave_speed_adjustment.values()) < 5e-3


def test_v2_4_mass_conservation_with_inflow():
    """Inflow through a velocity boundary into a closed tee network: mass balance."""
    legs = [Leg("a", 12.0, 0.2, RHO, C), Leg("b", 7.0, 0.5, RHO, C), Leg("c", 9.0, 0.1, RHO, C)]
    j = Joint("J", [("a", "end"), ("b", "start"), ("c", "start")])
    u_in = 0.3
    net = Network(legs, [j], {("a", "start"): ("velocity", u_in)}, dt=0.0005)
    m0 = net.fluid_mass()
    T = 0.2
    net.run(T)
    inflow = RHO * 0.2 * u_in * T
    # MOC volume accounting is exact to O(dt): allow one step of inflow
    assert net.fluid_mass() - m0 == pytest.approx(inflow, abs=RHO * 0.2 * u_in * net.dt * 1.01)


def test_single_leg_network_matches_pipe():
    pipe = Pipe(50.0, 25, RHO, C, left=("pressure", 2e5), right="closed")
    net = Network([Leg("x", 50.0, 1.0, RHO, C)], [], {("x", "start"): ("pressure", 2e5)}, dt=pipe.dt)
    for _ in range(200):
        pipe.step()
        net.step()
    assert net.legs["x"].p == pytest.approx(pipe.p, rel=1e-12, abs=1e-6)
