"""V1.x: single-leg MOC with rigid walls against analytical solutions."""
import numpy as np
import pytest

from locafsi.moc import G, Pipe

RHO, C = 1000.0, 1200.0


def test_v1_1_joukowsky_valve_closure():
    """Instant closure at the downstream valve: dp = rho c u0, period 4L/c."""
    L, n, u0, p0 = 120.0, 60, 1.5, 5e5
    pipe = Pipe(L, n, RHO, C, left=("pressure", p0), right=("velocity", 0.0), p0=p0, u0=u0)
    t, pv = pipe.run(4 * L / C, record=lambda s: s.p[-1])
    pv = np.array(pv[1:])
    t = t[1:]
    dp = RHO * C * u0
    first = (t > 0) & (t < 2 * L / C - 1e-9)
    second = (t > 2 * L / C + 1e-9) & (t < 4 * L / C - 1e-9)
    assert pv[first] == pytest.approx(p0 + dp, rel=1e-12)
    assert pv[second] == pytest.approx(p0 - dp, rel=1e-12)


def test_v1_2_wave_arrival_time():
    """A pressure drop imposed at the left boundary from the first step (t = dt)
    reaches node z exactly one transit time z/c later."""
    L, n, p0, dp = 100.0, 50, 1e6, 2e5
    pipe = Pipe(L, n, RHO, C, left=("pressure", lambda t: p0 - dp), right="closed", p0=p0)
    arrival = np.full(n + 1, np.nan)
    while pipe.t < L / C + pipe.dt - 1e-12:
        pipe.step()
        hit = np.isnan(arrival) & (pipe.p < p0 - 0.5 * dp)
        arrival[hit] = pipe.t
    assert arrival == pytest.approx(pipe.dt + pipe.z / C, abs=1e-12)


def test_v1_3_friction_steady_state():
    """Reservoirs at both ends converge to dp = f (L/D) rho u|u| / 2."""
    L, n, D, f, dp = 200.0, 40, 0.2, 0.02, 2e5
    pipe = Pipe(L, n, RHO, C, diameter=D, friction=f,
                left=("pressure", 1e6 + dp), right=("pressure", 1e6), p0=1e6)
    for _ in range(int(round(60.0 / pipe.dt))):
        pipe.step()
    u_exact = np.sqrt(2 * D * dp / (f * L * RHO))
    assert pipe.u.mean() == pytest.approx(u_exact, rel=2e-3)
    assert np.ptp(pipe.u) < 1e-3 * u_exact


def test_v1_4_hydrostatic_rest_state():
    """A vertical closed leg at hydrostatic pressure stays at rest."""
    pipe = Pipe(30.0, 30, RHO, C, alpha=0.0, p0=2e5)   # z upward
    assert pipe.p[0] - pipe.p[-1] == pytest.approx(RHO * G * 30.0)
    p_init = pipe.p.copy()
    pipe.run(1.0)
    assert np.abs(pipe.u).max() < 1e-10
    assert pipe.p == pytest.approx(p_init, rel=1e-12)
