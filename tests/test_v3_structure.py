"""V3.3-V3.6: structural back ends."""
import pathlib

import numpy as np
import pytest

from locafsi.structure import (LinearStructure, ModalStructure, NewmarkStructure,
                               cantilever_beam, guyan_reduce, natural_frequencies)

ROOT = pathlib.Path(__file__).resolve().parents[1]


# V3.3 -- exact integration ---------------------------------------------------
@pytest.mark.parametrize("hold", ["zoh", "foh"])
def test_v3_3_free_vibration_no_drift(hold):
    m, k = 2.0, 800.0
    w = np.sqrt(k / m)
    s = LinearStructure([[m]], [[k]], hold=hold)
    s.x[:] = 1e-3
    dt = 0.37 / w                       # deliberately coarse: ~17 steps per period
    n = int(1000 * 2 * np.pi / w / dt)  # 1000 periods
    for _ in range(n):
        s.step([0.0], dt)
    t = n * dt
    assert s.x[0] == pytest.approx(1e-3 * np.cos(w * t), abs=1e-12)
    assert s.v[0] == pytest.approx(-1e-3 * w * np.sin(w * t), abs=1e-11)


def test_v3_3_first_order_hold_exact_for_ramp_load():
    m, k, zeta = 1.0, 400.0, 0.05
    w = np.sqrt(k / m)
    s = LinearStructure([[m]], [[k]], [[2 * zeta * w * m]], hold="foh")
    dt, rate = 0.013, 50.0                      # f(t) = rate * t
    n = 300
    for i in range(1, n + 1):
        s.step([rate * i * dt], dt)
    t = n * dt
    # exact response to a ramp from rest: particular + homogeneous
    wd = w * np.sqrt(1 - zeta**2)
    xp = rate / k * (t - 2 * zeta / w)
    A = rate / k * 2 * zeta / w
    B = (rate / k * (2 * zeta**2 - 1)) / wd
    xh = np.exp(-zeta * w * t) * (A * np.cos(wd * t) + B * np.sin(wd * t))
    assert s.x[0] == pytest.approx(xp + xh, rel=1e-10)


def test_v3_3_harmonic_forcing_converges_second_order():
    m, k, W = 1.0, 100.0, 7.0
    w = np.sqrt(k / m)
    exact = lambda t: (1 / (k - m * W**2)) * (np.sin(W * t) - (W / w) * np.sin(w * t))
    errs = []
    for dt in (0.02, 0.01, 0.005):
        s = LinearStructure([[m]], [[k]], hold="foh")
        n = int(round(5.0 / dt))
        for i in range(1, n + 1):
            s.step([np.sin(W * i * dt)], dt)
        errs.append(abs(s.x[0] - exact(n * dt)))
    order = np.log2(errs[0] / errs[1]), np.log2(errs[1] / errs[2])
    assert min(order) > 1.9


def test_v3_3_modal_equals_full_matrix():
    M = np.diag([3.0, 2.0, 1.0])
    K = np.array([[500.0, -200, 0], [-200, 400, -150], [0, -150, 150]])
    f_hz, phi = natural_frequencies(K, M)
    modal = ModalStructure(f_hz, np.diag(phi.T @ M @ phi), phi)
    full = LinearStructure(M, K, hold="foh")
    dt = 0.004
    for i in range(1, 2000):
        f = np.array([np.sin(9.0 * i * dt), 0.0, 2.0 * (i * dt > 1.0)])
        modal.step(f, dt)
        full.step(f, dt)
    assert modal.x == pytest.approx(full.x, rel=1e-8, abs=1e-12)


# V3.4 / V3.5 -- beam FE and Guyan -------------------------------------------
BETA_L = np.array([1.875104, 4.694091, 7.854757])


def test_v3_4_cantilever_frequencies():
    L, EI, mu = 2.0, 5.0e4, 12.0
    M, K, _ = cantilever_beam(L, 20, EI, mu)
    f, _ = natural_frequencies(K, M)
    exact = BETA_L**2 * np.sqrt(EI / (mu * L**4)) / (2 * np.pi)
    assert f[:3] == pytest.approx(exact, rel=1e-4)


def test_v3_5_guyan_onto_deflections():
    L, EI, mu = 2.0, 5.0e4, 12.0
    M, K, _ = cantilever_beam(L, 20, EI, mu)
    master = np.arange(0, M.shape[0], 2)[1::2]          # every other node's deflection (10 DOFs)
    Mr, Kr, T = guyan_reduce(M, K, master)
    f_full, _ = natural_frequencies(K, M)
    f_red, _ = natural_frequencies(Kr, Mr)
    assert f_red[:3] == pytest.approx(f_full[:3], rel=1e-3)
    assert np.all(f_red[:3] >= f_full[:3] * (1 - 1e-12))   # Rayleigh-Ritz: upper bound
    # static condensation is exact for static loads
    F = np.zeros(M.shape[0]); F[master[-1]] = 1.0
    assert np.linalg.solve(Kr, F[master]) == pytest.approx(np.linalg.solve(K, F)[master], rel=1e-10)


def test_v3_5_tip_mass_and_rotational_spring_lower_frequency():
    L, EI, mu = 2.0, 5.0e4, 12.0
    f0 = natural_frequencies(*cantilever_beam(L, 20, EI, mu)[1::-1])[0][0]
    f_tip = natural_frequencies(*cantilever_beam(L, 20, EI, mu, tip_mass=10.0)[1::-1])[0][0]
    f_rot = natural_frequencies(*cantilever_beam(L, 20, EI, mu, rot_spring=1e5)[1::-1])[0][0]
    assert f_tip < f0 and f_rot < f0
    # exact: 1 + cos(bL)cosh(bL) + r bL (cos(bL)sinh(bL) - sin(bL)cosh(bL)) = 0, r = M_tip/(mu L)
    from scipy.optimize import brentq
    r = 10.0 / (mu * L)
    g = lambda x: 1 + np.cos(x) * np.cosh(x) + r * x * (np.cos(x) * np.sinh(x) - np.sin(x) * np.cosh(x))
    bl = brentq(g, 0.5, 1.875104)
    exact = bl**2 * np.sqrt(EI / (mu * L**4)) / (2 * np.pi)
    assert f_tip == pytest.approx(exact, rel=1e-4)


# V3.6 -- Newmark ---------------------------------------------------------------
def test_v3_6_newmark_linear_energy_and_period():
    m, k = 1.0, 1.0e4
    w = np.sqrt(k / m)
    s = NewmarkStructure([[m]], [[k]])
    s.x[:] = 1.0
    dt = 0.05 / w
    E0 = 0.5 * k
    for _ in range(int(200 * 2 * np.pi / w / dt)):
        s.step([0.0], dt)
    E = 0.5 * k * s.x[0] ** 2 + 0.5 * m * s.v[0] ** 2
    assert E == pytest.approx(E0, rel=1e-10)          # average acceleration: no decay


def test_v3_6_newmark_gap_support():
    """Mass bouncing between two stiff stops across a gap: energy conserved and
    rebound speed equals impact speed (elastic stops)."""
    m, k_stop, gap = 1.0, 1.0e8, 1.0e-3

    def stops(x):
        d = abs(x[0]) - gap
        if d <= 0:
            return [0.0], [[0.0]]
        return [np.sign(x[0]) * k_stop * d], [[k_stop]]

    s = NewmarkStructure([[m]], [[0.0]], nonlinear=stops)
    s.v[:] = 0.5
    dt = 2e-6
    E = []
    for _ in range(20000):
        s.step([0.0], dt)
        d = max(abs(s.x[0]) - gap, 0.0)
        E.append(0.5 * m * s.v[0] ** 2 + 0.5 * k_stop * d**2)
    assert np.max(np.abs(np.array(E) / 0.125 - 1)) < 2e-3
    assert abs(s.v[0]) == pytest.approx(0.5, rel=2e-3)


# 1/24-scale barrel beam data ---------------------------------------------------
def test_takeuchi1980_beam_modes_load_and_ring():
    data = np.loadtxt(ROOT / "benchmarks" / "takeuchi1980_barrel" / "beam_modes.csv", delimiter=",")
    f_hz, m_star, phi = data[0], data[1], data[2:]
    s = ModalStructure(f_hz, m_star, phi)
    s.set_modal_state([1e-6, 0, 0, 0, 0])
    dt = 1e-6
    tip = []
    for _ in range(20000):
        s.step(np.zeros(5), dt)
        tip.append(s.x[-1])
    tip = np.array(tip)
    zc = np.where(np.diff(np.sign(tip)) != 0)[0]
    period = 2 * np.mean(np.diff(zc)) * dt
    assert 1 / period == pytest.approx(347.31, rel=2e-3)
