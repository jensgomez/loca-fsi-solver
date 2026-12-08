"""V4.1: pipe with flexible walls - wave speed reduced by wall compliance.

Every MOC node carries its own wall segment (mass per area mu, stiffness per
area kappa, perimeter P).  The coupled fundamental of a closed-closed pipe of
length L satisfies omega = pi c_e(omega) / L with

    1 / c_e^2 = 1 / c^2 + rho P / (A (kappa - mu omega^2))

(Korteweg-type wave-speed reduction with wall inertia).  This is the
"modification of sonic velocity" effect that Takeuchi (Nucl. Technol. 39,
1978) used to verify MULTIFLEX.
"""
import numpy as np
import pytest
from scipy.optimize import brentq

from locafsi.coupling import CoupledSystem, Wall
from locafsi.network import Leg, Network
from locafsi.structure import LinearStructure

RHO, C, A, P, LEN = 1000.0, 1000.0, 0.01, 0.354, 10.0


def analytical_fundamental(kappa, mu):
    def g(w):
        ce = 1.0 / np.sqrt(1 / C**2 + RHO * P / (A * (kappa - mu * w**2)))
        return w - np.pi * ce / LEN
    w_rigid = np.pi * C / LEN
    return brentq(g, 1.0, min(w_rigid, 0.99 * np.sqrt(kappa / mu))) / (2 * np.pi)


@pytest.mark.parametrize("ratio", [1.0, 0.25])
def test_v4_1_flexible_wall_wave_speed(ratio):
    """ratio = rho c^2 P / (kappa A): 1.0 halves the wave speed squared."""
    n = 100
    kappa = RHO * C**2 * P / (A * ratio)
    w_ac = np.pi * C / LEN / np.sqrt(1 + ratio)
    mu = kappa / (10 * w_ac) ** 2                  # wall frequency 10x the acoustic one
    net = Network([Leg("pipe", LEN, A, RHO, C)], [], {}, dt=LEN / (n * C))
    dz = LEN / n
    wts = np.full(n + 1, dz); wts[0] = wts[-1] = dz / 2
    walls = [Wall(f"w{i}", P * wts[i], g=np.eye(n + 1)[i], attach=[("pipe", [i], +1)]) for i in range(n + 1)]
    Wv = P * wts
    st = LinearStructure(np.diag(mu * Wv), np.diag(kappa * Wv), hold="zoh")
    leg = net.legs["pipe"]
    leg.p[:] = 1e4 * np.cos(np.pi * leg.z / LEN)
    st.x[:] = leg.p / (kappa + RHO * C**2 * P / A)   # near static equilibrium of the walls
    sys_ = CoupledSystem(net, st, walls)
    t, rec = sys_.run(1.5, record=lambda s: s.net.legs["pipe"].p[0])
    x = np.array(rec) - np.mean(rec)
    nfft = 1 << 20
    spec = np.abs(np.fft.rfft(x * np.hanning(len(x)), nfft))
    f = np.fft.rfftfreq(nfft, net.dt)
    band = (f > 5) & (f < 60)
    i = np.argmax(spec[band]); fb = f[band]
    f_num = fb[i]
    f_exact = analytical_fundamental(kappa, mu)
    assert f_num == pytest.approx(f_exact, rel=3e-3)
    # and clearly below the rigid-pipe value
    assert f_num < 0.95 * C / (2 * LEN)
