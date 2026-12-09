"""V7.4: thin cylindrical shell modes (locafsi.shell)."""
import numpy as np
import pytest

from locafsi.shell import shell_modes

E, NU, RHO = 2.0e11, 0.3, 7850.0


def _donnell_ss(R, t, L, n, m=1):
    lam = m * np.pi * R / L
    w2 = E / (RHO * (1 - NU**2) * R**2) * ((1 - NU**2) * lam**4 / (lam**2 + n**2) ** 2
                                          + t**2 / (12 * R**2) * (lam**2 + n**2) ** 2)
    return np.sqrt(w2) / (2 * np.pi)


@pytest.mark.parametrize("n", [6, 8, 10])   # Love vs Donnell differ by a few % at low n
def test_simply_supported_vs_donnell(n):
    R, t, L = 1.0, 0.01, 4.0
    f, gm, W = shell_modes(R, t, L, E, NU, RHO, n, 30, top="simple", bottom="simple", n_modes=3)
    assert f[0] == pytest.approx(_donnell_ss(R, t, L, n), rel=0.05)
    # first mode: half sine radially
    s = np.sin(np.linspace(0, np.pi, 31))
    w = W[:, 0] / W[np.argmax(abs(W[:, 0])), 0]
    assert np.allclose(abs(w), s, atol=0.05)


def test_breathing_near_ring_frequency_for_long_cylinder():
    R, t, L = 1.0, 0.01, 40.0
    f, _, _ = shell_modes(R, t, L, E, NU, RHO, 0, 60, top="simple", bottom="simple", n_modes=200)
    # SS ends leave U free: the breathing mode is the plane-stress ring mode E/(rho(1-nu^2)) / R
    f_ring = np.sqrt(E / (RHO * (1 - NU**2))) / R / (2 * np.pi)
    assert np.any(np.isclose(f, f_ring, rtol=0.02))


def test_mesh_convergence_and_added_mass():
    R, t, L = 1.3105, 0.023, 7.57
    f1, _, _ = shell_modes(R, t, L, 177e9, NU, 7900.0, 3, 17, n_modes=3)
    f2, _, _ = shell_modes(R, t, L, 177e9, NU, 7900.0, 3, 34, n_modes=3)
    assert np.allclose(f1, f2, rtol=0.005)
    fw, _, _ = shell_modes(R, t, L, 177e9, NU, 7900.0, 3, 17, n_modes=3, added_mass=7900.0 * t)
    # doubling the radial mass lowers f by up to sqrt 2 (in-plane inertia is unchanged)
    assert np.all(fw < f1) and np.all(fw > f1 / np.sqrt(2)) and np.all(fw < 0.75 * f1)


def test_hdr_barrel_vs_takeuchi_table2():
    """Takeuchi (1982) table 2: lowest in-air n = 2, 3, 4 shell modes of the HDR barrel
    (WECAN flat shells reduced by Guyan condensation, which stiffens): 60.3, 40.9, 47.4 Hz."""
    t, L = 0.023, 7.57
    for n, ref in ((2, 60.34), (3, 40.90), (4, 47.41)):
        f, _, _ = shell_modes(2.66 / 2 - 0.0115, t, L, 177e9, NU, 7900.0, n, 17, n_modes=1, end_ring_mass=13500.0)
        assert f[0] == pytest.approx(ref, rel=0.25)
