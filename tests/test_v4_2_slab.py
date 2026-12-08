"""V4.2: coupled MOC + structure on the Takeuchi (1982) slab model (quick version)."""
import pathlib
import sys

import numpy as np
import pytest

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / "benchmarks" / "takeuchi1982_slab"))
import model as m  # noqa: E402


def test_incompressible_limit_matches_paper():
    f = m.coupled_eigenfrequencies(c=1.0e6, n_per_side=100)[:2]
    assert f == pytest.approx(m.PAPER_IN_WATER_HZ, rel=5e-3)


def test_moc_matches_coupled_eigensolution():
    t, xv, xb, _ = m.simulate(c=1000.0, n_per_side=10, t_end=2.0)
    f_moc = m.peak_frequencies(t, xb - xv)
    f_ref = m.coupled_eigenfrequencies(c=1000.0, n_per_side=200)[:2]
    assert f_moc == pytest.approx(f_ref, rel=5e-3)
    r = np.abs(xb - xv)
    assert r[len(r) // 2 :].max() <= 1.05 * r[: len(r) // 2].max()   # no growth


def test_compressibility_lowers_out_of_phase_mode():
    f_c = m.coupled_eigenfrequencies(c=1000.0, n_per_side=100)[1]
    assert f_c < 0.9 * m.PAPER_IN_WATER_HZ[1]
