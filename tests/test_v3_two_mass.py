"""V3.1 / V3.2: two-mass barrel/vessel model, Takeuchi NED 70 (1982) 401, Appendix A."""
import numpy as np
import pytest
from locafsi.structure import natural_frequencies, slab_hydrodynamic_mass

MB, KB = 700.35e3, 17.513e9   # barrel slab mass [kg], barrel-vessel spring [N/m]
MV, KV = 315.2e3, 2.452e9     # vessel mass [kg], support spring [N/m]
K = np.array([[KV + KB, -KB], [-KB, KB]])   # dof order: vessel, barrel


def test_v3_1_in_air():
    f, _ = natural_frequencies(K, np.diag([MV, MB]))
    assert f == pytest.approx([7.56, 46.69], rel=5e-3)


def test_v3_2_in_water():
    MH, MI = slab_hydrodynamic_mass(rho=749.7, width=1.168, length=7.62, gap=0.254)
    assert MH == pytest.approx(1018.3e3, rel=1e-3)
    assert MI == pytest.approx(1016.6e3, rel=1e-3)
    M = np.array([[MV + MH, -MI], [-MI, MB + MH]])
    f, _ = natural_frequencies(K, M)
    assert f == pytest.approx([7.52, 19.68], rel=5e-3)
