"""US customary output conversions (locafsi.post)."""
import pytest

from locafsi.post import PSI, kelvin_to_f, to_us


def test_conversions():
    assert to_us(1.0, "length") == (pytest.approx(39.3700787), "in")
    assert to_us(4.4482216152605, "force")[0] == pytest.approx(1.0)
    assert to_us(4.4482216152605 * 0.0254, "moment") == (pytest.approx(1.0), "in-lbf")
    assert PSI == pytest.approx(6894.757, rel=1e-6)
    assert to_us(1000.0, "density")[0] == pytest.approx(62.42796, rel=1e-6)
    assert kelvin_to_f(373.15) == pytest.approx(212.0)
