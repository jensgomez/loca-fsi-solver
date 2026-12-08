"""Measured (dashed) and MULTIFLEX pre-test (solid) curves for HDR V31.1, read by eye from the
scanned figures 8-10 of Takeuchi (1982).  Reading accuracy is about +/-2 bar, +/-1 bar and
+/-0.1 mm; these are for qualitative comparison only.  Time in s, SI after conversion."""
import numpy as np

# Fig. 8: pressure BP9102, 90 deg, top of downcomer [bar]
BP9102_TEST = np.array([
    [-0.010, 110], [0.002, 110], [0.004, 100], [0.006, 97], [0.010, 96], [0.015, 95], [0.020, 93],
    [0.025, 92], [0.030, 94], [0.035, 97], [0.040, 99], [0.045, 100], [0.050, 100], [0.055, 101],
    [0.060, 99], [0.065, 96], [0.070, 93], [0.075, 90], [0.080, 88], [0.085, 87], [0.090, 86],
    [0.095, 84], [0.100, 83]])
BP9102_MULTIFLEX_MIN_BAR = 89.0          # first-dip minimum of the pre-test computation, about 10 ms

# Fig. 9: pressure difference KP0009, 90 deg, nozzle elevation [bar] (downcomer minus interior)
KP0009_TEST = np.array([
    [-0.010, 0], [0.002, 0], [0.004, -5], [0.006, -9], [0.010, -9], [0.015, -8.5], [0.020, -8.5],
    [0.025, -7], [0.030, -1], [0.035, 3], [0.040, 5], [0.045, 6.5], [0.050, 4], [0.055, 1],
    [0.060, -2], [0.065, -4], [0.070, -5], [0.075, -6], [0.080, -5], [0.085, -4]])
KP0009_MULTIFLEX_MIN_BAR = -20.0         # pre-test computation, about 20 ms

# Fig. 10: barrel radial displacement KSI010, 120 deg, upper middle elevation [mm]
KSI010_TEST = np.array([
    [-0.010, 0], [0.005, 0], [0.010, 0.4], [0.015, 0.75], [0.020, 0.9], [0.025, 0.75], [0.030, 0.5],
    [0.040, 0.2], [0.050, 0.0], [0.060, -0.2], [0.070, -0.3], [0.080, -0.1], [0.090, 0.4], [0.100, 0.8]])
KSI010_MULTIFLEX_MAX_MM = 1.0
