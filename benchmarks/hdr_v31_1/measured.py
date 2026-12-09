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

# Takeuchi (1982) appendix A, post-test MULTIFLEX with vessel motion (read by eye, 300 dpi scan)
# fig. A.8: mass flow in the measuring ring of the break nozzle [s, kg/s]
MDOT_TEST = np.array([[0.0, 0], [0.005, 600], [0.010, 1100], [0.015, 1500], [0.020, 1750], [0.030, 2000],
                      [0.040, 2150], [0.050, 2280], [0.060, 2300], [0.070, 2200], [0.080, 2080],
                      [0.090, 1980], [0.097, 1900]])
MDOT_MULTIFLEX = np.array([[0.0, 0], [0.005, 550], [0.010, 1000], [0.015, 1450], [0.020, 1700], [0.030, 1950],
                           [0.040, 2100], [0.050, 2230], [0.060, 2300], [0.067, 2330], [0.080, 2250],
                           [0.090, 2120], [0.097, 2020]])
# fig. A.7: pressure at the break [s, bar]
PBRK_TEST = np.array([[0.0005, 91], [0.0015, 40], [0.0025, 25], [0.005, 33], [0.010, 40], [0.020, 44],
                      [0.030, 47], [0.050, 47], [0.080, 46], [0.100, 45]])
PBRK_MULTIFLEX = np.array([[0.0005, 91], [0.0015, 33], [0.003, 40], [0.010, 41.5], [0.030, 43.5],
                           [0.060, 44.5], [0.100, 44]])
# fig. A.2: KP0009 pressure difference, post-test [s, bar]
KP0009_TEST_A2 = np.array([[0.0, -0.6], [0.002, -6], [0.004, -11], [0.007, -8.5], [0.015, -8.6], [0.025, -9.2],
                           [0.030, -8.8], [0.036, -3.5], [0.045, 3.2], [0.055, 4.4], [0.065, 5.6], [0.075, -1.5],
                           [0.080, -4.0], [0.090, -6.0], [0.098, -7.8]])
KP0009_MULTIFLEX_POST = np.array([[0.0, -0.6], [0.003, -11], [0.008, -10], [0.012, -13], [0.018, -14.5],
                                  [0.025, -15], [0.030, -12], [0.040, -4], [0.050, 2], [0.065, 7], [0.080, -1],
                                  [0.090, -3.5], [0.098, -4.5]])

# Wolf (1982) fig. 18: downcomer pressure at the nozzle elevation, BP9109 (90 deg, at the break nozzle) and
# BP9117 (270 deg, opposite) [s, bar]; read by eye, about +/-1 bar.  The traces start at about 108.3 bar
# (Chang et al. 1982 quote 10.8 MPa initial pressure for V31.1; the model uses 110 bar), so compare
# pressure DROPS from the initial value.
BP9109_TEST = np.array([[-0.005, 108.3], [0.002, 108.3], [0.004, 100.0], [0.006, 99.5], [0.010, 99.5],
                        [0.015, 99.5], [0.020, 98.5], [0.025, 97.5], [0.030, 96.0], [0.035, 97.0], [0.040, 100.5],
                        [0.045, 102.0], [0.050, 102.3], [0.055, 102.0], [0.060, 102.0], [0.065, 100.0],
                        [0.070, 96.0], [0.075, 93.0], [0.080, 89.5], [0.085, 87.0], [0.090, 86.0], [0.095, 85.0],
                        [0.100, 83.5]])
BP9117_TEST = np.array([[-0.005, 108.3], [0.004, 108.3], [0.006, 106.0], [0.010, 104.5], [0.015, 101.5],
                        [0.020, 99.0], [0.025, 98.0], [0.030, 96.5], [0.033, 95.0], [0.038, 96.0], [0.040, 99.0],
                        [0.045, 101.5], [0.050, 102.5], [0.055, 102.0], [0.060, 101.5], [0.065, 101.0],
                        [0.070, 97.0], [0.075, 93.0], [0.080, 90.0], [0.090, 86.0], [0.100, 84.0]])
P_INIT_TEST_BAR = 108.3
# Wolf (1982) figs. 20 and 37: pressure inside the core barrel (BP8302, core axis near the nozzle elevation),
# as a drop from the initial value [s, bar]; read by eye, about +/-1.5 bar.
BP8302_TEST_DROP = np.array([[0.0, 0.0], [0.010, 0.0], [0.020, -1.0], [0.030, -3.5], [0.040, -7.0], [0.050, -11.0],
                             [0.060, -14.0], [0.070, -16.0], [0.080, -18.0], [0.090, -19.5], [0.100, -21.5]])
# Au-Yang et al. (1983) fig. 8 (also Wolf fig. 20): upper plenum BP8301 [s, bar]; read by eye, about +/-1 bar.
# Cross-check (Wolf fig. 23): KP0009 = BP9109 - BP8301; at 10-20 ms 99.5 - 108 = -8.5 bar vs KP0009 -9 bar.
BP8301_TEST = np.array([[0.0, 108.5], [0.010, 108.3], [0.020, 107.5], [0.030, 104.5], [0.040, 101.0],
                        [0.050, 97.5], [0.060, 95.5], [0.070, 94.0], [0.080, 93.0], [0.090, 91.0], [0.100, 88.0]])

# Wolf (1982) fig. 28: outside vessel displacement below the break nozzle, V31.1 [s, mm], read from the
# figure (about +-0.05 mm).  BS0106 is on the nozzle side (90 deg), BS0108 opposite (270 deg); positive =
# outwards.  Both move towards 270 deg; the half difference is the beam-type translation.
BS0106_TEST = np.array([[0.0, 0.0], [0.005, 0.0], [0.010, -0.35], [0.015, -0.50], [0.020, -0.65], [0.025, -0.75],
                        [0.030, -1.00], [0.033, -1.07], [0.040, -1.00], [0.045, -1.00], [0.050, -0.92],
                        [0.055, -0.93], [0.060, -0.80], [0.065, -0.55], [0.070, -0.40], [0.073, -0.38],
                        [0.080, -0.60], [0.090, -0.57], [0.100, -0.65]])
BS0108_TEST = np.array([[0.0, 0.0], [0.005, 0.0], [0.010, 0.05], [0.015, 0.15], [0.020, 0.40], [0.025, 0.53],
                        [0.030, 0.47], [0.033, 0.45], [0.040, 0.70], [0.045, 0.78], [0.050, 0.78], [0.055, 0.60],
                        [0.060, 0.47], [0.070, 0.25], [0.075, 0.10], [0.080, 0.0], [0.090, 0.10], [0.100, 0.03]])
RPV_DISP_MAX_MM = 1.05          # Wolf table 5, first 100 ms
# KS1010 position (Chang et al. 1982, fig. 19): r = 1330 mm, 120 deg, z = 7825 mm; relative to the vessel wall
KS1010_Z = 7.825
# Au-Yang et al. (1983) table 2, modes in the nozzle direction [Hz]: in air, lumped water mass, hydrodynamic mass
A83_MODES = {"in_air": (14.76, 16.75, 53.47, 91.74), "lumped_water": (11.89, 15.26, 47.34, 61.75),
             "hydrodynamic": (7.62, 14.83, 28.24, 47.11)}
