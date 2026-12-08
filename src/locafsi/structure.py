"""Structural models. Stage 3 of the plan.

Only the linear eigen-solver and the hydrodynamic-mass helper for the
Takeuchi (NED 70, 1982) two-mass benchmark exist so far.
"""
import numpy as np
from scipy.linalg import eigh


def natural_frequencies(K, M):
    """Return natural frequencies [Hz] and mass-normalised mode shapes of K x = w^2 M x."""
    w2, phi = eigh(np.asarray(K, float), np.asarray(M, float))
    return np.sqrt(w2) / (2 * np.pi), phi


def slab_hydrodynamic_mass(rho, width, length, gap):
    """Hydrodynamic mass terms (M_H, M_I) for the barrel/vessel slab model.

    Takeuchi, Nucl. Eng. Des. 70 (1982) 401, eqs. (A.11)-(A.12).
    """
    base = 2.0 / 3.0 * rho * width * length**3 / gap
    return base * (1 + gap**2 / length**2), base * (1 - gap**2 / (2 * length**2))
