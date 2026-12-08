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


class LinearStructure:
    """Linear structure M x'' + C x' + K x = f, advanced exactly over a step.

    The load is held constant over each step (zero-order hold), so the update
    is exact for piecewise-constant forcing: the discrete analogue of the
    Laplace-transform integration used in MULTIFLEX.
    """

    def __init__(self, M, K, C=None):
        from scipy.linalg import expm

        self._expm = expm
        self.M = np.atleast_2d(np.asarray(M, float))
        self.K = np.atleast_2d(np.asarray(K, float))
        n = self.M.shape[0]
        self.C = np.zeros((n, n)) if C is None else np.atleast_2d(np.asarray(C, float))
        self.n = n
        self.x = np.zeros(n)
        self.v = np.zeros(n)
        self._dt = None

    def _build(self, dt):
        n = self.n
        Minv = np.linalg.inv(self.M)
        A = np.zeros((2 * n, 2 * n))
        A[:n, n:] = np.eye(n)
        A[n:, :n] = -Minv @ self.K
        A[n:, n:] = -Minv @ self.C
        B = np.zeros((2 * n, n))
        B[n:, :] = Minv
        # augmented exponential gives Phi = e^{A dt} and Gamma = int_0^dt e^{A s} ds B
        aug = np.zeros((3 * n, 3 * n))
        aug[: 2 * n, : 2 * n] = A
        aug[: 2 * n, 2 * n :] = B
        E = self._expm(aug * dt)
        self._Phi = E[: 2 * n, : 2 * n]
        self._Gam = E[: 2 * n, 2 * n :]
        self._dt = dt

    def step(self, f, dt):
        if self._dt != dt:
            self._build(dt)
        s = np.concatenate([self.x, self.v])
        s = self._Phi @ s + self._Gam @ np.asarray(f, float)
        self.x, self.v = s[: self.n], s[self.n :]
