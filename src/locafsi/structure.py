"""Structural models (Stage 3).

Back ends share one interface: ``step(f, dt)`` advances displacement ``x`` and
velocity ``v`` (physical DOFs) over one step under the load ``f`` at the end
of the step.  Linear back ends hold the load either constant over the step
(``hold="zoh"``) or linear between the previous and the new load
(``hold="foh"``), and are exact for that load history: the discrete analogue
of the Laplace-transform integration in MULTIFLEX.

* ``LinearStructure`` - M x'' + C x'' + K x = f with full matrices.
* ``ModalStructure``  - modal superposition from mode shapes, generalized
  masses, frequencies and modal damping (WECAN-style reduced modal data, as
  in Takeuchi & DeSanto 1980, Table 1).
* ``NewmarkStructure`` - implicit Newmark (average acceleration), with an
  optional nonlinear support force solved by Newton iteration.

Helpers: ``natural_frequencies``, ``slab_hydrodynamic_mass``,
``guyan_reduce``, ``cantilever_beam``.
"""
from __future__ import annotations

from typing import Callable, Optional, Sequence

import numpy as np
from scipy.linalg import eigh, expm


# ----------------------------------------------------------------------------
# helpers
def natural_frequencies(K, M):
    """Natural frequencies [Hz] and mass-normalised mode shapes of K x = w^2 M x."""
    w2, phi = eigh(np.asarray(K, float), np.asarray(M, float))
    return np.sqrt(np.clip(w2, 0.0, None)) / (2 * np.pi), phi


def slab_hydrodynamic_mass(rho, width, length, gap):
    """Hydrodynamic mass terms (M_H, M_I) for the barrel/vessel slab model.

    Takeuchi, Nucl. Eng. Des. 70 (1982) 401, eqs. (A.11)-(A.12).
    """
    base = 2.0 / 3.0 * rho * width * length**3 / gap
    return base * (1 + gap**2 / length**2), base * (1 - gap**2 / (2 * length**2))


def guyan_reduce(M, K, master: Sequence[int]):
    """Guyan (static) condensation onto the master DOFs.

    Returns (M_r, K_r, T) with x = T x_master, M_r = T' M T, K_r = T' K T.
    """
    M = np.asarray(M, float)
    K = np.asarray(K, float)
    n = K.shape[0]
    m = np.asarray(master, int)
    s = np.setdiff1d(np.arange(n), m)
    T = np.zeros((n, len(m)))
    T[m, np.arange(len(m))] = 1.0
    if len(s):
        T[np.ix_(s, np.arange(len(m)))] = -np.linalg.solve(K[np.ix_(s, s)], K[np.ix_(s, m)])
    return T.T @ M @ T, T.T @ K @ T, T


def cantilever_beam(length, n_el, EI, mass_per_length, tip_mass=0.0, rot_spring=None, kGA=None,
                    return_full=False):
    """Euler-Bernoulli cantilever (clamped at node 0) with consistent mass.

    ``kGA`` [N]: shear rigidity (shear coefficient x G x A); if given, the
    element stiffness is the Timoshenko one with Phi = 12 EI / (kGA le^2)
    (mass stays Euler-Bernoulli consistent).  Needed for short, thin tubes
    such as a core barrel, where shear adds ~20% to the tip compliance.

    DOFs per node: (w, theta); the clamped node is removed, so DOF 2k-2 is the
    deflection of node k (k = 1..n_el).  ``rot_spring`` [N m/rad] replaces the
    clamp's rotational fixity by a spring (Takeuchi & DeSanto 1980 use a
    rotational compliance at the barrel flange).
    Returns M, K (free DOFs) and the node positions.
    """
    le = length / n_el
    ph = 0.0 if kGA is None else 12.0 * EI / (kGA * le**2)
    k = EI / ((1 + ph) * le**3) * np.array([[12, 6 * le, -12, 6 * le],
                                            [6 * le, (4 + ph) * le**2, -6 * le, (2 - ph) * le**2],
                                            [-12, -6 * le, 12, -6 * le],
                                            [6 * le, (2 - ph) * le**2, -6 * le, (4 + ph) * le**2]])
    m = mass_per_length * le / 420 * np.array([[156, 22 * le, 54, -13 * le],
                                               [22 * le, 4 * le**2, 13 * le, -3 * le**2],
                                               [54, 13 * le, 156, -22 * le],
                                               [-13 * le, -3 * le**2, -22 * le, 4 * le**2]])
    N = 2 * (n_el + 1)
    K = np.zeros((N, N))
    M = np.zeros((N, N))
    for e in range(n_el):
        i = slice(2 * e, 2 * e + 4)
        K[i, i] += k
        M[i, i] += m
    M[-2, -2] += tip_mass
    if rot_spring is None:
        free = np.arange(2, N)
    else:
        K[1, 1] += rot_spring
        free = np.arange(1, N)
    out = (M[np.ix_(free, free)], K[np.ix_(free, free)], np.linspace(0, length, n_el + 1))
    if return_full:
        # full matrices and free-DOF indices, e.g. for support reactions K[fixed, free] @ x
        return out + (M, K, free)
    return out


def beam_matrices(x_nodes, EI, mass_per_length, kGA=None):
    """Full (unconstrained) K and consistent M of a beam with arbitrary node positions.

    DOFs per node: (w, theta = dw/dx).  ``mass_per_length`` is a scalar or one value per
    element.  ``kGA``: Timoshenko shear rigidity as in :func:`cantilever_beam`.
    """
    x_nodes = np.asarray(x_nodes, float)
    n_el = len(x_nodes) - 1
    mu = np.broadcast_to(np.asarray(mass_per_length, float), (n_el,))
    N = 2 * (n_el + 1)
    K = np.zeros((N, N))
    M = np.zeros((N, N))
    for e in range(n_el):
        le = x_nodes[e + 1] - x_nodes[e]
        ph = 0.0 if kGA is None else 12.0 * EI / (kGA * le**2)
        k = EI / ((1 + ph) * le**3) * np.array([[12, 6 * le, -12, 6 * le],
                                                [6 * le, (4 + ph) * le**2, -6 * le, (2 - ph) * le**2],
                                                [-12, -6 * le, 12, -6 * le],
                                                [6 * le, (2 - ph) * le**2, -6 * le, (4 + ph) * le**2]])
        m = mu[e] * le / 420 * np.array([[156, 22 * le, 54, -13 * le],
                                         [22 * le, 4 * le**2, 13 * le, -3 * le**2],
                                         [54, 13 * le, 156, -22 * le],
                                         [-13 * le, -3 * le**2, -22 * le, 4 * le**2]])
        i = slice(2 * e, 2 * e + 4)
        K[i, i] += k
        M[i, i] += m
    return M, K


# ----------------------------------------------------------------------------
class LinearStructure:
    """Linear structure M x'' + C x' + K x = f, advanced exactly over a step.

    hold="zoh": load constant over the step (value at the end of the step).
    hold="foh": load linear from the previous step's load to the new one.
    """

    def __init__(self, M, K, C=None, hold: str = "zoh"):
        self.M = np.atleast_2d(np.asarray(M, float))
        self.K = np.atleast_2d(np.asarray(K, float))
        n = self.M.shape[0]
        self.C = np.zeros((n, n)) if C is None else np.atleast_2d(np.asarray(C, float))
        if hold not in ("zoh", "foh"):
            raise ValueError(hold)
        self.hold = hold
        self.n = n
        self.x = np.zeros(n)
        self.v = np.zeros(n)
        self.f_prev = np.zeros(n)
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
        # augmented exponential: d/dt [s, f0, df] = [[A, B, B tau], ...]
        aug = np.zeros((2 * n + 2 * n, 2 * n + 2 * n))
        aug[: 2 * n, : 2 * n] = A
        aug[: 2 * n, 2 * n: 3 * n] = B
        aug[2 * n: 3 * n, 3 * n:] = np.eye(n) / dt
        E = expm(aug * dt)
        self._Phi = E[: 2 * n, : 2 * n]
        self._G0 = E[: 2 * n, 2 * n: 3 * n]          # int e^{A s} ds B
        self._G1 = E[: 2 * n, 3 * n:]                # response to a unit ramp over the step
        self._dt = dt

    def step(self, f, dt):
        if self._dt != dt:
            self._build(dt)
        f = np.asarray(f, float)
        s = np.concatenate([self.x, self.v])
        if self.hold == "zoh":
            s = self._Phi @ s + self._G0 @ f
        else:
            s = self._Phi @ s + self._G0 @ self.f_prev + self._G1 @ (f - self.f_prev)
        self.f_prev = f.copy()
        self.x, self.v = s[: self.n], s[self.n:]


class ModalStructure:
    """Modal superposition: x = Phi q, q_j'' + 2 zeta_j w_j q_j' + w_j^2 q_j = Phi_j' f / m_j*.

    Parameters
    ----------
    freqs_hz : natural frequencies [Hz] of the retained modes.
    gen_mass : generalized masses m_j* [kg] (Phi' M Phi, diagonal).
    shapes : (n_dof, n_modes) mode shapes Phi.
    zeta : modal damping ratios (scalar or per mode).
    """

    def __init__(self, freqs_hz, gen_mass, shapes, zeta=0.0, hold="foh"):
        self.w = 2 * np.pi * np.asarray(freqs_hz, float)
        self.m = np.asarray(gen_mass, float)
        self.Phi = np.atleast_2d(np.asarray(shapes, float))
        nm = len(self.w)
        z = np.broadcast_to(np.asarray(zeta, float), (nm,))
        self._modal = LinearStructure(np.diag(self.m), np.diag(self.m * self.w**2),
                                      np.diag(2 * z * self.w * self.m), hold=hold)

    @property
    def q(self):
        return self._modal.x

    @property
    def x(self):
        return self.Phi @ self._modal.x

    @property
    def v(self):
        return self.Phi @ self._modal.v

    def set_modal_state(self, q, qdot=None):
        self._modal.x = np.asarray(q, float).copy()
        self._modal.v = np.zeros_like(self._modal.x) if qdot is None else np.asarray(qdot, float).copy()

    def step(self, f, dt):
        self._modal.step(self.Phi.T @ np.asarray(f, float), dt)


class NewmarkStructure:
    """Implicit Newmark (gamma = 1/2, beta = 1/4: average acceleration).

    M a + C v + K x + f_nl(x) = f.  ``nonlinear(x) -> (force, tangent)`` adds a
    nonlinear support force (gaps, snubbers) solved by Newton iteration.
    Unconditionally stable for linear problems; no amplitude decay, period
    error O((w dt)^2).
    """

    def __init__(self, M, K, C=None, nonlinear: Optional[Callable] = None, tol=1e-10, maxit=30):
        self.M = np.atleast_2d(np.asarray(M, float))
        self.K = np.atleast_2d(np.asarray(K, float))
        n = self.M.shape[0]
        self.C = np.zeros((n, n)) if C is None else np.atleast_2d(np.asarray(C, float))
        self.nl = nonlinear
        self.tol, self.maxit = tol, maxit
        self.n = n
        self.x = np.zeros(n)
        self.v = np.zeros(n)
        self.a = None
        self.iterations = 0

    def _fnl(self, x):
        if self.nl is None:
            return np.zeros(self.n), np.zeros((self.n, self.n))
        f, kt = self.nl(x)
        return np.atleast_1d(np.asarray(f, float)), np.atleast_2d(np.asarray(kt, float))

    def step(self, f, dt):
        f = np.asarray(f, float)
        b, g = 0.25, 0.5
        if self.a is None:
            self.a = np.linalg.solve(self.M, f - self.C @ self.v - self.K @ self.x - self._fnl(self.x)[0])
        x0, v0, a0 = self.x, self.v, self.a
        c0 = 1.0 / (b * dt**2)
        c1 = g / (b * dt)
        # predictor terms
        ax = c0 * x0 + v0 / (b * dt) + (0.5 / b - 1.0) * a0
        vx = c1 * x0 + (g / b - 1.0) * v0 + dt * (g / (2 * b) - 1.0) * a0
        Keff_lin = self.K + c0 * self.M + c1 * self.C
        rhs_lin = f + self.M @ ax + self.C @ vx
        x = x0.copy()
        for it in range(self.maxit):
            fnl, kt = self._fnl(x)
            r = rhs_lin - Keff_lin @ x - fnl
            dx = np.linalg.solve(Keff_lin + kt, r)
            x = x + dx
            if np.linalg.norm(dx) <= self.tol * (np.linalg.norm(x) + 1e-30):
                break
        self.iterations = it + 1
        a = c0 * (x - x0) - v0 / (b * dt) - (0.5 / b - 1.0) * a0
        v = v0 + dt * ((1 - g) * a0 + g * a)
        self.x, self.v, self.a = x, v, a
