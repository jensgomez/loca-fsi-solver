"""Benchmark V4.2: coupled barrel/vessel slab model of Takeuchi (1982).

Source: K. Takeuchi, "Evaluation of hydrodynamic mass methods in reactor
applications", Nucl. Eng. Des. 70 (1982) 401-410, Section 3 and Appendix A.

Geometry and data (from the paper):
  barrel slab  M_B = 700.35e3 kg, spring to vessel k_B = 17.513e3 MN/m
  vessel slab  M_V = 315.2e3 kg,  spring to ground  k_V = 2.452e3 MN/m
  slab height L = 7.62 m, width w = 1.168 m, gap b = 0.254 m each side
  water density rho = 749.7 kg/m^3
Fluid: the two downcomer gaps form a U-tube: closed at the top (z = 0) on
both sides and joined at the bottom (z = L), as in the potential-flow
boundary conditions of Appendix A.  It is modelled as one MOC pipe of length
2L: side 1 = first half, side 2 = second half.

Coupling (weak, explicit, once per fluid step):
  fluid  <- (dA/dt)/A = -s * (v_B - v_V) / b   (s = +1 side 1, -1 side 2)
  struct <- F_B = -sum_i s_i p_i w dz_i,  F_V = -F_B
Barrel displacement is positive towards side 1.

ASSUMPTION: the paper gives no sound speed for this test; c is a parameter.
As c -> infinity the coupled frequencies must tend to the paper's
hydrodynamic-mass values 7.52 Hz and 19.68 Hz.
"""
from __future__ import annotations

import numpy as np

from locafsi.moc import AcousticPipe
from locafsi.structure import LinearStructure

MB, KB = 700.35e3, 17.513e9
MV, KV = 315.2e3, 2.452e9
L, W, B = 7.62, 1.168, 0.254
RHO = 749.7
PAPER_IN_AIR_HZ = (7.56, 46.69)
PAPER_IN_WATER_HZ = (7.52, 19.68)

K_STRUCT = np.array([[KV + KB, -KB], [-KB, KB]])   # dof: [vessel, barrel]
M_STRUCT = np.diag([MV, MB])


def _side_sign(n_per_side):
    s = np.ones(2 * n_per_side + 1)
    s[n_per_side + 1 :] = -1.0
    s[n_per_side] = 0.0          # bottom node joins the two sides
    return s


def _node_weights(n_per_side, dz):
    wts = np.full(2 * n_per_side + 1, dz)
    wts[0] = wts[-1] = 0.5 * dz
    wts[n_per_side] = dz          # half on each side; sign 0 anyway
    return wts


def simulate(c=1000.0, n_per_side=20, t_end=4.0, x_barrel0=1e-3):
    """Free vibration after an initial barrel offset, weak (explicit staggered)
    coupling: the fluid step uses the wall velocity at the start of the step,
    then the structure is advanced with the new pressures.

    Returns t, x_V, x_B and the pressure history at the top of side 1.
    """
    pipe = AcousticPipe(2 * L, 2 * n_per_side, RHO, c)
    st = LinearStructure(M_STRUCT, K_STRUCT)
    st.x[:] = [0.0, x_barrel0]
    s = _side_sign(n_per_side)
    area_w = W * _node_weights(n_per_side, pipe.dz)
    dt = pipe.dt
    n_steps = int(round(t_end / dt))
    out = np.empty((n_steps + 1, 3))
    out[0] = [st.x[0], st.x[1], pipe.p[0]]
    for k in range(n_steps):
        v_rel = st.v[1] - st.v[0]
        pipe.step(-s * v_rel / B)
        fb = -np.sum(s * pipe.p * area_w)
        st.step([-fb, fb], dt)
        out[k + 1] = [st.x[0], st.x[1], pipe.p[0]]
    t = np.arange(n_steps + 1) * dt
    return t, out[:, 0], out[:, 1], out[:, 2]


def coupled_eigenfrequencies(c=1000.0, n_per_side=200):
    """Independent reference: eigenvalues of the semi-discrete linear system
    (finite volumes on a staggered grid, not MOC), lowest two structural-like
    frequencies in Hz."""
    n = 2 * n_per_side
    dz = 2 * L / n
    # pressures at cell centres (n), velocities at interior faces (n-1)
    zc = (np.arange(n) + 0.5) * dz
    s = np.where(zc < L, 1.0, -1.0)
    # state: [p(n), u(n-1), xV, xB, vV, vB]
    N = n + (n - 1) + 4
    A = np.zeros((N, N))
    ip = slice(0, n)
    iu0 = n
    ixv, ixb, ivv, ivb = N - 4, N - 3, N - 2, N - 1
    k = RHO * c**2
    for i in range(n):
        if i > 0:
            A[i, iu0 + i - 1] += k / dz      # -k du/dz : +u_{i-1/2}
        if i < n - 1:
            A[i, iu0 + i] -= k / dz
        A[i, ivb] += -k * s[i] / B          # source -k * (-s v_rel / B)... sign below
        A[i, ivv] -= -k * s[i] / B
    # dp/dt = -k du/dz - k*(dA/dt)/A,  (dA/dt)/A = -s v_rel/B  ->  + k s v_rel / B
    A[ip, ivb] *= -1
    A[ip, ivv] *= -1
    for j in range(n - 1):
        A[iu0 + j, j] = 1.0 / (RHO * dz)
        A[iu0 + j, j + 1] = -1.0 / (RHO * dz)
    A[ixv, ivv] = 1.0
    A[ixb, ivb] = 1.0
    Minv = np.linalg.inv(M_STRUCT)
    Kp = -Minv @ K_STRUCT
    A[ivv, ixv], A[ivv, ixb] = Kp[0]
    A[ivb, ixv], A[ivb, ixb] = Kp[1]
    fb_row = -s * W * dz                 # F_B = -sum s p w dz
    A[ivb, ip] += fb_row / MB
    A[ivv, ip] -= fb_row / MV
    lam = np.linalg.eigvals(A)
    f = np.sort(np.abs(lam.imag[lam.imag > 1e-6]) / (2 * np.pi))
    return f


def peak_frequencies(t, x, n_peaks=2, f_max=60.0):
    """Frequencies of the largest spectral peaks (Hann window, zero padding,
    parabolic interpolation on the log spectrum)."""
    dt = t[1] - t[0]
    y = (x - x.mean()) * np.hanning(len(x))
    nfft = 1 << (len(x) * 8 - 1).bit_length()
    spec = np.abs(np.fft.rfft(y, nfft))
    f = np.fft.rfftfreq(nfft, dt)
    m = f < f_max
    spec, f = spec[m], f[m]
    peaks = [i for i in range(1, len(spec) - 1) if spec[i] > spec[i - 1] and spec[i] >= spec[i + 1]]
    peaks = sorted(peaks, key=lambda i: spec[i], reverse=True)[:n_peaks]
    res = []
    df = f[1] - f[0]
    for i in sorted(peaks):
        a, b_, c_ = np.log(spec[i - 1 : i + 2])
        res.append(f[i] + 0.5 * (a - c_) / (a - 2 * b_ + c_) * df)
    return res


def natural_frequencies_in_air():
    from locafsi.structure import natural_frequencies

    return natural_frequencies(K_STRUCT, M_STRUCT)[0]
