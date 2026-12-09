"""Illustrate the HDR V31.1 network: vessel elevation, unrolled downcomer lattice, Takeuchi-like 8 x 7 mesh.

Run: python benchmarks/hdr_v31_1/plot_mesh.py  -> hdr_mesh.png (US units: inches, degrees).
"""
from __future__ import annotations

import pathlib
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Rectangle

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import model as m  # noqa: E402

IN = 1 / 0.0254


def nozzle_cells(n_theta, n_z):
    net = m.build(n_theta, n_z)[0]
    return net.legs["nozzle"].n


def lattice(ax, n_theta, n_z, title):
    """Unrolled downcomer sheet: circumference (deg) x elevation (in)."""
    th = np.arange(n_theta) * 360.0 / n_theta
    z = np.linspace(m.Z_BOT, m.Z_TOP, n_z + 1) * IN
    j_noz = int(np.argmin(abs(z - m.Z_NOZ * IN)))
    i_noz = int(round(90.0 / 360.0 * n_theta)) % n_theta
    leg_kw = dict(color="#4a7bb7", lw=0.8)
    for j in range(n_z + 1):            # circumferential legs (periodic: last one wraps to 360 deg)
        ax.plot([0, 360], [z[j], z[j]], **leg_kw)
    for i in range(n_theta):            # axial legs
        ax.plot([th[i], th[i]], [z[0], z[-1]], **leg_kw)
    T, Z = np.meshgrid(th, z)
    ax.plot(T, Z, "o", color="#1f3b66", ms=2.2 if n_theta > 10 else 4)
    ax.plot([360] * len(z), z, "o", mfc="none", mec="#1f3b66", ms=2.2 if n_theta > 10 else 4)  # periodic image
    # lower plenum legs leave every bottom node
    for t in th:
        ax.annotate("", xy=(t, z[0] - 0.06 * (z[-1] - z[0])), xytext=(t, z[0]),
                    arrowprops=dict(arrowstyle="-", color="#7f7f7f", lw=0.8, ls="--"))
    ax.plot(th[i_noz], z[j_noz], "s", color="#c0392b", ms=8, zorder=5, label="nozzle joint (break leg, K = 0.5)")
    ax.axvline(120, color="#2e8b57", lw=1, ls=":", label="displacement probe KSI010 (120°)")
    ax.set_xlim(-10, 370)
    ax.set_ylim(z[0] - 0.09 * (z[-1] - z[0]), z[-1] + 0.05 * (z[-1] - z[0]))
    ax.set_xticks(range(0, 361, 90))
    ax.set_xlabel("circumference θ [deg]")
    ax.set_ylabel("elevation [in]")
    dx = 2 * np.pi * m.R_DC * IN / n_theta
    dz = (z[1] - z[0])
    nc = nozzle_cells(n_theta, n_z)
    ax.set_title(f"{title}\n{n_theta} x {n_z} legs, cell {dx:.1f} in around x {dz:.1f} in high; nozzle {nc} MOC cell{'s' if nc > 1 else ''} at default dt",
                 fontsize=9)
    ax.text(180, z[0] - 0.075 * (z[-1] - z[0]), "to lower-plenum joint", ha="center", fontsize=7, color="#555")


def elevation(ax):
    """Side view of the vessel (half section, radius in inches) with the network overlaid."""
    r_in, r_out, r_ves = m.R_IN * IN, m.R_OUT * IN, m.R_VES * IN
    zb, zt, zc, zn = m.Z_BOT * IN, m.Z_TOP * IN, m.Z_COVER * IN, m.Z_NOZ * IN
    steel = "#b0b0b0"
    ax.add_patch(Rectangle((r_ves, 0), 6, zc + 6, color="#6d6d6d"))                 # vessel wall
    ax.add_patch(Rectangle((0, zc), r_ves + 6, 6, color="#6d6d6d"))                 # cover
    ax.add_patch(Rectangle((0, -6), r_ves + 6, 6, color="#6d6d6d"))                 # bottom
    ax.add_patch(Rectangle((r_in, zb), r_out - r_in, zt - zb, color=steel))         # barrel
    ax.add_patch(Rectangle((r_in, zt), r_ves - r_in, 4, color="#6d6d6d"))           # top flange (closes annulus)
    ax.add_patch(Rectangle((r_in - 3, zb - 4), r_out - r_in + 6, 4, color="#8e44ad"))  # mass ring
    noz_l, noz_r = m.NOZ_L * IN, m.NOZ_D * IN / 2
    ax.add_patch(Rectangle((r_ves + 6, zn - noz_r), noz_l, 2 * noz_r, color="#f2c6c0"))
    # network overlay
    rdc = m.R_DC * IN
    zz = np.linspace(zb, zt, 26)
    ax.plot([rdc] * len(zz), zz, "-o", color="#4a7bb7", ms=2.5, lw=1, label="downcomer lattice (one column shown)")
    ax.plot([rdc, 0], [zb, zb / 2], "--", color="#7f7f7f", lw=1, label="lower-plenum radial legs")
    ax.plot([0], [zb / 2], "D", color="#555", ms=6)
    ax.plot([6, 6], [zb / 2, zc], "-", color="#e67e22", lw=2.5, label="core + upper plenum leg")
    ax.plot([rdc, r_ves + 6 + noz_l], [zn, zn], "-", color="#c0392b", lw=2, label="break nozzle leg (MOC)")
    ax.plot(rdc, zn, "s", color="#c0392b", ms=7)
    ax.annotate("break\n(HEM critical flow,\nopens in 1 ms)", (r_ves + 6 + noz_l, zn), xytext=(r_ves + 6 + noz_l - 5, zn - 110),
                fontsize=7, ha="center", arrowprops=dict(arrowstyle="->", lw=0.8))
    zbeam = np.linspace(zb, zt, 26)
    ax.plot([r_in - 8] * len(zbeam), zbeam, "-", color="#27ae60", lw=1.5, marker="_", ms=6,
            label="barrel beam + shell nodes")
    ax.text(r_in - 12, zt + 8, "clamped", fontsize=7, ha="right", color="#27ae60")
    for zl, lab in [(0, "0"), (zb, f"{zb:.0f}"), (zn, f"{zn:.0f}"), (zt, f"{zt:.0f}"), (zc, f"{zc:.0f}")]:
        ax.axhline(zl, color="#ddd", lw=0.6, zorder=0)
        ax.text(-4, zl, lab, ha="right", va="center", fontsize=7)
    ax.text(rdc + 4, (zb + zt) / 2, f"downcomer gap {m.GAP * IN:.1f} in", rotation=90, fontsize=7, va="center")
    ax.text(26, zt - 60, f"barrel interior\nID {2 * r_in:.0f} in\nwall {m.T_WALL * IN:.2f} in", fontsize=7, ha="center")
    ax.text(26, zb / 2 + 8, "lower plenum\n(joint)", fontsize=7, ha="center")
    ax.text(26, zc - 25, "upper plenum", fontsize=7, ha="center")
    ax.text(r_out - 10, zb - 22, "13 500 kg ring", fontsize=7, ha="center", color="#8e44ad")
    ax.text(r_ves + 6 + noz_l / 2 + 8, zn + noz_r + 22, f"nozzle {m.NOZ_D * IN:.1f} in bore x {noz_l:.0f} in",
            fontsize=7, ha="center")
    ax.set_xlim(-30, r_ves + 6 + noz_l + 10)
    ax.set_ylim(-20, zc + 30)
    ax.set_xlabel("radius [in] (half section at θ = 90°)")
    ax.set_yticks([])
    ax.set_title("HDR vessel and network (elevations in inches)", fontsize=9)
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.09), ncol=2, fontsize=6.5, framealpha=0.95)


def main():
    fig = plt.figure(figsize=(16, 8))
    gs = fig.add_gridspec(1, 3, width_ratios=[1.3, 1, 1])
    elevation(fig.add_subplot(gs[0]))
    ax = fig.add_subplot(gs[1])
    lattice(ax, 24, 25, "Downcomer lattice used for the reported results")
    ax.legend(loc="lower left", fontsize=6.5, framealpha=0.95, bbox_to_anchor=(0, 0.06))
    lattice(fig.add_subplot(gs[2]), 8, 7, "Takeuchi-resolution lattice (MULTIFLEX-like)")
    fig.suptitle("HDR V31.1 model: unrolled downcomer annulus, break nozzle, lower plenum and core leg", fontsize=11)
    fig.tight_layout()
    out = HERE / "hdr_mesh.png"
    fig.savefig(out, dpi=150)
    print(out)


if __name__ == "__main__":
    main()
