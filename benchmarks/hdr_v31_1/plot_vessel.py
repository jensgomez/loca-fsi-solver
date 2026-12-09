"""Finding 17: vessel motion (A7.22) and the KS1010 transducer at its reported elevation (A7.9).

Usage:
  python benchmarks/hdr_v31_1/plot_vessel.py run    # 10 runs of 0-100 ms (about 45 min on 4 cores, 4 at a time)
  python benchmarks/hdr_v31_1/plot_vessel.py plot   # hdr_vessel_vs_test.png, hdr_vessel_sensitivity.png + tables
Cache: $HDR_CACHE (default /tmp/hdr_vessel).
"""
from __future__ import annotations

import os
import pathlib
import sys
import warnings

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import measured as ms  # noqa: E402
import model as m  # noqa: E402

CACHE = pathlib.Path(os.environ.get("HDR_CACHE", "/tmp/hdr_vessel"))
PSI, IN, BAR_PSI, LBF, INLBF = 6894.76, 1 / 0.0254, 14.5038, 0.224809, 8.85075
KW = {"v": {}, "nov": dict(vessel=False), "nothrust": dict(thrust=False), "soft": dict(k_skirt=3e10),
      "nocomp": dict(k_comp=0.0)}
LABEL = {"v": "vessel motion", "nov": "fixed vessel", "nothrust": "vessel motion, no break thrust",
         "soft": "vessel motion, base rotational spring 3e10 N m/rad", "nocomp": "vessel motion, no compensator spring"}
RUNS = [("v", nt, nz, a) for nt, nz in ((16, 17), (24, 25), (32, 33)) for a in ("full", "isotropic")] + \
       [(tag, 24, 25, "full") for tag in ("nov", "nothrust", "soft", "nocomp")]
LAT = {"full": "full-area lattice", "isotropic": "half-area lattice"}


def run():
    CACHE.mkdir(parents=True, exist_ok=True)
    warnings.simplefilter("ignore")
    for tag, nt, nz, areas in RUNS:
        r = m.simulate(0.1, nt, nz, shell=(0, 2, 3, 4), areas=areas, **KW[tag])
        np.savez(CACHE / f"{tag}_{areas}_{nt}x{nz}.npz", **{k: v for k, v in r.items() if isinstance(v, np.ndarray)})
        print(tag, nt, nz, areas, "flash", r["flash_time"], flush=True)


def load(tag, nt, nz, areas):
    f = CACHE / f"{tag}_{areas}_{nt}x{nz}.npz"
    return np.load(f) if f.exists() else None


def avg5(t, y):
    k = max(1, int(round(0.005 / (t[1] - t[0]))))
    yp = np.concatenate([np.full(k // 2, y[0]), y, np.full(k - 1 - k // 2, y[-1])])
    return np.convolve(yp, np.ones(k) / k, mode="valid")


def mean(t, y, t0=0.010, t1=0.020):
    s = (t >= t0) & (t <= t1)
    return float(np.mean(y[s]))


def vessel_translation_test():
    """Beam-type vessel translation towards 90 deg from the two opposite transducers [s, mm]."""
    t = np.linspace(0, 0.1, 101)
    a = np.interp(t, ms.BS0106_TEST[:, 0], ms.BS0106_TEST[:, 1])
    b = np.interp(t, ms.BS0108_TEST[:, 0], ms.BS0108_TEST[:, 1])
    return t, 0.5 * (a - b)


def tables():
    P0 = m.P0 / PSI
    tv, xv = vessel_translation_test()
    print("| Case | Downcomer at nozzle [psi] | dp min, 5 ms avg [psi] | KS1010 first peak [in] | at [ms] | of which shell / "
          "vessel hoop [in] | vessel at nozzle elevation, 20 ms / max [in] | barrel flange shear [lbf] | "
          "barrel flange moment [in-lbf] | compensator force [lbf] |")
    print("|---|---|---|---|---|---|---|---|---|---|")
    print(f"| HDR test | -132 | -131 | {ms.KSI010_TEST[:, 1].max() / 25.4:.3f} | 20 | | "
          f"{np.interp(0.02, tv, xv) / 25.4:.3f} / {xv.min() / 25.4:.3f} | | | |")
    for tag, nt, nz, areas in RUNS:
        r = load(tag, nt, nz, areas)
        if r is None:
            continue
        t = r["t"]
        d = r["disp_120"] * IN
        i = int(np.argmax(d[t < 0.03]))
        dp = avg5(t, r["dp_noz90"] / PSI)
        vn = r["disp_vessel_noz"] * IN
        print(f"| {LABEL[tag]}, {LAT[areas]}, {nt} x {nz} | {mean(t, r['p_dc_noz'] / PSI) - P0:.0f} | {dp[t < 0.02].min():.0f} | "
              f"{d[i]:.3f} | {t[i] * 1e3:.0f} | {r['disp_120_shell'][i] * IN:.3f} / {r['disp_vessel_hoop'][i] * IN:.4f} | "
              f"{np.interp(0.02, t, vn):.4f} / {vn[np.argmax(abs(vn))]:.4f} | {np.abs(r['V_support']).max() * LBF:.2e} | "
              f"{np.abs(r['M_support']).max() * INLBF:.2e} | {np.abs(r['F_comp']).max() * LBF:.2e} |")


def plot():
    P0 = m.P0 / PSI
    tv, xv = vessel_translation_test()
    fig, axs = plt.subplots(2, 3, figsize=(16, 8.5))
    ax = axs.ravel()
    sty = [("v", 16, 17, "full", "#9ecae1", "-"), ("v", 24, 25, "full", "#3182bd", "-"), ("v", 32, 33, "full", "#08519c", "-"),
           ("v", 24, 25, "isotropic", "#e6550d", "-"), ("nov", 24, 25, "full", "#999999", "--")]
    for tag, nt, nz, areas, col, ls in sty:
        r = load(tag, nt, nz, areas)
        if r is None:
            continue
        t = r["t"] * 1e3
        lab = f"{LABEL[tag]}, {LAT[areas]}, {nt} x {nz}"
        ax[0].plot(t, r["disp_120"] * IN, ls, color=col, lw=1.2, label=lab)
        ax[1].plot(t, r["disp_vessel_noz"] * IN, ls, color=col, lw=1.2, label=lab)
        ax[2].plot(t, avg5(r["t"], r["dp_noz90"] / PSI), ls, color=col, lw=1.2, label=lab)
        ax[3].plot(t, avg5(r["t"], r["p_dc_noz"] / PSI) - P0, ls, color=col, lw=1.2, label=lab)
        ax[4].plot(t, r["V_support"] * LBF / 1e3, ls, color=col, lw=1.2, label=lab)
        ax[5].plot(t, r["M_support"] * INLBF / 1e6, ls, color=col, lw=1.2, label=lab)
    ax[0].plot(ms.KSI010_TEST[:, 0] * 1e3, ms.KSI010_TEST[:, 1] / 25.4, "k-", lw=2, label="HDR test KS1010")
    ax[1].plot(tv * 1e3, xv / 25.4, "k-", lw=2, label="HDR test, (BS0106 - BS0108)/2")
    ax[2].plot(ms.KP0009_TEST[:, 0] * 1e3, ms.KP0009_TEST[:, 1] * BAR_PSI, "k-", lw=2, label="HDR test KP0009")
    tm = ms.KP0009_MULTIFLEX_POST
    ax[2].plot(tm[:, 0] * 1e3, tm[:, 1] * BAR_PSI, "-", color="#2ca25f", lw=1.5, label="MULTIFLEX post-test")
    a = ms.BP9109_TEST
    ax[3].plot(a[:, 0] * 1e3, (a[:, 1] - a[0, 1]) * BAR_PSI, "k-", lw=2, label="HDR test BP9109")
    titles = ["Barrel displacement relative to the vessel, 120°, z = 308 in (KS1010)",
              "Vessel displacement towards 90° at the nozzle elevation", "Barrel Δp at the nozzle (KP0009), 5 ms avg",
              "Downcomer at the nozzle, 90° (BP9109), 5 ms avg", "Barrel flange shear", "Barrel flange moment"]
    ylab = ["relative displacement [in]", "displacement [in]", "Δp [psi]", "pressure change from initial [psi]",
            "shear [1000 lbf]", "moment [10⁶ in-lbf]"]
    for a_, ti, yl in zip(ax, titles, ylab):
        a_.set(title=ti, xlabel="time [ms]", ylabel=yl, xlim=(-2, 100))
        a_.grid(alpha=0.3)
        a_.legend(fontsize=6.5)
    fig.suptitle("HDR V31.1 with vessel beam motion (A7.22)", fontsize=10)
    fig.tight_layout()
    fig.savefig(HERE / "hdr_vessel_vs_test.png", dpi=150)

    fig, ax = plt.subplots(1, 3, figsize=(16, 4.6))
    for (tag, col, ls) in (("v", "#08519c", "-"), ("nov", "#999999", "--"), ("nothrust", "#31a354", "-"),
                           ("soft", "#e6550d", "-"), ("nocomp", "#756bb1", "-")):
        r = load(tag, 24, 25, "full")
        if r is None:
            continue
        t = r["t"] * 1e3
        ax[0].plot(t, r["disp_120"] * IN, ls, color=col, lw=1.2, label=LABEL[tag])
        ax[1].plot(t, r["disp_vessel_noz"] * IN, ls, color=col, lw=1.2, label=LABEL[tag])
        ax[2].plot(t, r["M_support"] * INLBF / 1e6, ls, color=col, lw=1.2, label=LABEL[tag])
    r = load("v", 24, 25, "full")
    if r is not None:
        ax[0].plot(r["t"] * 1e3, r["disp_vessel_hoop"] * IN, ":", color="#08519c", lw=1, label="vessel hoop part")
        ax[0].plot(r["t"] * 1e3, r["disp_120_shell"] * IN, "-.", color="#08519c", lw=1, label="barrel shell part")
    ax[0].plot(ms.KSI010_TEST[:, 0] * 1e3, ms.KSI010_TEST[:, 1] / 25.4, "k-", lw=2, label="HDR test KS1010")
    ax[1].plot(tv * 1e3, xv / 25.4, "k-", lw=2, label="HDR test, (BS0106 - BS0108)/2")
    for a_, ti, yl in zip(ax, ("KS1010 relative displacement", "Vessel displacement at the nozzle elevation",
                               "Barrel flange moment"), ("[in]", "[in]", "[10⁶ in-lbf]")):
        a_.set(title=ti + ", full-area lattice, 24 x 25", xlabel="time [ms]", ylabel=yl, xlim=(-2, 100))
        a_.grid(alpha=0.3)
        a_.legend(fontsize=7)
    fig.tight_layout()
    fig.savefig(HERE / "hdr_vessel_sensitivity.png", dpi=150)
    tables()


if __name__ == "__main__":
    run() if (len(sys.argv) > 1 and sys.argv[1] == "run") else plot()
