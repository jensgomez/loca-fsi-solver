"""Step 1 (finding 15): shell modes by frequency cutoff (A7.19) vs the earlier 7 modes per harmonic.

Usage:
  python benchmarks/hdr_v31_1/plot_breathing.py run    # 4 runs of 0-100 ms (about 2, 4, 8 and 4 min)
  python benchmarks/hdr_v31_1/plot_breathing.py plot   # hdr_breathing_vs_test.png + table on stdout
Downcomer and barrel-interior pressures are compared separately, as drops from the initial pressure
(the test starts at about 108.3 bar, the model at 110 bar).  Cache: $HDR_CACHE (default /tmp/hdr_breathing).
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

CACHE = pathlib.Path(os.environ.get("HDR_CACHE", "/tmp/hdr_breathing"))
PSI, IN, BAR_PSI = 6894.76, 1 / 0.0254, 14.5038
SH = (0, 2, 3, 4)
CASES = {  # name: (n_theta, n_z, kwargs, colour, label)
    "m7_24x25": (24, 25, dict(shell=SH, shell_n_modes=7, shell_f_max=None), "#999999", "7 modes/harmonic, 24 x 25"),
    "fc_16x17": (16, 17, dict(shell=SH), "#9ecae1", "700 Hz cutoff, 16 x 17"),
    "fc_24x25": (24, 25, dict(shell=SH), "#3182bd", "700 Hz cutoff, 24 x 25"),
    "fc_32x33": (32, 33, dict(shell=SH), "#08519c", "700 Hz cutoff, 32 x 33"),
}


def run():
    CACHE.mkdir(parents=True, exist_ok=True)
    warnings.simplefilter("ignore")
    for name, (nt, nz, kw, _, _) in CASES.items():
        r = m.simulate(0.1, nt, nz, **kw)
        np.savez(CACHE / f"{name}.npz", **{k: v for k, v in r.items() if isinstance(v, np.ndarray)})
        print(name, "flash", r["flash_time"], flush=True)


def avg5(t, y):
    k = max(1, int(round(0.005 / (t[1] - t[0]))))
    yp = np.concatenate([np.full(k // 2, y[0]), y, np.full(k - 1 - k // 2, y[-1])])   # edge-padded
    return np.convolve(yp, np.ones(k) / k, mode="valid")


def at(t, y, t0, t1):
    s = (t >= t0) & (t <= t1)
    return float(np.mean(y[s]))


def table():
    P0 = m.P0 / PSI
    tst = lambda a, t0, t1: at(a[:, 0], a[:, 1], t0, t1)   # noqa: E731
    rows = [("HDR test", (tst(ms.BP9109_TEST, .01, .02) - ms.P_INIT_TEST_BAR) * BAR_PSI,
             (tst(ms.BP9117_TEST, .01, .02) - ms.P_INIT_TEST_BAR) * BAR_PSI,
             tst(ms.BP8302_TEST_DROP, .01, .02) * BAR_PSI, -131.0, 0.035, 0.035, None, None)]
    for name, (_, _, _, _, lab) in CASES.items():
        f = CACHE / f"{name}.npz"
        if not f.exists():
            continue
        r = np.load(f)
        t = r["t"]
        dp = avg5(t, r["dp_noz90"] / PSI)
        d = r["disp_120"] * IN
        rows.append((lab, at(t, r["p_dc_noz"] / PSI, .01, .02) - P0, at(t, r["p_dc_opp"] / PSI, .01, .02) - P0,
                     at(t, r["p_in_noz"] / PSI, .01, .02) - P0, float(dp[t < 0.02].min()),
                     float(d[t < 0.03].max()), float(d.max()),
                     float(np.abs(r["V_support"]).max() * 0.224809), float(np.abs(r["M_support"]).max() * 8.85075)))
    print("| Case | Downcomer at nozzle, drop 10-20 ms [psi] | Downcomer opposite, drop [psi] | Interior, drop [psi] "
          "| dp min, 5 ms avg [psi] | first disp peak [in] | max disp [in] | max shear [lbf] | max moment [in-lbf] |")
    print("|---|---|---|---|---|---|---|---|---|")
    for r in rows:
        v = "" if r[7] is None else f"{r[7]:.2e}"
        mo = "" if r[8] is None else f"{r[8]:.2e}"
        print(f"| {r[0]} | {r[1]:.0f} | {r[2]:.0f} | {r[3]:.0f} | {r[4]:.0f} | {r[5]:.3f} | {r[6]:.3f} | {v} | {mo} |")


def plot():
    fig, axs = plt.subplots(2, 3, figsize=(16, 8.5))
    ax = axs.ravel()
    P0 = m.P0 / PSI
    for name, (_, _, _, col, lab) in CASES.items():
        f = CACHE / f"{name}.npz"
        if not f.exists():
            continue
        r = np.load(f)
        t = r["t"] * 1e3
        ls = "--" if name.startswith("m7") else "-"
        ax[0].plot(t, avg5(r["t"], r["p_dc_noz"] / PSI) - P0, ls, color=col, lw=1.2, label=lab)
        ax[1].plot(t, avg5(r["t"], r["p_dc_opp"] / PSI) - P0, ls, color=col, lw=1.2, label=lab)
        ax[2].plot(t, r["p_in_noz"] / PSI - P0, ls, color=col, lw=1.2, label=lab)
        ax[3].plot(t, avg5(r["t"], r["dp_noz90"] / PSI), ls, color=col, lw=1.2, label=lab)
        ax[4].plot(t, r["disp_120"] * IN, ls, color=col, lw=1.2, label=lab)
        ax[5].plot(t, r["V_support"] * 0.224809 / 1e5, ls, color=col, lw=1.2, label=lab)
    for a, arr, lab in ((ax[0], ms.BP9109_TEST, "HDR test BP9109"), (ax[1], ms.BP9117_TEST, "HDR test BP9117")):
        a.plot(arr[:, 0] * 1e3, (arr[:, 1] - ms.P_INIT_TEST_BAR) * BAR_PSI, "k-", lw=2, label=lab)
    ax[2].plot(ms.BP8302_TEST_DROP[:, 0] * 1e3, ms.BP8302_TEST_DROP[:, 1] * BAR_PSI, "k-", lw=2, label="HDR test BP8302")
    tk = ms.KP0009_TEST
    ax[3].plot(tk[:, 0] * 1e3, tk[:, 1] * BAR_PSI, "k-", lw=2, label="HDR test KP0009")
    tm = ms.KP0009_MULTIFLEX_POST
    ax[3].plot(tm[:, 0] * 1e3, tm[:, 1] * BAR_PSI, "-", color="#2ca25f", lw=1.5, label="MULTIFLEX post-test")
    ax[3].axhline(ms.KP0009_MULTIFLEX_MIN_BAR * BAR_PSI, color="#2ca25f", ls=":", label="MULTIFLEX pre-test minimum")
    ts = ms.KSI010_TEST
    ax[4].plot(ts[:, 0] * 1e3, ts[:, 1] / 25.4, "k-", lw=2, label="HDR test KSI010")
    ax[4].axhline(ms.KSI010_MULTIFLEX_MAX_MM / 25.4, color="#2ca25f", ls=":", label="MULTIFLEX pre-test maximum")
    titles = ["Downcomer at the nozzle, 90° (BP9109), 5 ms avg", "Downcomer opposite, 270° (BP9117), 5 ms avg",
              "Barrel interior at nozzle elevation (BP8302)", "Barrel Δp at the nozzle (KP0009), 5 ms avg",
              "Barrel displacement, 120° (KSI010)", "Barrel support shear"]
    ylab = ["pressure change from initial [psi]"] * 3 + ["Δp [psi]", "radial displacement [in]", "shear [1e5 lbf]"]
    for a, ti, yl in zip(ax, titles, ylab):
        a.set(title=ti, xlabel="time [ms]", ylabel=yl, xlim=(-2, 100))
        a.grid(alpha=0.3)
        a.legend(fontsize=6.5)
    fig.suptitle("HDR V31.1: shell modes by 700 Hz cutoff (breathing fix, A7.19) vs 7 modes per harmonic", fontsize=10)
    fig.tight_layout()
    fig.savefig(HERE / "hdr_breathing_vs_test.png", dpi=150)
    table()


if __name__ == "__main__":
    run() if (len(sys.argv) > 1 and sys.argv[1] == "run") else plot()
