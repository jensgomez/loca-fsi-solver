"""Revised-input HDR runs (A7.16-A7.18) against the test, MULTIFLEX and the other 1982 codes.

Usage:
  python benchmarks/hdr_v31_1/plot_revised.py run     # runs the cases (about 10 min on 4 cores, sequential ~15 min)
  python benchmarks/hdr_v31_1/plot_revised.py plot    # plots hdr_revised_vs_test.png from the cached runs
Runs are cached as .npz in $HDR_CACHE (default /tmp/hdr_revised).  US units in the plot.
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

CACHE = pathlib.Path(os.environ.get("HDR_CACHE", "/tmp/hdr_revised"))
PSI, IN, BAR_PSI = 6894.76, 1 / 0.0254, 14.5038
OLD = dict(temps="uniform", noz_l=m.NOZ_L_TAKEUCHI, t_open=1e-3, nozzle_f=0.015, vessel_flex=False,
           nozzle_courant=None)
M7 = dict(shell_n_modes=7, shell_f_max=None)     # finding 13 was run with 7 modes per harmonic (before A7.19)
CASES = {
    "old_24x25": (24, 25, dict(OLD, shell=(0, 2, 3, 4), **M7)),
    "rev_16x17": (16, 17, dict(shell=(0, 2, 3, 4), **M7)),
    "rev_24x25": (24, 25, dict(shell=(0, 2, 3, 4), **M7)),
    "rev_32x33": (32, 33, dict(shell=(0, 2, 3, 4), **M7)),
    "rev_rigid_24x25": (24, 25, dict(rigid=True)),
}
STYLE = {"old_24x25": ("#999999", "previous inputs, 24 x 25"), "rev_16x17": ("#9ecae1", "revised, 16 x 17"),
         "rev_24x25": ("#3182bd", "revised, 24 x 25"), "rev_32x33": ("#08519c", "revised, 32 x 33"),
         "rev_rigid_24x25": ("#e6550d", "revised, rigid barrel, 24 x 25")}


def run():
    CACHE.mkdir(parents=True, exist_ok=True)
    warnings.simplefilter("ignore")
    for name, (nt, nz, kw) in CASES.items():
        r = m.simulate(0.1, nt, nz, **kw)
        np.savez(CACHE / f"{name}.npz", **{k: v for k, v in r.items() if isinstance(v, np.ndarray)})
        print(name, "flash", r["flash_time"], flush=True)


def avg5(t, y):
    k = max(1, int(round(0.005 / (t[1] - t[0]))))
    return np.convolve(y, np.ones(k) / k, mode="same")


def plot():
    fig, ax = plt.subplots(1, 3, figsize=(16, 5))
    for name, (col, lab) in STYLE.items():
        f = CACHE / f"{name}.npz"
        if not f.exists():
            continue
        r = np.load(f)
        t = r["t"] * 1e3
        ls = "--" if name.startswith("old") else "-"
        ax[0].plot(t, r["p_top90"] / PSI, ls, color=col, lw=1.2, label=lab)
        ax[1].plot(t, avg5(r["t"], r["dp_noz90"] / PSI), ls, color=col, lw=1.2, label=lab)
        if "rigid" not in name:
            ax[2].plot(t, r["disp_120"] * IN, ls, color=col, lw=1.2, label=lab)
    tb = ms.BP9102_TEST
    ax[0].plot(tb[:, 0] * 1e3, tb[:, 1] * BAR_PSI, "k-", lw=2, label="HDR test BP9102")
    ax[0].axhline(ms.BP9102_MULTIFLEX_MIN_BAR * BAR_PSI, color="#2ca25f", ls=":", label="MULTIFLEX pre-test minimum")
    tk = ms.KP0009_TEST
    ax[1].plot(tk[:, 0] * 1e3, tk[:, 1] * BAR_PSI, "k-", lw=2, label="HDR test KP0009")
    tm = ms.KP0009_MULTIFLEX_POST
    ax[1].plot(tm[:, 0] * 1e3, tm[:, 1] * BAR_PSI, "-", color="#2ca25f", lw=1.5, label="MULTIFLEX post-test")
    ax[1].axhline(ms.KP0009_MULTIFLEX_MIN_BAR * BAR_PSI, color="#2ca25f", ls=":", label="MULTIFLEX pre-test minimum")
    ax[1].axhline(-12 * BAR_PSI, color="#e6550d", ls=":", label="FLUX rigid barrel, ~-12 bar (fig. 10)")
    ax[1].axhline(-8 * BAR_PSI, color="#756bb1", ls=":", label="K-FIX, ~-8 bar (fig. 16)")
    ts = ms.KSI010_TEST
    ax[2].plot(ts[:, 0] * 1e3, ts[:, 1] / 25.4, "k-", lw=2, label="HDR test KSI010")
    ax[2].axhline(ms.KSI010_MULTIFLEX_MAX_MM / 25.4, color="#2ca25f", ls=":", label="MULTIFLEX pre-test maximum")
    ax[0].set(xlabel="time [ms]", ylabel="pressure [psia]", title="Top of downcomer, 90° (BP9102)", xlim=(-2, 100))
    ax[1].set(xlabel="time [ms]", ylabel="Δp, 5 ms running average [psi]",
              title="Barrel Δp at the nozzle (KP0009)", xlim=(-2, 100))
    ax[2].set(xlabel="time [ms]", ylabel="radial displacement [in]", title="Barrel displacement, 120° (KSI010)",
              xlim=(-2, 100))
    for a in ax:
        a.grid(alpha=0.3)
        a.legend(fontsize=6.5, loc="lower right" if a is not ax[2] else "lower left")
    fig.suptitle("HDR V31.1: revised inputs (pipe 1.506 m, 1.2 ms opening, graded temperatures, friction, "
                 "vessel-flexible wave speed, nozzle Courant 0.9); beam + shell n = 0, 2, 3, 4", fontsize=9.5)
    fig.tight_layout()
    fig.savefig(HERE / "hdr_revised_vs_test.png", dpi=150)


if __name__ == "__main__":
    run() if (len(sys.argv) > 1 and sys.argv[1] == "run") else plot()
