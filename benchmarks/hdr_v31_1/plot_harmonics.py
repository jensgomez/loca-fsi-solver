"""Shell-harmonic study: barrel shell modes up to n = 4, 16 and 24 (finding 14).

Usage:
  python benchmarks/hdr_v31_1/plot_harmonics.py run    # 4 runs of 0-60 ms; 64 x 33 about 20 min, 96 x 33 about 1.5 h each
  python benchmarks/hdr_v31_1/plot_harmonics.py plot   # hdr_harmonics_vs_test.png from the cached runs
Lattice: 64 around for n <= 16 and 96 around for n <= 24 (4 nodes per circumferential wave).
Runs are cached in $HDR_CACHE (default /tmp/hdr_harmonics).  US units in the plot.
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

CACHE = pathlib.Path(os.environ.get("HDR_CACHE", "/tmp/hdr_harmonics"))
PSI, IN, BAR_PSI = 6894.76, 1 / 0.0254, 14.5038
T_END = 0.06
CASES = {  # name: (n_theta, n_z, n_max, colour, label)
    "64x33_n4": (64, 33, 4, "#9ecae1", "64 x 33, n ≤ 4"),
    "64x33_n16": (64, 33, 16, "#3182bd", "64 x 33, n ≤ 16"),
    "96x33_n4": (96, 33, 4, "#fdae6b", "96 x 33, n ≤ 4"),
    "96x33_n24": (96, 33, 24, "#e6550d", "96 x 33, n ≤ 24"),
}


def harmonics(n_max):
    return (0,) + tuple(range(2, n_max + 1))


def run():
    CACHE.mkdir(parents=True, exist_ok=True)
    warnings.simplefilter("ignore")
    for name, (nt, nz, nmax, _, _) in CASES.items():
        r = m.simulate(T_END, nt, nz, shell=harmonics(nmax), shell_n_modes=7, shell_f_max=None)   # 7 modes each (before A7.19)
        np.savez(CACHE / f"{name}.npz", **{k: v for k, v in r.items() if isinstance(v, np.ndarray)})
        print(name, "flash", r["flash_time"], flush=True)


def avg5(t, y):
    k = max(1, int(round(0.005 / (t[1] - t[0]))))
    return np.convolve(y, np.ones(k) / k, mode="same")


def plot():
    fig, ax = plt.subplots(1, 2, figsize=(12, 4.8))
    for name, (_, _, _, col, lab) in CASES.items():
        f = CACHE / f"{name}.npz"
        if not f.exists():
            continue
        r = np.load(f)
        t = r["t"] * 1e3
        ax[0].plot(t, avg5(r["t"], r["dp_noz90"] / PSI), color=col, lw=1.3, label=lab)
        ax[1].plot(t, r["disp_120"] * IN, color=col, lw=1.3, label=lab)
    tk = ms.KP0009_TEST
    ax[0].plot(tk[:, 0] * 1e3, tk[:, 1] * BAR_PSI, "k-", lw=2, label="HDR test KP0009")
    tm = ms.KP0009_MULTIFLEX_POST
    ax[0].plot(tm[:, 0] * 1e3, tm[:, 1] * BAR_PSI, "-", color="#2ca25f", lw=1.5, label="MULTIFLEX post-test")
    ax[0].axhline(-12 * BAR_PSI, color="#e6550d", ls=":", label="FLUX rigid barrel, ~-12 bar")
    ax[0].axhline(-8 * BAR_PSI, color="#756bb1", ls=":", label="K-FIX, ~-8 bar")
    ts = ms.KSI010_TEST
    ax[1].plot(ts[:, 0] * 1e3, ts[:, 1] / 25.4, "k-", lw=2, label="HDR test KSI010")
    ax[0].set(xlabel="time [ms]", ylabel="Δp, 5 ms running average [psi]",
              title="Barrel Δp at the nozzle (KP0009)", xlim=(-2, 60))
    ax[1].set(xlabel="time [ms]", ylabel="radial displacement [in]", title="Barrel displacement, 120° (KSI010)",
              xlim=(-2, 60))
    for a in ax:
        a.grid(alpha=0.3)
        a.legend(fontsize=7)
    fig.suptitle("HDR V31.1, revised inputs: beam + shell harmonics n = 0, 2..n_max", fontsize=10)
    fig.tight_layout()
    fig.savefig(HERE / "hdr_harmonics_vs_test.png", dpi=150)


if __name__ == "__main__":
    run() if (len(sys.argv) > 1 and sys.argv[1] == "run") else plot()
