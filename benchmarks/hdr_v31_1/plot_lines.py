"""Finding 16: attached lines (A7.20), probe-location check, and the Wolf transducer comparison.

Usage:
  python benchmarks/hdr_v31_1/plot_lines.py run    # 14 runs of 0-100 ms (about 35 min on 4 cores if run in parallel)
  python benchmarks/hdr_v31_1/plot_lines.py plot   # hdr_lines_vs_test.png, hdr_probe_check.png + tables on stdout
Pressures are compared as changes from the initial value (test 108.3 bar, model 110 bar).
Cache: $HDR_CACHE (default /tmp/hdr_lines).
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

CACHE = pathlib.Path(os.environ.get("HDR_CACHE", "/tmp/hdr_lines"))
PSI, IN, BAR_PSI = 6894.76, 1 / 0.0254, 14.5038
L = m.LINES
KW = {"base": {}, "lines": dict(lines=L), "mixed": dict(lines={"mixed": L["mixed"]}),
      "nomixed": dict(lines={k: v for k, v in L.items() if k != "mixed"}),
      "area": dict(lines=L, lines_scale=(2.25, 1.0)), "len": dict(lines=L, lines_scale=(1.0, 2.0)),
      "dead": dict(lines=L, mixed="dead"), "full": dict(areas="full")}
RUNS = [("base", 16, 17), ("lines", 16, 17), ("base", 24, 25), ("lines", 24, 25), ("mixed", 24, 25),
        ("nomixed", 24, 25), ("area", 24, 25), ("len", 24, 25), ("dead", 24, 25), ("base", 32, 33), ("lines", 32, 33),
        ("full", 16, 17), ("full", 24, 25), ("full", 32, 33)]
LABEL = {"base": "no lines", "lines": "all lines", "mixed": "mixed-water loop only", "nomixed": "all but the loop",
         "area": "all lines, bore x 1.5", "len": "all lines, length x 2", "dead": "all lines, loop as two dead ends",
         "full": "no lines, full-area lattice"}


def run():
    CACHE.mkdir(parents=True, exist_ok=True)
    warnings.simplefilter("ignore")
    for tag, nt, nz in RUNS:
        r = m.simulate(0.1, nt, nz, shell=(0, 2, 3, 4), **KW[tag])
        np.savez(CACHE / f"{tag}_{nt}x{nz}.npz", **{k: v for k, v in r.items() if isinstance(v, np.ndarray)})
        print(tag, nt, nz, "flash", r["flash_time"], flush=True)


def avg5(t, y):
    k = max(1, int(round(0.005 / (t[1] - t[0]))))
    yp = np.concatenate([np.full(k // 2, y[0]), y, np.full(k - 1 - k // 2, y[-1])])
    return np.convolve(yp, np.ones(k) / k, mode="valid")


def mean(t, y, t0=0.010, t1=0.020):
    s = (t >= t0) & (t <= t1)
    return float(np.mean(y[s]))


def load(tag, nt, nz):
    f = CACHE / f"{tag}_{nt}x{nz}.npz"
    return np.load(f) if f.exists() else None


def tables():
    P0 = m.P0 / PSI
    tst = lambda a: mean(a[:, 0], a[:, 1])   # noqa: E731
    print("| Case | Downcomer at nozzle [psi] | Downcomer opposite [psi] | Interior [psi] | dp min, 5 ms avg [psi] "
          "| first disp peak [in] | max shear [lbf] | max moment [in-lbf] | break mass [lbm] |")
    print("|---|---|---|---|---|---|---|---|---|")
    print(f"| HDR test | {(tst(ms.BP9109_TEST) - ms.P_INIT_TEST_BAR) * BAR_PSI:.0f} | "
          f"{(tst(ms.BP9117_TEST) - ms.P_INIT_TEST_BAR) * BAR_PSI:.0f} | {tst(ms.BP8302_TEST_DROP) * BAR_PSI:.0f} "
          "| -131 | 0.035 | | | 415 |")
    for tag, nt, nz in RUNS:
        r = load(tag, nt, nz)
        if r is None:
            continue
        t = r["t"]
        dp = avg5(t, r["dp_noz90"] / PSI)
        d = r["disp_120"] * IN
        print(f"| {LABEL[tag]}, {nt} x {nz} | {mean(t, r['p_dc_noz'] / PSI) - P0:.0f} | "
              f"{mean(t, r['p_dc_opp'] / PSI) - P0:.0f} | {mean(t, r['p_in_noz'] / PSI) - P0:.0f} | "
              f"{dp[t < 0.02].min():.0f} | {d[t < 0.03].max():.3f} | {np.abs(r['V_support']).max() * 0.224809:.2e} | "
              f"{np.abs(r['M_support']).max() * 8.85075:.2e} | {np.trapezoid(r['m_nozzle'], t) * 2.20462:.0f} |")
    print()
    print("| Probe (no lines), mean 10-20 ms | 16 x 17 | 24 x 25 | 32 x 33 |")
    print("|---|---|---|---|")
    rr = [load("base", a, b) for a, b in ((16, 17), (24, 25), (32, 33))]
    if all(r is not None for r in rr):
        for key, lab in (("p_dc_noz", "nozzle node, change from initial [psi]"),
                         ("p_dc_nbr", "4 neighbours [psi]"), ("p_dc_3x3", "3 x 3 patch [psi]"),
                         ("q_gap", "dynamic pressure of the gap flow at the node [psi]")):
            off = 0.0 if key == "q_gap" else P0
            print(f"| {lab} | " + " | ".join(f"{mean(r['t'], r[key] / PSI) - off:.0f}" for r in rr) + " |")
        for t0, t1 in ((0.0, 0.005),):
            print(f"| node minus 4 neighbours, minimum in 0-5 ms [psi] | "
                  + " | ".join(f"{((r['p_dc_noz'] - r['p_dc_nbr']) / PSI)[r['t'] < t1].min():.0f}" for r in rr) + " |")


def plot():
    P0 = m.P0 / PSI
    fig, axs = plt.subplots(2, 3, figsize=(16, 8.5))
    ax = axs.ravel()
    sty = [("base", 24, 25, "#999999", "--"), ("lines", 16, 17, "#9ecae1", "-"), ("lines", 24, 25, "#3182bd", "-"),
           ("lines", 32, 33, "#08519c", "-"), ("area", 24, 25, "#e6550d", "-")]
    for tag, nt, nz, col, ls in sty:
        r = load(tag, nt, nz)
        if r is None:
            continue
        t = r["t"] * 1e3
        lab = f"{LABEL[tag]}, {nt} x {nz}"
        ax[0].plot(t, avg5(r["t"], r["p_dc_noz"] / PSI) - P0, ls, color=col, lw=1.2, label=lab)
        ax[1].plot(t, avg5(r["t"], r["p_dc_opp"] / PSI) - P0, ls, color=col, lw=1.2, label=lab)
        ax[2].plot(t, r["p_in_noz"] / PSI - P0, ls, color=col, lw=1.2, label=lab)
        ax[3].plot(t, avg5(r["t"], r["dp_noz90"] / PSI), ls, color=col, lw=1.2, label=lab)
        ax[4].plot(t, r["disp_120"] * IN, ls, color=col, lw=1.2, label=lab)
        ax[5].plot(t, r["p_up"] / PSI - P0, ls, color=col, lw=1.2, label=lab)
    for a, arr, lab in ((ax[0], ms.BP9109_TEST, "HDR test BP9109"), (ax[1], ms.BP9117_TEST, "HDR test BP9117"),
                        (ax[5], ms.BP8301_TEST, "HDR test BP8301")):
        a.plot(arr[:, 0] * 1e3, (arr[:, 1] - arr[0, 1]) * BAR_PSI, "k-", lw=2, label=lab)
    ax[2].plot(ms.BP8302_TEST_DROP[:, 0] * 1e3, ms.BP8302_TEST_DROP[:, 1] * BAR_PSI, "k-", lw=2, label="HDR test BP8302")
    ax[3].plot(ms.KP0009_TEST[:, 0] * 1e3, ms.KP0009_TEST[:, 1] * BAR_PSI, "k-", lw=2, label="HDR test KP0009")
    tm = ms.KP0009_MULTIFLEX_POST
    ax[3].plot(tm[:, 0] * 1e3, tm[:, 1] * BAR_PSI, "-", color="#2ca25f", lw=1.5, label="MULTIFLEX post-test")
    ax[4].plot(ms.KSI010_TEST[:, 0] * 1e3, ms.KSI010_TEST[:, 1] / 25.4, "k-", lw=2, label="HDR test KSI010")
    titles = ["Downcomer at the nozzle, 90° (BP9109), 5 ms avg", "Downcomer opposite, 270° (BP9117), 5 ms avg",
              "Barrel interior at nozzle elevation (BP8302)", "Barrel Δp at the nozzle (KP0009), 5 ms avg",
              "Barrel displacement, 120° (KSI010)", "Upper plenum (BP8301)"]
    ylab = ["pressure change from initial [psi]"] * 3 + ["Δp [psi]", "radial displacement [in]",
                                                        "pressure change from initial [psi]"]
    for a, ti, yl in zip(ax, titles, ylab):
        a.set(title=ti, xlabel="time [ms]", ylabel=yl, xlim=(-2, 100))
        a.grid(alpha=0.3)
        a.legend(fontsize=6.5)
    fig.suptitle("HDR V31.1: attached lines (A7.20, assumed dimensions) vs no lines", fontsize=10)
    fig.tight_layout()
    fig.savefig(HERE / "hdr_lines_vs_test.png", dpi=150)

    fig, ax = plt.subplots(1, 2, figsize=(12, 4.6))
    r = load("base", 24, 25)
    if r is not None:
        t = r["t"] * 1e3
        for key, col, lab in (("p_dc_noz", "#08519c", "nozzle node"), ("p_dc_nbr", "#3182bd", "4 neighbours"),
                              ("p_dc_3x3", "#9ecae1", "3 x 3 patch")):
            ax[0].plot(t, r[key] / PSI - P0, color=col, lw=1.1, label=lab)
        ax[0].plot(t, (r["p_dc_noz"] + r["q_gap"]) / PSI - P0, color="#e6550d", lw=1.1,
                   label="nozzle node + dynamic pressure of the gap flow")
        a = ms.BP9109_TEST
        ax[0].plot(a[:, 0] * 1e3, (a[:, 1] - a[0, 1]) * BAR_PSI, "k-", lw=2, label="HDR test BP9109")
        ax[1].plot(t, r["q_gap"] / PSI, color="#e6550d", lw=1.1, label="dynamic pressure of the gap flow, 24 x 25")
    for (nt, nz), col in (((16, 17), "#fdd0a2"), ((32, 33), "#a63603")):
        rr = load("base", nt, nz)
        if rr is not None:
            ax[1].plot(rr["t"] * 1e3, rr["q_gap"] / PSI, color=col, lw=1.1, label=f"{nt} x {nz}")
    ax[0].set(title="Probe location at the nozzle mouth, 24 x 25, no lines", xlabel="time [ms]",
              ylabel="pressure change from initial [psi]", xlim=(-1, 40))
    ax[1].set(title="Dynamic pressure ½ρu² in the gap legs at the nozzle node", xlabel="time [ms]",
              ylabel="[psi]", xlim=(-1, 100))
    for a in ax:
        a.grid(alpha=0.3)
        a.legend(fontsize=7)
    fig.tight_layout()
    fig.savefig(HERE / "hdr_probe_check.png", dpi=150)
    fig, axs = plt.subplots(2, 2, figsize=(12, 8.5))
    ax = axs.ravel()
    for tag, nt, nz, col, ls in (("base", 24, 25, "#999999", "--"), ("full", 16, 17, "#9ecae1", "-"),
                                 ("full", 24, 25, "#3182bd", "-"), ("full", 32, 33, "#08519c", "-")):
        r = load(tag, nt, nz)
        if r is None:
            continue
        t = r["t"] * 1e3
        lab = ("half-area lattice (default)" if tag == "base" else "full-area lattice") + f", {nt} x {nz}"
        ax[0].plot(t, avg5(r["t"], r["p_dc_noz"] / PSI) - P0, ls, color=col, lw=1.2, label=lab)
        ax[1].plot(t, avg5(r["t"], r["p_dc_opp"] / PSI) - P0, ls, color=col, lw=1.2, label=lab)
        ax[2].plot(t, avg5(r["t"], r["dp_noz90"] / PSI), ls, color=col, lw=1.2, label=lab)
        ax[3].plot(t, r["disp_120"] * IN, ls, color=col, lw=1.2, label=lab)
    for a, arr, lab in ((ax[0], ms.BP9109_TEST, "HDR test BP9109"), (ax[1], ms.BP9117_TEST, "HDR test BP9117")):
        a.plot(arr[:, 0] * 1e3, (arr[:, 1] - arr[0, 1]) * BAR_PSI, "k-", lw=2, label=lab)
    ax[2].plot(ms.KP0009_TEST[:, 0] * 1e3, ms.KP0009_TEST[:, 1] * BAR_PSI, "k-", lw=2, label="HDR test KP0009")
    ax[2].plot(tm[:, 0] * 1e3, tm[:, 1] * BAR_PSI, "-", color="#2ca25f", lw=1.5, label="MULTIFLEX post-test")
    ax[3].plot(ms.KSI010_TEST[:, 0] * 1e3, ms.KSI010_TEST[:, 1] / 25.4, "k-", lw=2, label="HDR test KSI010")
    for a, ti, yl in zip(ax, (titles[0], titles[1], titles[3], titles[4]), (ylab[0], ylab[1], ylab[3], ylab[4])):
        a.set(title=ti, xlabel="time [ms]", ylabel=yl, xlim=(-2, 100))
        a.grid(alpha=0.3)
        a.legend(fontsize=7)
    fig.suptitle("HDR V31.1: full-area lattice (areas='full', trial) vs the default half-area lattice", fontsize=10)
    fig.tight_layout()
    fig.savefig(HERE / "hdr_full_area_vs_test.png", dpi=150)
    tables()


if __name__ == "__main__":
    run() if (len(sys.argv) > 1 and sys.argv[1] == "run") else plot()
