"""Run the HDR V31.1 beam-only comparison and write results.md / hdr_v31_1.png (US units).

    python benchmarks/hdr_v31_1/run_benchmark.py        (about 10 minutes)
"""
import importlib.util
import pathlib

import numpy as np

from locafsi.post import IN, LBF, PSI

HERE = pathlib.Path(__file__).parent


def _load(name):
    spec = importlib.util.spec_from_file_location(f"hdr_{name}", HERE / f"{name}.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


m, meas = _load("model"), _load("measured")
BAR = 1e5
MESHES = {"16 x 17": (16, 17), "24 x 25": (24, 25)}


def summary(r):
    t = r["t"]
    early = t <= 0.02
    arr = t[np.argmax(r["p_top90"] < 109e5)]
    return dict(arrival_ms=arr * 1e3,
                p_top_min_psia=r["p_top90"][early].min() / PSI,
                dp_min_psi=r["dp_noz90"][early].min() / PSI,
                dp_max_psi=r["dp_noz90"].max() / PSI,
                disp_max_in=r["disp_120"].max() / IN,
                V_max_lbf=np.max(np.abs(r["V_support"])) / LBF,
                M_max_inlbf=np.max(np.abs(r["M_support"])) / (LBF * IN),
                break_out_lbm=r["break_out"] / 0.45359237)


def main():
    runs = {label: m.simulate(t_end=0.1, n_theta=a, n_z=b) for label, (a, b) in MESHES.items()}
    runs["16 x 17, rigid barrel"] = m.simulate(t_end=0.1, n_theta=16, n_z=17, rigid=True)
    f_air = m.inair_frequencies(17)[:3]
    tm = meas.BP9102_TEST
    lines = ["# HDR V31.1 blowdown, beam-only core barrel (Stage 7)", "",
             "Pre-test style comparison; see model.py for the assumptions A7.1-A7.9. "
             "Measured values are read by eye from the scanned figures (measured.py).", "",
             "## Barrel in-air frequencies", "",
             "| Mode | This model [Hz] | Takeuchi table 2, beam model [Hz] |", "|---|---|---|"]
    for k, (a, b) in enumerate(zip(f_air, (13.36, 63.69, 137.4))):
        lines.append(f"| {k + 1} | {a:.2f} | {b} |")
    lines += ["", "## Key values (0-100 ms)", "",
              "| Case | first drop at top 90 deg [ms] | min p top 90 deg, 0-20 ms [psia] | "
              "min dp at nozzle, 0-20 ms [psi] | max dp [psi] | max barrel displacement 120 deg [in] | "
              "max support shear [lbf] | max support moment [in-lbf] |", "|---|---|---|---|---|---|---|---|"]
    test_row = ("| HDR test (read from fig. 8-10) | ~3 | "
                f"{tm[(tm[:, 0] >= 0) & (tm[:, 0] <= 0.02), 1].min() * BAR / PSI:.0f} | "
                f"{meas.KP0009_TEST[:, 1].min() * BAR / PSI:.0f} | {meas.KP0009_TEST[:, 1].max() * BAR / PSI:.0f} | "
                f"{meas.KSI010_TEST[:, 1].max() * 1e-3 / IN:.3f} | | |")
    mf_row = (f"| MULTIFLEX pre-test (Takeuchi) | | {meas.BP9102_MULTIFLEX_MIN_BAR * BAR / PSI:.0f} | "
              f"{meas.KP0009_MULTIFLEX_MIN_BAR * BAR / PSI:.0f} | | {meas.KSI010_MULTIFLEX_MAX_MM * 1e-3 / IN:.3f} | | |")
    lines += [test_row, mf_row]
    for label, r in runs.items():
        s = summary(r)
        lines.append(f"| {label} | {s['arrival_ms']:.1f} | {s['p_top_min_psia']:.0f} | {s['dp_min_psi']:.0f} | "
                     f"{s['dp_max_psi']:.0f} | {s['disp_max_in']:.4f} | {s['V_max_lbf']:.3g} | {s['M_max_inlbf']:.3g} |")
    (HERE / "results.md").write_text("\n".join(lines) + "\n")
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        fig, ax = plt.subplots(3, 1, figsize=(8, 10), sharex=True, constrained_layout=True)
        ax[0].plot(meas.BP9102_TEST[:, 0] * 1e3, meas.BP9102_TEST[:, 1] * BAR / PSI, "k--", label="HDR test")
        ax[1].plot(meas.KP0009_TEST[:, 0] * 1e3, meas.KP0009_TEST[:, 1] * BAR / PSI, "k--", label="HDR test")
        ax[2].plot(meas.KSI010_TEST[:, 0] * 1e3, meas.KSI010_TEST[:, 1] * 1e-3 / IN, "k--", label="HDR test")
        for label, r in runs.items():
            ax[0].plot(r["t"] * 1e3, r["p_top90"] / PSI, lw=1, label=label)
            ax[1].plot(r["t"] * 1e3, r["dp_noz90"] / PSI, lw=1, label=label)
            ax[2].plot(r["t"] * 1e3, r["disp_120"] / IN, lw=1, label=label)
        ax[0].set_ylabel("BP9102 pressure,\n90 deg top downcomer [psia]")
        ax[1].set_ylabel("KP0009 barrel dp,\n90 deg nozzle level [psi]")
        ax[2].set_ylabel("KSI010 barrel displacement,\n120 deg [in]")
        ax[2].set_xlabel("time [ms]")
        for a in ax:
            a.grid(alpha=0.3)
        ax[0].legend(fontsize=7)
        fig.savefig(HERE / "hdr_v31_1.png", dpi=120)
    except ImportError:
        pass
    print("\n".join(lines))


if __name__ == "__main__":
    main()
