"""V6.2 Fritz-Kiss benchmark: writes results.md and fritz_kiss.png (US units).

    python benchmarks/fritz_kiss/run_benchmark.py      (about 5 minutes)
"""
import importlib.util
import pathlib

import numpy as np

from locafsi.post import IN, LBM

HERE = pathlib.Path(__file__).parent
_spec = importlib.util.spec_from_file_location("fritz_kiss_model", HERE / "model.py")
m = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(m)


def zc_freq(t, x):
    r = x - x.mean()
    i = np.nonzero(np.sign(r[:-1]) != np.sign(r[1:]))[0]
    tz = t[i] - r[i] * (t[i + 1] - t[i]) / (r[i + 1] - r[i])
    return 0.5 / np.mean(np.diff(tz[1:]))


def main():
    mh_ref, f_ref = m.thin_gap_reference()
    lines = ["# V6.2 Fritz-Kiss cylinder in a narrow annulus (Takeuchi 1979, Sec. IV)", "",
             f"Annulus: cylinder diameter {2 * m.R1 / IN:.3f} in, cover diameter {2 * m.R2 / IN:.3f} in, "
             f"gap {m.GAP / IN:.4f} in, height {m.H / IN:.3f} in. Full model: mass {m.M_FULL / LBM:.2f} lbm, "
             f"stiffness {m.K_FULL / 4.4482216152605 * 0.0254:.0f} lbf/in, {np.sqrt(m.K_FULL / m.M_FULL) / 2 / np.pi:.2f} Hz in air.",
             "", "| Source | In-water frequency [Hz] | Hydrodynamic mass [lbm] |", "|---|---|---|",
             f"| Thin-gap theory (reference, same assumptions) | {f_ref:.3f} | {mh_ref / LBM:.2f} |",
             f"| Fritz-Kiss test | {m.F_WATER_TEST} | |",
             f"| MULTIFLEX (Takeuchi 1979, 12 x 2 legs + plenum) | {m.F_WATER_MULTIFLEX} | |", "",
             "## Lattice convergence (incompressible limit of the network, sparse solve)", "",
             "| Legs around x up | dx [in] | dy [in] | f, isotropic areas [Hz] | error | f, equal areas (paper rule 1) [Hz] |",
             "|---|---|---|---|---|---|"]
    for nt, ny in ((12, 2), (12, 4), (24, 8), (48, 16), (96, 32), (192, 64), (384, 128)):
        f_iso = m.lattice_hydrodynamic_mass(nt, ny)[1]
        f_tk = m.lattice_hydrodynamic_mass(nt, ny, areas="takeuchi")[1]
        lines.append(f"| {nt} x {ny} | {2 * np.pi * m.RM / nt / IN:.3f} | {m.H / ny / IN:.3f} | {f_iso:.3f} | "
                     f"{100 * (f_iso / f_ref - 1):+.2f}% | {f_tk:.3f} |")
    lines += ["", "## MOC time integration (coupled network + structure) vs the same lattice", "",
              "| Mesh | MOC [Hz] | Lattice [Hz] | Difference |", "|---|---|---|---|"]
    hist = {}
    for nt, ny in ((12, 4), (24, 8)):
        t, x = m.simulate(nt, ny, t_end=0.3)
        f_moc = zc_freq(t, x)
        f_lat = m.lattice_hydrodynamic_mass(nt, ny)[1]
        lines.append(f"| {nt} x {ny} | {f_moc:.3f} | {f_lat:.3f} | {100 * (f_moc / f_lat - 1):+.3f}% |")
        hist[f"{nt} x {ny}, rules 1-3"] = (t, x)
    t, x = m.simulate(12, 4, t_end=0.3, rule3=False)
    hist["12 x 4, without rule 3"] = (t, x)
    lines.append(f"| 12 x 4 without rule 3 | {zc_freq(t, x):.3f} | {m.lattice_hydrodynamic_mass(12, 4, rule3=False)[1]:.3f} | |")
    (HERE / "results.md").write_text("\n".join(lines) + "\n")
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        fig, ax = plt.subplots(figsize=(8, 4), constrained_layout=True)
        for label, (t, x) in hist.items():
            ax.plot(t, x / IN * 1e3, label=label)
        ax.set_xlabel("time [s]")
        ax.set_ylabel("cylinder displacement [10^-3 in]")
        ax.legend()
        ax.grid(alpha=0.3)
        fig.savefig(HERE / "fritz_kiss.png", dpi=120)
    except ImportError:
        pass
    print("\n".join(lines))


if __name__ == "__main__":
    main()
