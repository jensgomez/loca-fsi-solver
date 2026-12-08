"""Edwards-type pipe blowdown with the Stage 5 MOC leg (HEM water, full-area break).

Geometry and initial state follow the classic Edwards & O'Brien (1970) pipe:
L = 4.096 m, D = 73.2 mm, 7 MPa, 502 K, instant full-area break at the right
end.  No experimental data are in this repository; the checks are against
HEM theory (plateau at p_sat(T0), front at the subcooled sound speed) and
mass balance.  Writes results.md, results.csv and edwards_pressure.png here.

    python benchmarks/edwards_pipe/run_benchmark.py
"""
import pathlib

import numpy as np

from locafsi.eos import HEMWater, IF97Water
from locafsi.moc import BlowdownPipe, Break

HERE = pathlib.Path(__file__).parent
L, D, P0, T0 = 4.096, 0.0732, 7.0e6, 502.0
A = np.pi * D**2 / 4
T_END = 0.5


def run(n, friction=0.02):
    eos = HEMWater()
    _, c0, h0 = IF97Water().liquid_pT(P0, T0)
    pipe = BlowdownPipe(L, n, A, eos, P0, h0, friction=friction, right=Break(A))
    m0 = pipe.mass()
    t, rec = pipe.run(T_END, record=lambda s: (s.p[0], s.p[n // 2], s.break_mass_out))
    return pipe, m0, t, np.array(rec), c0


def main():
    rows, curves = [], {}
    p_sat = float(HEMWater().p_sat_of_T(T0))
    for n in (50, 100, 200, 400):
        pipe, m0, t, rec, c0 = run(n)
        loss = m0 - pipe.mass()
        plateau = np.median(rec[(t > 0.03) & (t < 0.1), 0])
        rows.append((n, m0, loss, pipe.break_mass_out, (pipe.break_mass_out - loss) / m0, plateau / 1e6))
        curves[n] = (t, rec)
    with open(HERE / "results.csv", "w") as f:
        f.write("cells,m0_kg,mass_loss_kg,break_out_kg,rel_error,plateau_MPa\n")
        for r in rows:
            f.write(",".join(f"{v:.6g}" for v in r) + "\n")
    with open(HERE / "results.md", "w") as f:
        f.write(f"# Edwards-type pipe, MOC + HEM, t = 0..{T_END} s\n\n")
        f.write(f"HEM p_sat(T0 = {T0} K) = {p_sat / 1e6:.3f} MPa\n\n")
        f.write("| cells | initial mass [kg] | pipe mass loss [kg] | break outflow [kg] | (out - loss)/m0 | closed-end plateau [MPa] |\n")
        f.write("|---|---|---|---|---|---|\n")
        for r in rows:
            f.write(f"| {r[0]} | {r[1]:.3f} | {r[2]:.3f} | {r[3]:.3f} | {r[4]:+.3f} | {r[5]:.3f} |\n")
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        fig, ax = plt.subplots(figsize=(7, 4))
        for n, (t, rec) in curves.items():
            ax.plot(t, rec[:, 0] / 1e6, label=f"closed end, {n} cells")
        ax.axhline(p_sat / 1e6, color="k", ls=":", label="HEM p_sat(T0)")
        ax.set_xlabel("time [s]"); ax.set_ylabel("pressure [MPa]"); ax.legend(); ax.grid(alpha=0.3)
        fig.tight_layout(); fig.savefig(HERE / "edwards_pressure.png", dpi=120)
    except ImportError:
        pass
    print((HERE / "results.md").read_text())


if __name__ == "__main__":
    main()
