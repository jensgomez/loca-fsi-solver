"""Build the HEM water property table used by locafsi.eos.HEMWater.

    python scripts/build_hem_table.py

Writes src/locafsi/data/hem_table.npz (IAPWS-IF97 via the iapws package):
  - saturation curves vs pressure (T, v_f, v_g, h_f, h_g, s_f, s_g)
  - subcooled liquid rho(p, h) and c(p, h) on a (log p, h) grid
"""
import pathlib
import time

import numpy as np
from iapws import IAPWS97

OUT = pathlib.Path(__file__).resolve().parents[1] / "src" / "locafsi" / "data" / "hem_table.npz"

P_MIN, P_MAX = 0.02, 21.0           # MPa
NP_SAT, NP_LIQ, NH_LIQ = 800, 90, 240
H_MIN, H_MAX = 100.0, 1900.0        # kJ/kg


def main():
    t0 = time.time()
    p_sat = np.geomspace(P_MIN, P_MAX, NP_SAT)
    sat = np.zeros((NP_SAT, 7))
    for i, p in enumerate(p_sat):
        f, g = IAPWS97(P=p, x=0.0), IAPWS97(P=p, x=1.0)
        sat[i] = [f.T, 1 / f.rho, 1 / g.rho, f.h, g.h, f.s, g.s]
    p_liq = np.geomspace(P_MIN, P_MAX, NP_LIQ)
    h_liq = np.linspace(H_MIN, H_MAX, NH_LIQ)
    rho = np.zeros((NP_LIQ, NH_LIQ))
    c = np.zeros((NP_LIQ, NH_LIQ))
    for i, p in enumerate(p_liq):
        f = IAPWS97(P=p, x=0.0)
        for j, h in enumerate(h_liq):
            if h < f.h:
                s = IAPWS97(P=p, h=h)
                rho[i, j], c[i, j] = s.rho, s.w
            else:                       # above saturation: hold saturated-liquid values
                rho[i, j], c[i, j] = f.rho, f.w
    np.savez_compressed(OUT, p_sat=p_sat * 1e6, sat_T=sat[:, 0], sat_vf=sat[:, 1], sat_vg=sat[:, 2],
                        sat_hf=sat[:, 3] * 1e3, sat_hg=sat[:, 4] * 1e3, sat_sf=sat[:, 5] * 1e3,
                        sat_sg=sat[:, 6] * 1e3, p_liq=p_liq * 1e6, h_liq=h_liq * 1e3,
                        liq_rho=rho, liq_c=c)
    print(f"wrote {OUT} in {time.time() - t0:.0f} s")


if __name__ == "__main__":
    main()
