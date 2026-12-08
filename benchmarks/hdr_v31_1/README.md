# HDR V31.1 blowdown, beam-only core barrel (Stage 7)

Pre-test style model of HDR test V31.1 (cold-leg break into the downcomer of the HDR vessel),
following Takeuchi, Nucl. Eng. Des. 70 (1982) 357 and Wolf, Nucl. Eng. Des. 70 (1982) 269.
The full input deck is not published, so the geometry is rebuilt from the paper text and figures.
Every value that is not in the papers is listed as an assumption A7.1 to A7.9 in `model.py`.
Measured curves are read by eye from the scanned figures 8 to 10 (`measured.py`), so treat
them as accurate to roughly 10%.

Run: `python benchmarks/hdr_v31_1/run_benchmark.py` (about 10 min; writes `results.md` and `hdr_v31_1.png`).

## Model

* Downcomer: periodic 2D sheet lattice (`network2d`), n_theta x n_z = 16 x 17 and 24 x 25, HEM eos legs.
* Break nozzle: 0.2 m bore, 1.369 m long, HEM critical flow, opening in 1 ms.
* Lower plenum: radial legs to a central joint. Core plus upper plenum: one vertical leg.
* Barrel: Timoshenko cantilever beam with interior water mass, 13 500 kg bottom ring,
  7 modes integrated exactly (zoh). In-air frequencies 13.2 / 64.2 / 138.4 Hz against Takeuchi's
  13.36 / 63.69 / 137.4 Hz.

## Results (US units)

See `results.md` for the full table and `hdr_v31_1.png` for the time histories.

| Quantity | 16 x 17 | 24 x 25 | Test | MULTIFLEX |
|---|---|---|---|---|
| First drop at top, 90 deg | 2.0 ms | 1.9 ms | ~3 ms | |
| Min p at top 90 deg, 0-20 ms | 1140 psia | 1157 psia | 1349 psia | 1291 psia |
| Min dp at nozzle, 0-20 ms | -651 psi | -579 psi | -131 psi | -290 psi |
| Max barrel displacement, 120 deg | 0.029 in | 0.032 in | 0.035 in | 0.039 in |
| Max support shear | 5.2e5 lbf | 4.9e5 lbf | | |
| Max support moment | 2.5e7 in-lbf | 2.6e7 in-lbf | | |

Rigid barrel (16 x 17): shear 2.06e6 lbf, moment 3.4e8 in-lbf.

## Findings

1. Wave timing and the ~30 Hz later oscillation agree with the test. Barrel displacement
   is within 10-20% of the test peak, but the first peak is earlier and lower (about 0.02 in at 17 ms)
   and the maximum comes from a second peak near 45 ms.
2. The early depressurization and the nozzle-region dp are overpredicted (dp by 2-5x the test,
   2x MULTIFLEX). Two causes:
   * Beam-only: the barrel is rigid for every circumferential shape except n = 1, so the
     local shell breathing near the nozzle, which relieves the pressure in the test, is missing.
   * The nozzle joins the lattice at one node, which is mesh-singular: the local dp depends on the
     mesh (-651 to -579 psi) and does not converge.
3. FSI matters a lot for loads: the flexible barrel carries about 4x less support shear and
   13x less moment than a rigid one.
4. Takeuchi's 8 x 7 mesh is unstable with explicit (weak) coupling in this solver, even with 7 modes.
   16 x 17 and finer are stable. A penetration-factor check gives 0.239 vs Takeuchi's 0.2905,
   which reflects the different mesh and the assumed geometry.

## Next step

A beam + shell barrel model (shell modes n >= 2 using Takeuchi's projector method) is the
expected fix for finding 2, and it is checked against Takeuchi's table 2 shell frequencies.
