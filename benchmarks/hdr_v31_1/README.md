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

5. Mesh and time-step study (single-node nozzle, flexible barrel, 0-100 ms; `dt` = lattice spacing / (sqrt 2 c)):

   | Mesh, time step | min dp nozzle [psi] | min p top [psia] | max disp 120 deg [in] | max support shear [lbf] |
   |---|---|---|---|---|
   | 16 x 17, dt | -651 | 1140 | 0.0287 | 5.22e5 |
   | 16 x 17, dt/2 | -605 | 1109 | 0.0294 | 5.12e5 |
   | 16 x 17, dt/4 | downcomer flashes (721 psia), run diverges | | | |
   | 24 x 25, dt | -579 | 1157 | 0.0317 | 4.85e5 |
   | 32 x 33, dt | -547 | 1175 | 0.0298 | 4.63e5 |

   The spatial study converges (nozzle dp steps of 72 then 32 psi, roughly -520 psi extrapolated, still
   about 4x the test). The nozzle has only 4 to 8 cells at these time steps. With a finer time step
   (about 16 nozzle cells) the HEM flashing front in the nozzle reaches the downcomer, the lattice near
   the nozzle drops to saturation (about 720 psia at 268 C) and the run diverges.

6. Spread nozzle connection (`patch=0.6`, `network.Distributor`): on 16 x 17, 24 x 25 and 32 x 33 the
   same downcomer flashing happens at about 8 ms and the runs diverge at 22 to 26 ms. The distributor itself
   is verified (`tests/test_v7_distributor.py`: identical to a normal junction for a symmetric tee, also
   with a flashing break). So the HDR model is sensitive to how the nozzle inlet is resolved: once two-phase
   fluid reaches the downcomer lattice, the fixed-step explicit coupling breaks down. In the test the
   downcomer stays subcooled (1349 psia minimum at the top), so this is a model limit (instant HEM
   flashing, no nonequilibrium delay) rather than physics.

7. Flashing robustness (follow-up to 5-6). Diagnosis: the barrel response does not depend on the time step;
   with a finer nozzle (dt/4, 17 cells) the HEM two-phase plug in the nozzle persists, the downcomer near the
   nozzle reaches saturation at 10.9 ms, and the flashed lattice then runs away (velocities of 200+ m/s,
   supersonic for the mixture, which the acoustic joint model cannot handle). Two fixes were tried and dropped:
   * Delayed flashing (Alamgir-Lienhard pressure undershoot, about 12 bar here): made every run worse,
     because flashing inception at fixed enthalpy is a density jump (about 780 to 270 kg/m^3) that the
     non-conservative p-u-h MOC turns into a mass and velocity shock.
   * A pressure floor at the table minimum: runs finish, but the results after flashing are wrong
     (0.17 in displacement, 2.1e6 lbf shear).
   What is in the code now: `Network(flash_guard=("dc",))` raises `FlashingWarning` and records
   `net.flash_time` when two-phase fluid reaches a guarded leg. The HDR model guards the downcomer.
   The reported runs (16 x 17, 24 x 25, 32 x 33 at the default time step) never flash; the dt/4 run flashes
   at 10.9 ms and the spread-nozzle runs at about 8 ms.

   A real fix needs a nonequilibrium (relaxation) model with a transported vapour fraction, so that density
   changes continuously during flashing, plus a joint model for choked two-phase flow.

8. Nozzle losses (option 1, assumption A7.12): inlet loss K = 0.5 at the downcomer/nozzle joint plus Darcy
   friction f = 0.015 in the nozzle (now the default, see finding 9).
   Plot: `hdr_nozzle_losses.png`.

   | Case | flashing | min dp nozzle [psi] | min p top [psia] | max disp [in] | max shear [lbf] | max moment [in-lbf] |
   |---|---|---|---|---|---|---|
   | 16 x 17, dt | none | -644 | 1150 | 0.0257 | 4.81e5 | 2.20e7 |
   | 16 x 17, dt/2 | none | -487 | 1201 | 0.0253 | 4.18e5 | 2.17e7 |
   | 16 x 17, dt/4 | none | -732 | 996 | 0.0369 | 6.66e5 | 3.22e7 |
   | 24 x 25, dt | none | -548 | 1154 | 0.0288 | 4.56e5 | 2.31e7 |
   | 24 x 25, dt/2 | none | -498 | 1160 | 0.0269 | 3.97e5 | 2.34e7 |
   | 32 x 33, dt | none | -546 | 1218 | 0.0268 | 4.25e5 | 2.24e7 |
   | 16 x 17, dt/4, friction only | 10.9 ms, diverges | | | | | |
   | 16 x 17, spread nozzle, friction only | diverges | | | | | |

   The inlet loss is what matters: with it the dt/4 run no longer flashes; friction alone does not help.
   The mesh results agree closely, and the minimum dp is set by early spikes (the smoother envelope is
   about -400 to -450 psi). The dt/4 run is still an outlier: noisy in 5-25 ms while the nozzle is
   two-phase, then larger amplitudes (0.037 in, 6.7e5 lbf). Break mass in 100 ms is about 410 lbm in all cases.

9. Baseline update and damping (Jerald, items 1-2). Nozzle losses are now the default. A fixed coarse
   nozzle (Takeuchi's "increased numerical dissipation") was tried with `nozzle_cells` and dropped: a 4-cell
   cap flashes the downcomer on 24 x 25 at 13.4 ms, a 6-cell cap on 32 x 33 at 14.1 ms, while letting the
   time step set the nozzle cells (4, 6 and about 8 cells) is stable on all three meshes. The downcomer near
   the nozzle runs close to saturation, so small changes in the nozzle can tip it over; the flashing guard
   flags any such run. Modal damping of 1% and 2% (`zeta`) changes almost nothing: displacement
   0.029 -> 0.028 -> 0.027 in, dp and support shear unchanged. Comparison: `hdr_baseline_vs_test.png`.

   | Case | min p top 0-20 ms [psia] | min dp [psi] | max dp [psi] | first displacement peak [in] | max disp [in] | max shear [lbf] | max moment [in-lbf] |
   |---|---|---|---|---|---|---|---|
   | HDR test (read from figs) | 1349 | -131 | 94 | 0.035 at 20 ms | 0.035 | | |
   | MULTIFLEX pre-test | 1291 | -290 | | | 0.039 | | |
   | 32 x 33 | 1218 | -546 | 133 | 0.019 at 16 ms | 0.027 | 4.25e5 | 2.24e7 |
   | 24 x 25 | 1154 | -548 | 217 | 0.021 at 16 ms | 0.029 | 4.56e5 | 2.31e7 |
   | 24 x 25, 2% damping | 1154 | -548 | 209 | 0.021 at 16 ms | 0.027 | 4.55e5 | 2.21e7 |

10. Beam + shell barrel (`simulate(..., shell=(0, 2, 3, 4))`, assumption A7.15, `locafsi.shell`). Thin-shell
    (Love) modes per harmonic, clamped top, simply supported bottom, 7 modes per harmonic. In-air n = 2, 3, 4
    lowest modes 48.6, 34.7, 47.3 Hz against Takeuchi's 60.3, 40.9, 47.4 Hz (his Guyan-reduced WECAN model is
    stiffer). Our n = 0 modes (80 Hz ring/axial, then 331, 527 Hz near the 599 Hz ring frequency) do not match his
    201-404 Hz list, which looks like an artefact of his radial-only reduction. Interior water adds rho R / n
    for n >= 2 (n = 2 first mode 28.5 Hz in water). A first version diverged at 22 ms: the n = 0 walls carried the full
    1595 psia on unequal inner and outer areas; the shell walls now see only pressure changes (`p_back = P0`).
    Plot: `hdr_shell_vs_test.png` (dp shown as a 5 ms running average).

    | Case | min p top 0-20 ms [psia] | min dp [psi] | min dp, 5 ms avg [psi] | first disp peak [in] | max disp [in] | max shear [lbf] | max moment [in-lbf] |
    |---|---|---|---|---|---|---|---|
    | HDR test (read from figs) | 1349 | -131 | -131 | 0.035 at 20 ms | 0.035 | | |
    | MULTIFLEX pre-test | 1291 | -290 | | | 0.039 | | |
    | beam only, 32 x 33 | 1218 | -546 | -366 | 0.019 at 16 ms | 0.027 at 46 ms | 4.25e5 | 2.24e7 |
    | beam + shell, 32 x 33 | 1255 | -543 | -342 | 0.026 at 16 ms | 0.032 at 43 ms | 4.25e5 | 2.23e7 |
    | beam + shell, 24 x 25 | 1184 | -548 | -390 | 0.030 at 16 ms | 0.032 at 43 ms | 4.74e5 | 2.37e7 |
    | beam + shell, 16 x 17, no interior water | 1154 | -614 | -326 | 0.025 at 16 ms | 0.027 at 42 ms | 4.93e5 | 2.19e7 |

    The shell modes improve the barrel displacement: the first peak rises from 0.019 to 0.026-0.030 in (test 0.035),
    and the trace now swings negative near 70 ms as in the test. They hardly change the nozzle dp (5 ms average
    -340 to -390 psi, MULTIFLEX -290, test -131) or the support loads (n != 1 modes carry no net shear or moment).

11. Break flow check against Takeuchi's appendix (figs. A.7, A.8; digitized in `measured.py`), beam + shell barrel.
    Plot: `hdr_break_flow_check.png`.
    * Nozzle mass flow (model at mid-nozzle, `m_nozzle`) follows the measured curve closely: 1230/1760/2215/2170/2110
      kg/s at 10/20/40/60/90 ms on 24 x 25 against about 1100/1750/2150/2300/1980 measured. Integrated over
      0-100 ms: 426 lbm (24 x 25), 416 lbm (16 x 17), 415 lbm measured.
    * Break model: `subcooled` gives the same result as `hem` (the break sees two-phase/saturated fluid).
      Cd = 0.8 underpredicts the flow (386 lbm) and does not lower the nozzle dp, so it is not a justified lever.
    * Pressure at the break: the model's pipe-end node stays subcooled (1000-1240 psia) with the whole
      flashing drop in the orifice, while the test and MULTIFLEX show about 650-690 psia near the exit;
      same mass flow, different location of the flashing.
    * Fig. A.2 (post-test MULTIFLEX with vessel motion): KP0009 test about -9 bar (-130 psi) plateau with a brief
      -11 bar (-160 psi) dip; MULTIFLEX post-test about -15 bar (-220 psi). Our 5 ms average is -320 to -390 psi,
      about 1.5-1.8x MULTIFLEX post-test and 2.5-3x the test.

12. Takeuchi-resolution mesh (8 x 7, cells about 3.6 ft around by 3.5 ft high; plot `hdr_8x7_vs_test.png`).
    It does not recover margin. Only the half-time-step runs complete:

    | Case | min p top 0-20 ms [psia] | min dp, 5 ms avg [psi] | max dp [psi] | max disp [in] | max shear [lbf] | max moment [in-lbf] |
    |---|---|---|---|---|---|---|
    | 8 x 7 beam only, dt/2 | 1001 | -522 | 589 | 0.039 | 7.2e5 | 3.5e7 |
    | 8 x 7 beam + shell (3 modes/harmonic), dt/2 | 991 | -479 | 518 | 0.042 | 7.2e5 | 3.2e7 |
    | 24 x 25 beam + shell | 1184 | -390 | 211 | 0.032 | 4.7e5 | 2.4e7 |

    At the default time step the beam-only run diverges at 38 ms and the beam + shell run at 4 ms (explicit
    coupling with large cells and time steps, as found in finding 4). At dt/4 the nozzle gets about 8 cells
    and the downcomer flashes within 3 ms. The coarse mesh gives a deeper nozzle dp and larger swings, so
    MULTIFLEX's lower dp does not come from coarse cells smearing the nozzle sink.

13. Revised inputs from the other 1982 HDR code papers (assumptions A7.16 to A7.18; references K77-HDR, R82-KFIX,
    L82-FLUX, C82-STW, A83-BW). Break pipe 1.506 m to the rupture disc (FLUX, K-FIX), disc opening 1.2 ms (K-FIX),
    graded initial temperatures (A83-BW table 1), pipe friction 0.021 (K-FIX: cast-iron roughness), vessel hoop
    flexibility as a 24% lower downcomer sound speed (FLUX uses 23%), and the nozzle cell count set from a target
    Courant number of 0.9. Plot: `hdr_revised_vs_test.png` (`plot_revised.py`).
    * The longer pipe alone made the 24 x 25 run flash the downcomer at 4.7 ms: it put the nozzle at Courant 0.995,
      i.e. with almost no interpolation dissipation. Takeuchi's 1.369 m gave Courant 0.94. With the Courant target
      the cell counts are the same as before (4, 6, 8) and no run flashes. The HEM nozzle relies on this numerical
      dissipation, as FLUX notes for MULTIFLEX.
    * Vessel flexibility alone lowers the nozzle dp minimum from -547 to -460 psi (24 x 25).

    | Case (beam + shell) | min p top 0-20 ms [psia] | min dp, 5 ms avg [psi] | first disp peak [in] | max disp [in] | max shear [lbf] | max moment [in-lbf] | break mass 0-100 ms [lbm] |
    |---|---|---|---|---|---|---|---|
    | HDR test | 1349 | -131 | 0.035 at 20 ms | 0.035 | | | 415 |
    | MULTIFLEX pre-test / post-test | 1291 | -290 / about -220 | | 0.039 | | | |
    | previous inputs, 24 x 25 | 1184 | -388 | 0.030 at 16 ms | 0.032 | 4.7e5 | 2.4e7 | 426 |
    | revised, 16 x 17 | 1285 | -334 | 0.029 at 17 ms | 0.030 | 5.1e5 | 2.8e7 | 419 |
    | revised, 24 x 25 | 1358 | -262 | 0.023 at 16 ms | 0.028 | 3.8e5 | 2.2e7 | 398 |
    | revised, 32 x 33 | 1270 | -357 | 0.028 at 18 ms | 0.028 | 4.9e5 | 2.8e7 | 413 |
    | revised, rigid barrel, 24 x 25 | 1310 | -294 | | | 1.1e6 | 1.3e8 | 397 |

    The top-of-downcomer pressure now matches the test (1270-1358 vs 1349 psia; before 1184). The nozzle dp drops
    to -262..-357 psi, at or a little above MULTIFLEX pre-test (-290), still 2-2.7x the test. Our rigid barrel gives
    -294 psi against about -175 psi (-12 bar) for FLUX and B&W CRAFT2 rigid barrels, and our flexible barrel relieves
    the dp much less than FLUX's (elastic about -8 bar): FLUX keeps shell harmonics up to n = 16 and K-FIX needed
    6 deg zoning, so the missing local (high-n) barrel compliance at the nozzle is the next candidate.

14. Higher shell harmonics (Jerald: n = 16, then n = 24; `plot_harmonics.py`, plot `hdr_harmonics_vs_test.png`).
    Revised inputs, beam + shell n = 0, 2..n_max, 0-60 ms, lattice with 4 nodes per circumferential wave.
    In water the lowest n = 16 mode is 652 Hz and the lowest n = 24 mode 1577 Hz. All runs are stable and none flashes.

    | Case | min p top 0-20 ms [psia] | min dp, 5 ms avg [psi] | first disp peak [in] | max disp 0-60 ms [in] | max shear [lbf] | run time |
    |---|---|---|---|---|---|---|
    | 64 x 33, n <= 4 | 1289 | -329 | 0.025 | 0.029 | 4.0e5 | 19 min |
    | 64 x 33, n <= 16 | 1287 | -329 | 0.026 | 0.030 | 4.0e5 | 22 min |
    | 96 x 33, n <= 4 | 1302 | -318 | 0.025 | 0.029 | 3.9e5 | 45 min |
    | 96 x 33, n <= 24 | 1299 | -317 | 0.025 | 0.029 | 3.9e5 | 55 min |

    The harmonics above n = 4 change nothing that matters: dp by under 1 psi, displacement by about 0.001 in.
    These modes are stiff (hundreds of Hz and up), so the local barrel dent at the nozzle sweeps too little volume to
    relieve the pressure. The shell displacement at 120 deg grows from 0.011 to 0.014-0.015 in. Fine lattices are
    also not the lever: 64 and 96 around give -317 to -329 psi, inside the 16 x 17 to 32 x 33 spread. So the
    remaining gap to the test and to FLUX/K-FIX is not barrel shell flexibility in this model. Candidates left: the
    nozzle-to-downcomer junction (a 1D leg into one lattice node, vs FLUX's axisymmetric nozzle into a 3D
    vessel), the 1D barrel interior (no circumferential pressure field inside), and the HEM nozzle physics.

15. Barrel breathing fix (assumption A7.19; `plot_breathing.py`, plot `hdr_breathing_vs_test.png`). A review of why
    the nozzle dp is too high found that 7 modes per harmonic capture only about 10% of the static hoop compliance of
    the n = 0 harmonic (its membrane modes cluster at 560-650 Hz around the ring frequency; n = 2-4 are fine with 7).
    Modes are now chosen by a 700 Hz cutoff: 21-22 modes for n = 0 (97-99% of the static compliance), 27-33 for
    n = 2-4. Downcomer and interior pressures are now compared separately with Wolf (1982) figs. 18, 20 and 37
    (digitized in `measured.py`), as changes from the initial pressure (test 108.3 bar, model 110 bar).

    | Case | Downcomer at nozzle, 10-20 ms [psi] | Downcomer opposite, 10-20 ms [psi] | Interior, 10-20 ms [psi] | dp min, 5 ms avg [psi] | first disp peak [in] | max disp [in] | max shear [lbf] | max moment [in-lbf] |
    |---|---|---|---|---|---|---|---|---|
    | HDR test | -132 | -96 | -7 | -131 | 0.035 | 0.035 | | |
    | MULTIFLEX pre / post-test | | | | -290 / about -220 | | 0.039 | | |
    | 7 modes per harmonic, 24 x 25 | -250 | -193 | -4 | -262 | 0.023 | 0.028 | 3.8e5 | 2.2e7 |
    | 700 Hz cutoff, 16 x 17 | -246 | -202 | -17 | -259 | 0.041 | 0.041 | 5.0e5 | 2.6e7 |
    | 700 Hz cutoff, 24 x 25 | -213 | -151 | -14 | -211 | 0.030 | 0.030 | 4.0e5 | 2.3e7 |
    | 700 Hz cutoff, 32 x 33 | -265 | -174 | -17 | -285 | 0.039 | 0.039 | 4.9e5 | 2.7e7 |

    Conclusions:
    * Displacement: the first peak is now 0.030-0.041 in at about 18 ms against 0.035 in at 20 ms in the test, and the
      trace follows the test through the negative swing near 70 ms. With 7 modes the first peak was 0.023 in and
      the maximum came from a spurious second peak near 45 ms.
    * Nozzle dp: 20-25% lower (-211 to -285 psi), at or below MULTIFLEX pre-test and near its post-test value;
      still 1.6-2.2x the test.
    * The barrel interior matches the test to within about 10 psi up to 60 ms (it then flattens at the HEM saturation
      pressure of the 308 C upper plenum, where the test undershoots saturation). So the remaining dp error is in the
      downcomer: it drops 210-265 psi at the nozzle against 132 psi in the test, and 150-200 psi on the opposite side
      against 96 psi. The whole upper downcomer depressurizes about 1.6-2x too much in the first 20 ms.
    * The mesh spread (16 x 17 and 32 x 33 against 24 x 25) is larger than before: 24 x 25 gives the lowest dp and
      displacement. Support loads are 4.0-5.0e5 lbf and 2.3-2.7e7 in-lbf.
    * Test initial pressure is about 108.3 bar (Wolf fig. 18; Chang quotes 10.8 MPa); the model uses 110 bar.

16. Attached lines, probe location and lattice stiffness (assumptions A7.20-A7.21; `plot_lines.py`, plots
    `hdr_lines_vs_test.png`, `hdr_probe_check.png`, `hdr_full_area_vs_test.png`). Three checks on why the
    downcomer depressurizes 1.6-2x too much. Values are mean changes from the initial pressure over 10-20 ms;
    test data are Wolf (1982) BP9109, BP9117, BP8302 and BP8301 (digitized in `measured.py`).

    | Case | Downcomer at nozzle [psi] | Downcomer opposite [psi] | Interior [psi] | dp min, 5 ms avg [psi] | first disp peak [in] | max shear [lbf] | max moment [in-lbf] | break mass in 100 ms [lbm] |
    |---|---|---|---|---|---|---|---|---|
    | HDR test | -132 | -96 | -7 | -131 | 0.035 | | | 415 |
    | no lines, 16 x 17 | -246 | -202 | -17 | -259 | 0.041 | 5.0e5 | 2.6e7 | 417 |
    | all lines, 16 x 17 | -239 | -195 | -17 | -255 | 0.041 | 5.0e5 | 2.6e7 | 417 |
    | no lines, 24 x 25 | -213 | -151 | -14 | -211 | 0.030 | 4.0e5 | 2.3e7 | 397 |
    | all lines, 24 x 25 | -207 | -145 | -13 | -210 | 0.030 | 4.0e5 | 2.3e7 | 398 |
    | mixed-water loop only, 24 x 25 | -207 | -145 | -13 | -210 | 0.030 | 4.0e5 | 2.3e7 | 398 |
    | all but the loop, 24 x 25 | -212 | -151 | -14 | -211 | 0.030 | 4.0e5 | 2.3e7 | 398 |
    | all lines, bore x 1.5, 24 x 25 | -201 | -138 | -13 | -208 | 0.030 | 4.0e5 | 2.3e7 | 398 |
    | all lines, length x 2, 24 x 25 | -207 | -145 | -13 | -210 | 0.030 | 3.9e5 | 2.3e7 | 397 |
    | all lines, loop as two dead ends, 24 x 25 | -207 | -145 | -13 | -210 | 0.030 | 4.0e5 | 2.3e7 | 398 |
    | no lines, 32 x 33 | -265 | -174 | -17 | -285 | 0.039 | 4.9e5 | 2.7e7 | 410 |
    | all lines, 32 x 33 | -257 | -167 | -16 | -281 | 0.039 | 4.9e5 | 2.7e7 | 411 |
    | full-area lattice, no lines, 16 x 17 | -129 | -109 | -13 | -141 | 0.030 | 3.9e5 | 1.9e7 | 422 |
    | full-area lattice, no lines, 24 x 25 | -116 | -82 | -11 | -114 | 0.023 | 2.9e5 | 1.7e7 | 407 |
    | full-area lattice, no lines, 32 x 33 | -130 | -93 | -12 | -141 | 0.028 | 3.6e5 | 1.9e7 | 415 |

    | Probe check (no lines), mean 10-20 ms | 16 x 17 | 24 x 25 | 32 x 33 |
    |---|---|---|---|
    | nozzle node [psi] | -246 | -213 | -265 |
    | mean of the 4 neighbours [psi] | -231 | -191 | -238 |
    | 3 x 3 patch [psi] | -230 | -191 | -238 |
    | dynamic pressure of the gap flow at the node [psi] | 13 | 18 | 45 |
    | node minus neighbours, minimum in 0-5 ms [psi] | -390 | -243 | -264 |

    Conclusions:
    * Attached lines (dimensions assumed, A7.20): they raise the downcomer pressure by about 6 psi (3%) and leave
      dp, displacement and support loads unchanged. Only the mixed-water loop at the nozzle elevation has any
      effect; a 1.5x bore gives 12 psi. Lines are not the cause and stay off by default.
    * Probe location: BP9109 sits on the barrel surface facing the nozzle mouth. Reading the neighbours or a 3 x 3
      patch instead of the nozzle node raises the pressure by 15-27 psi after the first 5 ms, and the dynamic
      pressure of the gap flow is 13-45 psi. This is 10-20% of the excess, not the cause. The node is only
      strongly below its neighbours in the first 5 ms.
    * Wolf transducers: the interior (BP8302) and upper plenum (BP8301) follow the test within about 10 psi to
      60 ms; the downcomer is low by the same factor on the nozzle side and the opposite side. A uniform factor
      over the whole downcomer points at the lattice, not at the nozzle region.
    * Lattice stiffness (new): Takeuchi's lattice (half-area legs, c x sqrt2, rule 3b) is exact for pressure
      generated by wall motion, which is what the paper derives and what Fritz-Kiss checks. For a mass sink it is
      not: a constant withdrawal from a closed rigid sheet depressurizes the lattice at 1.91x the exact
      -rho c^2 Q / V (test V6.0c), because the lattice bulk stiffness is doubled and rule 3b only corrects the wall
      terms. The break is a mass sink, so the whole downcomer drops about 2x too much. Legs with the full strip
      area (`areas="full"`, no rule 3) give 0.98x and identical results for wall-driven cases (Fritz-Kiss lattice
      mass and MOC frequency unchanged, piston test V6.0c).
    * HDR with the full-area lattice (trial, not the default): the downcomer drops 116-130 psi at the nozzle (test
      132) and 82-109 psi opposite (test 96); dp is -114 to -141 psi (test -131, MULTIFLEX post-test about -220);
      the traces follow the test to 100 ms on all three meshes and the mesh spread is halved. The first
      displacement peak falls to 0.023-0.030 in (test 0.035) and the support loads fall 20-30% to 2.9-3.9e5 lbf and
      1.7-1.9e7 in-lbf. No flashing in the downcomer on any mesh.
    * Open points for the full-area lattice: the displacement is now 15-35% low, so the earlier agreement was
      partly a compensation of too much load by something that reduces response; the downcomer inventory is doubled
      (late blowdown only); the MULTIFLEX pre- and post-test dp (2.2x and 1.7x the test) would be consistent with
      the same factor in MULTIFLEX, but that cannot be confirmed from the papers.

17. Vessel motion and the KS1010 transducer (assumptions A7.9 and A7.22; `plot_vessel.py`, plots
    `hdr_vessel_vs_test.png`, `hdr_vessel_sensitivity.png`). Two corrections from the papers: KS1010 is at
    z = 7825 mm (308 in), not the 6000 mm assumed in findings 1-16, and it measures the barrel displacement relative
    to the vessel wall. The vessel is now a beam as in MULTIFLEX (Takeuchi 1982, sec. 4): clamped at the bottom
    support, 270 MN/m (1.54e6 lbf/in) compensator spring at the upper flange, 165 t (364 000 lbm), with the barrel
    flange attached to it and the outer face of the downcomer moving with it. The break thrust acts on the vessel.
    The KS1010 output is barrel beam + shell - vessel beam, plus the quasi-static vessel hoop contraction. In-air
    modes of the combined beam: 14.8 and 16.75 Hz (Au-Yang et al. 1983: 14.76 and 16.75 Hz; the second is
    calibrated through the cover mass share). Vessel motion and z = 7825 mm are now the defaults; earlier findings
    are reproduced with `vessel=False, z_disp=6.0`. The lattice default is unchanged (half-area); the full-area
    lattice is the recommended case.

    | Case | Downcomer at nozzle, 10-20 ms [psi] | dp min, 5 ms avg [psi] | KS1010 first peak [in] | at [ms] | of which barrel shell / vessel hoop [in] | Vessel at nozzle elevation, 20 ms / max [in] | Barrel flange shear [lbf] | Barrel flange moment [in-lbf] | Compensator force [lbf] |
    |---|---|---|---|---|---|---|---|---|---|
    | HDR test | -132 | -131 | 0.035 | 20 | | -0.021 / -0.035 | | | |
    | full-area lattice, 16 x 17 | -130 | -143 | 0.029 | 14 | 0.012 / 0.0035 | -0.014 / -0.018 | 3.7e5 | 1.8e7 | 3.1e4 |
    | full-area lattice, 24 x 25 | -116 | -114 | 0.026 | 21 | 0.013 / 0.0036 | -0.014 / -0.018 | 3.0e5 | 1.6e7 | 3.2e4 |
    | full-area lattice, 32 x 33 | -131 | -142 | 0.028 | 21 | 0.014 / 0.0039 | -0.014 / -0.018 | 3.5e5 | 1.8e7 | 3.1e4 |
    | half-area lattice, 16 x 17 | -248 | -263 | 0.040 | 15 | 0.017 / 0.0069 | -0.013 / -0.017 | 5.1e5 | 2.6e7 | 2.9e4 |
    | half-area lattice, 24 x 25 | -214 | -212 | 0.035 | 21 | 0.017 / 0.0065 | -0.014 / -0.017 | 3.8e5 | 2.2e7 | 2.8e4 |
    | half-area lattice, 32 x 33 | -266 | -286 | 0.041 | 17 | 0.017 / 0.0067 | -0.014 / -0.017 | 4.6e5 | 2.6e7 | 2.7e4 |
    | full-area, 24 x 25, fixed vessel | -116 | -114 | 0.021 | 21 | 0.013 / 0 | 0 / 0 | 2.9e5 | 1.7e7 | 0 |
    | full-area, 24 x 25, no break thrust | -116 | -114 | 0.026 | 21 | 0.013 / 0.0035 | -0.001 / 0.003 | 2.9e5 | 1.6e7 | 4.8e3 |
    | full-area, 24 x 25, base rotational spring 3e10 N m/rad | -116 | -114 | 0.027 | 22 | 0.013 / 0.0037 | -0.018 / -0.041 | 3.0e5 | 1.7e7 | 7.1e4 |
    | full-area, 24 x 25, no compensator spring | -116 | -114 | 0.026 | 21 | 0.013 / 0.0036 | -0.016 / -0.026 | 3.0e5 | 1.6e7 | 0 |

    Test vessel displacement: half the difference of the two opposite transducers BS0106 and BS0108 of Wolf (1982)
    fig. 28, read from the figure (about +-0.002 in).

    Conclusions:
    * Vessel motion: the vessel moves away from the break, 0.014 in at 20 ms and 0.018 in at most, against 0.021
      and 0.035 in measured. The motion is driven by the break thrust: without it the vessel hardly moves, because
      the downcomer forces on the barrel and on the vessel cancel for the pair. With Takeuchi's clamped base the
      vessel returns too early (zero at 65 ms; test still at -0.011 in at 75 ms); a softer base (3e10 N m/rad) or no
      compensator brackets the measured amplitude. The support stiffness is not known from the papers.
    * Effect on KS1010: the first peak rises from 0.021 to 0.026 in (24 x 25). Most of the gain (0.0036 in) is the
      vessel wall contracting as the downcomer depressurizes; the beam motion adds only 0.001 in because the barrel
      hangs from the vessel and is carried along with it. The diagnosis before this step expected the whole vessel
      translation to add to the reading; that was wrong. The contraction itself is consistent with the test: the
      two vessel transducers differ by 0.010 in at 20 ms, i.e. 0.005 in inwards on each side, against 0.0036 in here.
    * KS1010 with the full-area lattice: 0.026-0.029 in against 0.035 in, 17-26% low, with the peak at 14-21 ms
      against 20 ms; the trace follows the test down to zero at 50 ms. The half-area lattice gives 0.035-0.041 in,
      but with twice the measured downcomer pressure drop, so that agreement is a compensation of errors.
    * The KS1010 result is insensitive to the vessel supports (0.026-0.027 in for all four support variants).
    * Pressures are unchanged by vessel motion (Takeuchi's appendix A found the same). Barrel flange loads change
      little in the first 60 ms (shear +3%, moment -5% at the peaks) and differ later, when the vessel swings back.
      Full-area lattice: shear 3.0-3.7e5 lbf, moment 1.6-1.8e7 in-lbf; half-area: 3.8-5.1e5 lbf, 2.2-2.6e7 in-lbf.
    * Remaining displacement shortfall (17-26%), candidates in order: vessel shell motion (n >= 2) at the transducer,
      which Ludwig and Schumann and Chang et al. both name and which a beam vessel cannot give; the barrel flange
      modelled as a perfect clamp; digitizing error of the test curve (about 10%).

## Next step

Hold point after finding 17: decide whether `areas="full"` becomes the default for sheets with a break. Open items:
vessel support stiffness (needs HDR facility data), vessel shell modes, barrel flange compliance, test initial
pressure 108.3 bar against the model's 110 bar.
