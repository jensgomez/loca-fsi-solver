# loca-fsi-solver

A 1D weakly coupled fluid-structure interaction (FSI) solver for LOCA loads on PWR reactor internals
(primary) and piping (secondary), following the MULTIFLEX method of K. Takeuchi (Westinghouse, 1976-1982).

- Fluid: homogeneous equilibrium model, explicit Method of Characteristics on a leg/joint network,
  with a 2D downcomer network (Takeuchi, NSE 72, 1979).
- Structure: lumped, modal (exact per-step integration), relative modal, Guyan-reduced shell, projector
  method; implicit Newmark for nonlinear supports.
- Coupling: wall pressure forces and a -rho c^2 (dA/dt)/A source term exchanged each step.

The technical plan (paper summaries, architecture, staged order, verification matrix) is in `docs/PLAN.md`
and the live doc linked there.

## Layout

| Path | Contents |
| --- | --- |
| `src/locafsi/` | Package: `eos`, `network`, `network2d`, `moc`, `bc`, `structure`, `coupling`, `loads`, `post` |
| `tests/` | pytest unit and verification tests (IDs follow the verification matrix, e.g. `test_v3_*`) |
| `benchmarks/` | Input decks and digitised reference curves for paper benchmarks |
| `references/` | Source papers (not committed if licensing forbids; see `references/README.md`) |
| `docs/` | Plan and theory notes |

## Status

| ID | Benchmark | State |
| --- | --- | --- |
| V0.1 | Water properties (IAPWS-IF97) at the papers' states, saturation | Pass |
| V1.1-V1.4 | Single-leg MOC: Joukowsky valve closure, wave arrival, friction steady state, hydrostatics | Pass (exact to round-off where analytical) |
| V2.1-V2.4 | Networks: junction transmission/reflection (incl. Takeuchi 1982 penetration factor 0.65), tee with unequal sound speeds, joint loss, HDR-like 30.5 m acoustic loop (30 Hz), mass conservation | Pass |
| V3.1, V3.2 | Two-mass barrel/vessel frequencies in air and with hydrodynamic mass (Takeuchi 1982) | Pass |
| V3.3-V3.6 | Structure back ends: exact linear integrator (zero/first-order hold, no drift over 1000 periods, 2nd-order for smooth loads), modal = full-matrix, cantilever FE vs analytical (1e-4), Guyan reduction, implicit Newmark with gap supports; 1/24-barrel beam modal data rings at 347.3 Hz | Pass |
| V4.1 | Flexible-wall pipe: coupled fundamental vs analytical wave-speed reduction with wall inertia (two compliance levels) | Pass, within 0.3% |
| V4.2 | Coupled MOC + structure, barrel/vessel slab model (Takeuchi 1982), see `benchmarks/takeuchi1982_slab`; runs through the general network and coupling modules | Pass, within 0.013% of the coupled eigen-solution |
| V5.1, V5.2 | HEM water table (`eos.HEMWater`, built by `scripts/build_hem_table.py`) vs IAPWS-IF97: subcooled and two-phase density, quality, isentropic sound speed; isentrope through the flash point | Pass (rho 1e-4, c 1%, h 0.05 kJ/kg) |
| V5.3 | Edwards-type pipe blowdown (`moc.BlowdownPipe` + `moc.Break`), see `benchmarks/edwards_pipe`: front at subcooled c, closed-end plateau 381 psia vs HEM p_sat 397 psia, mass balance | Pass. Known limit: the MOC leg is not conservative; break outflow vs pipe mass loss differs by 10% of the inventory at 100 cells, 3% at 400 (first order) |
| V5.4 | Break that never opens = closed end | Pass |
| V5b.1 | Critical-flow models on `moc.Break(model=...)`: HEM (default), subcooled (Bernoulli to p_sat or HEM, whichever is larger), Bernoulli; HEM critical flux vs independent IAPWS calculation | Pass (0.2%) |
| V5b.2 | Network eos legs (`Leg(..., eos=HEMWater(), h0=...)`) reproduce `BlowdownPipe` to round-off; splitting a leg at a joint changes nothing | Pass |
| V5b.3 | Subcooled eos leg, acoustic limit: Joukowsky surge | Pass (1%) |
| V5b.4 | Cold-leg break driving the Takeuchi (1982) slab model, see `benchmarks/slab_cold_leg_break`: peak barrel support load 7.95e6 lbf (converged to 0.2% between 80 and 160 cells/gap); a rigid barrel sees 2.9x the hydraulic load of the flexible one; mass error 3.5% of inventory at 160 cells | Pass |
| V6.0a | 2D sheet lattice (`network2d.sheet_network`): closed-cavity acoustic modes incl. diagonal, lattice volume = sheet volume; without the sqrt(2) rule waves run sqrt(2) slow | Pass (0.3%) |
| V6.0b | Flexible wall on a sheet (`network2d.sheet_wall`, rule 3b): piston mode vs k + rho c^2 W^2/V; doubles the fluid stiffness without rule 3 | Pass (0.3%) |
| V6.2 | Fritz-Kiss cylinder in a narrow annulus (Takeuchi 1979), see `benchmarks/fritz_kiss`: lattice converges (2nd order) to thin-gap theory 17.18 Hz (test 17.0, MULTIFLEX 17.39); MOC matches the lattice to 0.15% | Pass |
| V5.5 | Blowdown runs past 0.5 s raise `LOCAWindowWarning` (verified window `moc.LOCA_VALID_WINDOW`) | Pass |
| V7.0 | HDR barrel beam (Timoshenko, interior water, mass ring): in-air modes 13.2/64.2/138.4 Hz vs Takeuchi 13.36/63.69/137.4 | Pass (3%) |
| V7.1 | HDR V31.1 blowdown, beam-only barrel, see `benchmarks/hdr_v31_1`: wave timing and barrel displacement (0.032 vs 0.035 in) match the test; nozzle dp overpredicted 2-5x (beam-only rigidity, nozzle junction); FSI cuts support shear 4x vs rigid | Partial (beam+shell needed) |
| V7.2 | `network.Distributor` (one leg end spread over several joints): symmetric tee identical to a normal junction, incl. flashing break; patch mass balance and power-consistent pressure. In HDR the spread nozzle makes the downcomer flash and the run diverge (see `benchmarks/hdr_v31_1`, findings 5-6) | Pass (solver); HDR open |
| V7.3 | `Network(flash_guard=...)` raises `FlashingWarning` when two-phase fluid reaches a guarded leg (HDR guards the downcomer; flashing there is outside the verified range, see `benchmarks/hdr_v31_1` finding 7) | Pass |
| V7.4 | Thin-shell modes per harmonic (`locafsi.shell`): SS-SS vs Donnell (n = 6-10, 5%), long-cylinder ring mode, mesh convergence, HDR n = 2-4 vs Takeuchi table 2 (25%); HDR beam + shell barrel improves the displacement (0.032 vs 0.035 in test), nozzle dp still about 2.5x the test (see `benchmarks/hdr_v31_1` finding 10) | Pass |

## Units

The solver works in SI internally. All reported results (benchmark tables, plots, loads) are in US
customary units: length in inches, force in lbf, pressure in psi, mass in lbm. Conversions are in
`locafsi.post` (`to_us`).

## Getting started

```
python -m venv .venv
.venv\Scripts\activate        # Windows
pip install -e .[dev]
pytest
python benchmarks/takeuchi1982_slab/run_benchmark.py
python benchmarks/edwards_pipe/run_benchmark.py
python benchmarks/slab_cold_leg_break/run_benchmark.py
python benchmarks/fritz_kiss/run_benchmark.py
python benchmarks/hdr_v31_1/run_benchmark.py
```
