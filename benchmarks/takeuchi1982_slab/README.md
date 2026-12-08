# Benchmark V4.2: Takeuchi (1982) barrel/vessel slab model

**Source.** K. Takeuchi, "Evaluation of hydrodynamic mass methods in reactor applications",
Nucl. Eng. Des. 70 (1982) 401-410, Section 3 (sample problem) and Appendix A.

**What it tests.** The first fully coupled case in the plan: the MOC fluid solver, the exact
(zero-order-hold) structural integrator and the fluid-structure coupling, on a problem whose
answer is known.

## Model

- Structure (from the paper): barrel slab M_B = 700.35 t on spring k_B = 17.513 GN/m to the
  vessel; vessel M_V = 315.2 t on k_V = 2.452 GN/m to ground. Slabs 7.62 m high, 1.168 m wide.
- Fluid: water, rho = 749.7 kg/m3, in two downcomer gaps of b = 0.254 m on either side of the
  barrel. The gaps are closed at the top and joined at the bottom (the boundary conditions of
  the paper's Appendix A), modelled as two 7.62 m network legs joined at a bottom joint.
- Coupling: the barrel and vessel are two-sided walls of `locafsi.coupling` (weak coupling).
  Their relative velocity changes both gap areas, (dA/dt)/A = -/+ v_rel/b, and the pressure
  difference across each slab times its area is its force.
- Transient: free vibration after a 1 mm barrel offset, 4 s, no damping.

**Assumption.** The paper does not give a sound speed for this test, so c is a parameter:
1000 m/s nominal, plus a case at the IAPWS-IF97 value for the paper's cold-leg state
(14.479 MPa, 285 C: 1043 m/s). The density stays at the paper's 749.7 kg/m3; IF97 gives
753.8 kg/m3 at that state (0.55% higher, older steam tables in the paper). It also does not specify the cold leg, steam generator and core legs of its
full 17-leg model, so this benchmark covers the vessel/barrel/downcomer subsystem only. The LOCA,
pump and seismic transients of the paper (V4.3) need those legs and come later.

## Acceptance checks

| Check | Reference | Criterion |
| --- | --- | --- |
| In-air frequencies | Paper App. A.1: 7.56, 46.69 Hz | within 0.5% |
| Incompressible limit (c = 1e6 m/s) | Paper App. A.3: 7.52, 19.68 Hz | within 0.5% |
| MOC time integration vs coupled eigen-solution, same c | Independent staggered finite-volume eigenproblem (`coupled_eigenfrequencies`) | within 0.5%, converging with mesh |
| Stability | - | weak coupling stays bounded over 4 s (no growth) |

Results are in `results.md` and `slab_benchmark.png`; `tests/test_v4_2_slab.py` runs a quick
version in CI.

## Finding on coupling stability

The first version applied the wall source term at the arrival node only. With that one-point
rule the weak (explicit, lagged) coupling slowly pumped energy into the acoustic modes of the
water gaps: the step amplification factor reached 1.006, and runs diverged within about 2 s.
Integrating the source along each characteristic with the trapezoidal rule (foot and arrival
nodes), as MULTIFLEX's "line integrals along the characteristics" implies, makes the weak scheme
neutrally stable (amplification factor 1.000 for every mode, no numerical damping) at
c = 1000 and 10000 m/s. So plain weak coupling is adequate here, and no sub-iteration is needed.
