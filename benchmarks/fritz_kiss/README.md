# V6.2 Fritz-Kiss cylinder in a narrow annulus (Stage 6)

Source: K. Takeuchi, "One-dimensional network for multidimensional fluid-structural interactions",
Nucl. Sci. Eng. 72 (1979) 322-329, Sec. IV. Results are in `results.md` (US units) and `fritz_kiss.png`.

The 0.091 in water annulus around a 7.97 in aluminium cylinder is unrolled into a 2D sheet
(circumference x height). It is modelled with `locafsi.network2d`: a periodic lattice of legs with
Takeuchi's rules (sound speed x sqrt 2, coupling and force x 1/sqrt 2). The cylinder couples to every
leg through cos(theta).

Findings:
- **Agreement.** The thin-gap theory for the same geometry gives 17.18 Hz, against 17.0 Hz measured
  and 17.39 Hz from MULTIFLEX.
- **Convergence.** The network converges to that value at second order in the mesh size: +4.2%, +1.0%,
  +0.26% and +0.06% at 12 x 4, 24 x 8, 48 x 16 and 96 x 32 legs.
- **MOC check.** The MOC time integration reproduces the lattice frequency: 0.15% at 12 x 4, where the
  vertical legs need a 17% wave-speed adjustment, and 0.0004% at 24 x 8.
- **Without rule 3**, the hydrodynamic mass doubles and the frequency drops to 13.5 Hz. Takeuchi
  reports 12.8 Hz for his mesh without rule 3.
- **Leg areas when dx != dy.** Takeuchi's rule 1 (equal leg areas in both directions) makes the
  lattice anisotropic when dx and dy differ, and that error does not go away with refinement: it
  converges to 16.85 Hz here, 2% low. `network2d` therefore defaults to A_x = D dy/2 and
  A_y = D dx/2. This is identical to rule 1 when dx = dy, keeps the lattice volume exact, and is
  isotropic for any aspect ratio. Use `areas="takeuchi"` to reproduce the paper's choice.

ASSUMPTION: the annulus is open (p = 0) at the top and bottom. The paper models the 2.5 in lower
plenum explicitly but does not give its leg areas.
