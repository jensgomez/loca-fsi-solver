# V6.2 Fritz-Kiss cylinder in a narrow annulus (Takeuchi 1979, Sec. IV)

Annulus: cylinder diameter 7.969 in, cover diameter 8.150 in, gap 0.0906 in, height 7.000 in. Full model: mass 33.89 lbm, stiffness 4367 lbf/in, 35.50 Hz in air.

| Source | In-water frequency [Hz] | Hydrodynamic mass [lbm] |
|---|---|---|
| Thin-gap theory (reference, same assumptions) | 17.183 | 110.76 |
| Fritz-Kiss test | 17.0 | |
| MULTIFLEX (Takeuchi 1979, 12 x 2 legs + plenum) | 17.39 | |

## Lattice convergence (incompressible limit of the network, sparse solve)

| Legs around x up | dx [in] | dy [in] | f, isotropic areas [Hz] | error | f, equal areas (paper rule 1) [Hz] |
|---|---|---|---|---|---|
| 12 x 2 | 2.110 | 3.500 | 19.689 | +14.59% | 20.369 |
| 12 x 4 | 2.110 | 1.750 | 17.901 | +4.18% | 17.589 |
| 24 x 8 | 1.055 | 0.875 | 17.359 | +1.03% | 17.028 |
| 48 x 16 | 0.527 | 0.438 | 17.227 | +0.26% | 16.890 |
| 96 x 32 | 0.264 | 0.219 | 17.194 | +0.06% | 16.856 |
| 192 x 64 | 0.132 | 0.109 | 17.186 | +0.02% | 16.848 |
| 384 x 128 | 0.066 | 0.055 | 17.184 | +0.00% | 16.845 |

## MOC time integration (coupled network + structure) vs the same lattice

| Mesh | MOC [Hz] | Lattice [Hz] | Difference |
|---|---|---|---|
| 12 x 4 | 17.928 | 17.901 | +0.153% |
| 24 x 8 | 17.359 | 17.359 | -0.000% |
| 12 x 4 without rule 3 | 13.548 | 13.548 | |
