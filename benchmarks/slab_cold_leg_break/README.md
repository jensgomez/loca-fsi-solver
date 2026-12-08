# Cold-leg break driving the slab model (Stage 5b, V5b.4)

End-to-end check of the LOCA path: HEM water in every leg, a break at the end of a cold-leg
segment, the network joints, and weak coupling to the Takeuchi (1982) barrel/vessel slab model.
All results are in US customary units (lbf, in, psia, lbm).

Setup (see `model.py`):
- Downcomer: the two gaps of `benchmarks/takeuchi1982_slab`, each 300 in deep.
- Cold leg: a 118 in segment feeding the top of gap 1, with the gap flow area.
- Initial state: 2100 psia and 545 F, the Takeuchi (1982) cold-leg state.
- Break: full area, opening linearly in 1 ms, discharging to 14.7 psia.

Not a paper benchmark: the paper has no LOCA response for this model. What it shows:
- **Wave timing.** The decompression reaches the top of gap 1 after the cold-leg transit time
  (2.9 ms). It reaches the far gap after a further two gap transits (about 17 ms).
- **Load convergence.** The peak barrel support load converges quickly with mesh: 8.86, 8.20,
  7.95 and 7.94 x 10^6 lbf at 20, 40, 80 and 160 cells per gap.
- **Fluid-structure interaction.** A rigid barrel sees a peak hydraulic load of 1.49 x 10^7 lbf,
  against 5.2 x 10^6 lbf for the flexible barrel. This is the load relief that motivates MULTIFLEX.
- **Mass balance.** The error is first order: 13.8%, 7.4%, 5.0% and 3.5% of the inventory at
  0.1 s for the same meshes.
- **Critical-flow models.** HEM and subcooled breaks give almost the same flow here, because at
  this subcooling HEM itself flashes at about the saturation pressure. The Bernoulli upper bound
  gives about 7% more flow and 2% more load.

The network uses an adaptive time step when every leg is an eos leg. A fixed dt would leave
flashed legs at local Courant numbers far below 1, and the interpolation diffusion that follows
made the mass error about 60% in the Edwards pipe.
