# Edwards-type pipe blowdown (Stage 5, V5.3)

Single 161.3 in pipe, D = 2.882 in, water at 1015 psia / 444 F, closed at the left, instant full-area
break to 14.5 psia at the right (the Edwards & O'Brien 1970 configuration). Solved with the
MULTIFLEX-style MOC leg `locafsi.moc.BlowdownPipe` using HEM water (`locafsi.eos.HEMWater`).

The break end state lies on the outgoing simple wave from the interior state, integrated exactly
through the flash point (`moc.break_end_state`). It is either the subsonic match to the orifice
flow, or choked at u = c (HEM). A linearised impedance (rho c of the liquid) would cap the exit
velocity at a few m/s and choke the pipe far too early.

Results: see `results.md` and `edwards_pressure.png`. The closed end drops to about 381 psia
(HEM p_sat(444 F) = 397 psia), holds until about 0.17 s and is near ambient by 0.5 s.

## Known limitation: mass conservation

The MOC leg advances p, u and h, not conserved quantities. Across the flashing front the HEM sound
speed drops from about 1000 to 20 m/s, and first-order interpolation there does not conserve mass.
The pipe's mass loss and the integrated break outflow differ by 18%, 10%, 6% and 3% of the inventory at 50, 100,
200 and 400 cells, so the error is first order in dz. The decompression front and the plateau pressure
converge much faster than the mass balance. A conservative finite-volume leg for the two-phase phase
of blowdown is a follow-up. A first attempt (HLL/Rusanov, on branch `stage5-wip`) conserves mass to
round-off, but it fails when the flashed region at the closed end recompresses into liquid.
