"""Fluid-structure coupling (placeholder; see docs/PLAN.md).

The weak (explicit staggered) scheme currently lives in the benchmark drivers:
the fluid step takes the wall velocity at the start of the step, then the
structure is advanced with the new pressures. Benchmark V4.2 shows that this is
neutrally stable when the MOC source term is integrated along the
characteristics (see locafsi.moc).
"""
