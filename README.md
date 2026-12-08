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
| `src/locafsi/` | Package: `eos`, `network`, `moc`, `bc`, `structure`, `coupling`, `loads`, `post` |
| `tests/` | pytest unit and verification tests (IDs follow the verification matrix, e.g. `test_v3_*`) |
| `benchmarks/` | Input decks and digitised reference curves for paper benchmarks |
| `references/` | Source papers (not committed if licensing forbids; see `references/README.md`) |
| `docs/` | Plan and theory notes |

## Getting started

```
python -m venv .venv
.venv\Scripts\activate        # Windows
pip install -e .[dev]
pytest
```
