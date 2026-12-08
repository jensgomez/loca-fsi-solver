# 1/24-scale core barrel (Takeuchi & DeSanto, NED 59, 1980)

Input data for benchmarks V6.1 and V6.2 (in-water shell-mode frequencies), collected as the
stages that need them arrive.

- `beam_modes.csv` - Table 1, beam (n = 1) modal data at 5 axial mass points: frequencies,
  generalized masses and mode shapes, as used by MULTIFLEX through the projector method.
  Load it with `locafsi.structure.ModalStructure`.

Note: the paper gives only modal data, not the 5x5 mass matrix. Rebuilding M from the shapes
(M = Phi^-T diag(m*) Phi^-1) gives a badly conditioned, non-diagonal matrix (eigenvalues 1.5 to
27 000 kg). This is expected for reduced modal data rounded to 5 digits, so the data are used in
modal form only, exactly as MULTIFLEX did.
