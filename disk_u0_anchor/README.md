# disk_u0_anchor

Disk-domain implementation of the u0-anchor homotopy method for
Monge-Ampère. Independent of the existing square-domain solver.

Phases:
- Phase 1 (this plan): Fourier-Legendre basis + Laplacian eigenvalues,
  validated against Li-Wang 2013.
- Phase 2: Monge-Ampère operator + u0-anchor homotopy (separate plan).
- Phase 3: Li-Wang bifurcation baseline comparison (separate plan).

Layout:
- `basis/`     — public `disk_basis_build`, `disk_matrices`, plus helpers
- `laplacian/` — Phase 1 driver
- `demos/`     — runnable Phase 1 script
- `tests/`     — MATLAB function-based tests; `cd tests; run_all_tests` is
  self-contained and sets the required source/reference paths
