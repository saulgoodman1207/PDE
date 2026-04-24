# disk_u0_anchor

Disk-domain implementation of the u0-anchor homotopy method for the
Monge-Ampere equation. This tree is independent of the existing square-domain
solver.

Phases:
- Phase 1: Fourier-Legendre basis + Laplacian eigenvalues, validated against
  Li-Wang 2013.
- Phase 2a: Hessian matrices, MA residual/Jacobian, and low-level
  Newton + t-homotopy machinery.
- Phase 2b: anchor gallery, multi-solve driver, diagnostics, and the
  square-solver-compatible problem/options wrapper.
- Phase 3: Li-Wang bifurcation baseline comparison.

Layout:
- `basis/` - public `disk_basis_build`, `disk_matrices`, plus helpers.
- `laplacian/` - Phase 1 driver.
- `monge_ampere/` - Phase 2a `disk_ma_residual`, `disk_ma_jacobian`,
  `disk_ma_newton`, and `disk_ma_solver`.
- `demos/` - runnable Phase 1 script.
- `tests/` - MATLAB function-based tests; `cd tests; run_all_tests` is
  self-contained and sets the required source/reference paths.

The Phase 2a solver API is intentionally the plan-level low-level form:

```matlab
result = disk_ma_solver(U_init, U0, lambda, B, Mat, opts)
```

The richer `disk_ma_solver(problem, options)` public wrapper and downstream
diagnostics schema from the main disk spec are left for Phase 2b.
