# Phase 2a completion - MA operator, residual, Jacobian, and solver

Per plan `docs/superpowers/plans/2026-04-24-disk-phase2a-ma-operator-plan.md`.

## Validation summary

Final regression command:

```text
SUMMARY: 90/90 passed, 0 failed
```

- `test_legendre_deriv_at_nodes` - analytic and finite-difference checks on shifted-Legendre derivatives.
- `test_disk_basis_derivatives` - Richardson-centered finite differences against `phi_r`, `phi_rr`, `psi_r`, and `psi_rr` derivative tables.
- `test_matrix_E`, `test_matrix_D_r`, `test_matrix_D_t`, and `test_matrix_D_cart` - shape and direct single-column correctness checks for value, polar derivative, angular derivative, and Cartesian Hessian evaluation matrices.
- `test_disk_hessian_apply` - manufactured `u = r^2(1-r^2)^2 cos(2 theta)` at `N=20, M=20`, relative infinity-norm Hessian error below `1e-8`.
- `test_disk_hessian_vs_laplace` - first Dirichlet Laplacian eigenpair satisfies `u_xx + u_yy + lambda_1 u = 0` on the polar grid below `1e-8`.
- `test_disk_ma_residual` - pointwise grid residual and weighted quadrature projection match direct formulas; `t=1` anchor cases are exact.
- `test_disk_ma_jacobian` - analytic Jacobian agrees with central finite differences below `1e-6`.
- `test_disk_ma_solver` - Newton converges on the `t=1` anchor fixed point, reports max-iteration failure, exercises accepted step-halving levels, and runs the small-`lambda` zero-anchor homotopy smoke test to `t=0`.

## Implementation notes

- The polar tensor grid is flattened in the addendum order `q = (i-1)*nt + k`, so value/derivative helper matrices use row-major flattening of MATLAB `(i,k)` grids rather than `vals(:)`.
- The MA residual uses the fixed Phase 2a polar grid as a discrete weighted quadrature projection. It is internally consistent with the analytic Jacobian, but it is not a dealiased exact nonlinear Galerkin integral for the `u^4` term.
- The Task 14 smoke test uses `n_steps = 20`. The original 10-level schedule bottomed out near the middle of the path; the plan's troubleshooting note allows increasing `n_steps` for this smoke gate.
- `disk_ma_newton` is a standalone file, not only a subfunction inside `disk_ma_solver`, because MATLAB tests call it directly.
- Newton includes Armijo backtracking (`line_search_min` default `2^-12`) to match the damping pattern used by the existing square-domain u0-anchor solver.
- `disk_ma_solver(U_init, U0, lambda, B, Mat, opts)` is the Phase 2a low-level API from the implementation plan. The main-spec `disk_ma_solver(problem, options)` wrapper and richer square-solver-compatible diagnostics remain Phase 2b integration work.

Phase 2b should build the anchor gallery, multi-solve driver, and solution diagnostics on top of this operator stack.
