# Disk Spectral-Galerkin Comparison

This folder is an isolated comparison implementation. It does not replace the
production disk solver in `disk_u0_anchor`.

## Discretization

The production framework returns the discrete L2-projected coefficient residual

```text
G \ (E' * W * R_grid),    G = E' * W * E.
```

This comparison folder returns the Galerkin weak moments directly:

```text
E' * W * R_grid.
```

Both variants evaluate the same strong Monge-Ampere residual on the polar
Fourier-Legendre quadrature grid. The difference is the mass-matrix solve.

## Files

- `sg_disk_ma_residual.m`: weak-moment Monge-Ampere residual.
- `sg_disk_ma_jacobian.m`: analytic weak-moment Jacobian.
- `sg_disk_ma_newton.m`, `sg_disk_ma_solver.m`: isolated Newton/homotopy solver.
- `sg_disk_transfer_matrix.m`: coefficient transfer matrix
  `G_t^{-1} E_t' W_t E_{src->tgt}`.
- `run_sg_existing_example_smoke.m`: smoke comparison on the existing
  zero-anchor small-lambda disk example.
- `tests/test_sg_disk_framework.m`: MATLAB unit tests for the comparison layer.

## Smoke Run

From the worktree root:

```matlab
addpath('tmp/disk_spectral_galerkin_compare');
out = run_sg_existing_example_smoke();
```

Outputs are written under:

```text
output/disk_spectral_galerkin_compare/<timestamp>/
```
