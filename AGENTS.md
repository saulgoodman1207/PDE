# Project Agent Instructions

This worktree contains MATLAB Monge-Ampere experiments. For disk-domain
branch-search work, read this file first, then read:

```text
docs/disk_ode_seeded_branch_search_handoff.md
```

## Disk Algorithm Framework Selection

Before running any new numerical example, branch-search sweep, continuation
ladder, or smoke test, ask the user which algorithm framework to use unless the
user's prompt already names the framework. Do not silently infer the framework
from the previous run. Offer the relevant options plainly, including:

- current projected pseudospectral / discrete L2-projected framework;
- isolated disk spectral-Galerkin weak-moment comparison framework;
- square-domain Galerkin framework, when the requested example is on a square;
- any user-specified legacy or diagnostic framework.

When the user chooses the current projected disk framework, use the projected
Galerkin-style implementation below.

## Current Projected Disk Framework

The production residual and Jacobian must be assembled by evaluating the
pointwise nonlinear terms on the polar tensor grid and then projecting the full
grid residual or Jacobian columns back to spectral coefficients with the
discrete L2 projector:

```text
disk_u0_anchor/monge_ampere/disk_ma_residual.m
disk_u0_anchor/monge_ampere/disk_ma_jacobian.m
disk_u0_anchor/monge_ampere/disk_l2_project_grid_function.m
disk_u0_anchor/monge_ampere/disk_discrete_inner_products.m
disk_u0_anchor/monge_ampere/disk_l2_project_coefficients.m
```

The required projection is:

```text
weak = E' * W * grid_values
G = E' * W * E
coeffs = G \ weak
```

where `E`, `W`, `G`, and `G`'s Cholesky factor come from `disk_matrices`.
Do not replace this with raw nodal collocation equations, unprojected grid
residuals, or weak moments without the mass-matrix solve.

When changing the equation, keep the differentiation and projection layer
fixed. Use `Mat.E`, `Mat.D_xx`, `Mat.D_yy`, and `Mat.D_xy` from
`disk_matrices`; modify only the RHS/nonlinear term and its analytic derivative
inside `disk_ma_residual` and `disk_ma_jacobian`. Before using a changed
equation for production data, run a finite-difference Jacobian check and record
that `disk_ma_residual` and `disk_ma_jacobian` both call
`disk_l2_project_grid_function`.

Coefficient transfer between different `N/M` spaces must also use the same L2
projection layer: evaluate the source coefficients on the target polar grid,
then call `disk_l2_project_grid_function` with the target matrices. Accepted
cluster representatives may be prolonged through this path. Native ODE-root
evidence seeds should be reprojected from their dense radial profile CSV at
each target `N/M` level rather than obtained by prolonging a lower-level ODE
seed.

For new tmp-only production probes, use the existing reinjected/prolongation
drivers as templates rather than older scripts that predate the projected
residual/Jacobian framework. In particular, keep output metadata fields that
show the solver path and whether the production residual uses the projector,
for example `production_residual_uses_projector`, `final_residual_spec_inf`,
`target_residual_grid_inf`, `evidence_role`, and `anchor_family`.

## Isolated Disk Spectral-Galerkin Framework

The isolated disk spectral-Galerkin (SG) comparison framework must stay separate
from the current projected disk framework. Its comparison code belongs under:

```text
tmp/disk_spectral_galerkin_compare/
```

For the SG framework, represent the disk solution in the Fourier-Legendre disk
space, evaluate the strong nonlinear residual on the polar quadrature grid, and
enforce the weighted weak moments against all spectral test functions:

```text
R_grid(U,t) = (1-t) * (det(D^2 u_h) - RHS(u_h, grad u_h)) + t * (u_h - u0)
F_SG(U,t) = E' * W * R_grid(U,t)
```

Here nonlinear terms such as `det(D^2 u_h)`, exponentials, powers, and
gradient-dependent RHS factors are computed pointwise on the polar quadrature
grid before the residual is projected back by the disk weighted inner product.
Unlike the current projected disk framework, the SG residual does not apply the
mass-matrix solve `G \ weak` to define the nonlinear residual equation. Treat it
as a quadrature-based spectral-Galerkin weak-residual method, not as exact
continuous/dealiased nonlinear Galerkin.

The SG framework may reuse the same broad branch-search orchestration ideas as
the current framework, including ODE-root profile reinjection at every target
`N/M` level, accepted-branch prolongation, rich gallery seeds, `anchor_family`,
and `evidence_role` labels. However, SG runs must write to SG-specific scripts
and output directories so their residual definition and conclusions are never
mixed with current projected-framework production data.

## Disk Branch-Search Default

All new disk branch-search examples must use the unified initial-value protocol
from `docs/disk_ode_seeded_branch_search_handoff.md`. Do not run a new example
with only the old gallery, only ODE roots, or only a single exact seed unless
the user explicitly asks for a narrow smoke test or diagnostic.

For radial RHS examples:

- Run the radial ODE diagnostic first when dense ODE profiles are not already
  available.
- Default to the `base` replacement gallery: keep the old `base` seed families,
  remove the old local `radial_ode_shooting` pair, add P0-native ODE
  `root01/root02` profiles at the entrance level, then prolong accepted cluster
  representatives.
- For ODE-only/root-landing diagnostics, reproject each ODE root from its dense
  profile CSV at every native `N/M` level; do not obtain a high-`N` ODE-root
  seed by prolonging a lower-`N` ODE-root seed.
- Keep old-gallery provenance and ODE-root evidence explicitly labeled in all
  outputs.
- Treat `low_amp_dense`, `high_amp_dense`, and `low_high_amp_dense` as opt-in
  expansions only after the `base` replacement gallery misses a branch or the
  user explicitly asks for denser coverage.

The current tmp-only combined driver is:

```text
tmp/production_branch_probe/run_disk_rhs_lambdasq_exp_neg2u_grad_sq_base_native_ode_probe.m
```

The 2026-05-08 verified output for `lambda=[0.2,0.3,0.4,0.5]` is:

```text
output/disk_rhs_lambdasq_exp_neg2u_grad_sq_base_native_ode_probe/20260508_195751
```

For non-radial manufactured exact RHS examples:

- Do not include `exact_profile_seed` in the default unified search gallery.
- Use old gallery seeds, angular perturbation seeds, and any available radial
  base or radial ODE/base seeds.
- If an exact-profile run is needed, keep it as a separate validation/control
  run, not as branch-search evidence from the unified gallery.

For non-radial RHS examples without a known exact solution:

- Use old gallery seeds, angular perturbation seeds, Poisson/continuation
  seeds, and any available radial base or radial ODE/base seeds.
- Do not claim exhaustive non-radial branch discovery from these runs.

Output tables must keep evidence labels such as `evidence_role`,
`anchor_family`, `accepted`, `final_convex`, residual diagnostics, dense-grid
diagnostics, and cluster or ODE-root match fields where available.

## File Boundaries

Do not modify the production disk Monge-Ampere solver stack unless the user
explicitly asks to promote tmp results into production:

```text
disk_u0_anchor/monge_ampere/disk_ma_solver.m
disk_u0_anchor/monge_ampere/disk_ma_residual.m
disk_u0_anchor/monge_ampere/disk_ma_jacobian.m
disk_u0_anchor/monge_ampere/disk_ma_newton.m
```

Temporary probes belong under:

```text
tmp/production_branch_probe/
```

Probe outputs belong under isolated subdirectories of:

```text
output/
```
