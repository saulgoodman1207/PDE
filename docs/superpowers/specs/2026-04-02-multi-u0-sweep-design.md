# Phase 2: Multi-u0 Sweep Design

**Date:** 2026-04-02
**Benchmark case:** `paper_example_5_1` ($g(x,y) = \exp((x^2+y^2)/2)$, $f = (1+x^2+y^2)\exp(x^2+y^2)$)
**Implementation:** Single script `run_multi_u0_sweep.m`

## u0 Family (7 candidates + baseline)

All custom u0 must satisfy $u_0|_{\partial\Omega} = g$ on $[0,1]^2$. The bubble function $b(x,y) = x(1-x)y(1-y)$ enforces this for additive perturbations.

| Label | Formula | Type |
|-------|---------|------|
| `baseline` | Default Poisson anchor (no `u0_fun`) | Baseline |
| `P1_eps0.5` | $g + 0.5 \cdot b(x,y)(x^2+y^2)$ | Perturbation |
| `P1_eps1.0` | $g + 1.0 \cdot b(x,y)(x^2+y^2)$ | Perturbation |
| `P3_center` | $g + 0.2 \cdot b(x,y)\exp(-20 r_{0.5}^2)$ | Perturbation |
| `P4_flip` | $-u_0^{\text{base}} + 2g$ | Perturbation |
| `S1_alpha0.5` | $g + 0.5 \cdot (u_0^{\text{base}} - g)$ | Structural |
| `S1_alpha2.0` | $g + 2.0 \cdot (u_0^{\text{base}} - g)$ | Structural |
| `S3_separable` | $\phi(x) + \psi(y)$ + boundary correction | Structural |

Where $r_{0.5}^2 = (x-0.5)^2 + (y-0.5)^2$.

## Multiple-Level Configuration

- N values: [4, 8, 12, 16, 20]
- p values: [3, 5, 7, 9, 11] (target $t = 10^{-p}$)
- `show_figures`: false
- All other solver parameters: default

## Implementation Details

### S1 (Scaled Poisson)

S1 does not re-solve a Poisson problem. Instead, after baseline runs, it scales the interior part:

```
u0_S1 = g + alpha * (u0_baseline - g)
```

This is computed from `baseline.u0_eval` and known $g$, then wrapped via `griddedInterpolant` into a function handle.

### S3 (Separable)

1. Solve two 1D BVPs via finite differences on a fine grid (e.g., 1000 points):
   - $\phi''(x) = \sqrt{f(x, 0.5)}$, $\phi(0) = g(0,0.5)$, $\phi(1) = g(1,0.5)$
   - $\psi''(y) = \sqrt{f(0.5,y)}$, $\psi(0) = g(0.5,0) - \phi(0.5)$, $\psi(1) = g(0.5,1) - \phi(0.5)$
2. Wrap $\phi, \psi$ as spline interpolants
3. Apply bilinear boundary correction:
   ```
   u0_S3 = phi(x) + psi(y) + bc_correction(x, y)
   ```
   where `bc_correction` uses bilinear blending to match $g$ on all four edges.

### P4 (Sign Flip)

1. After baseline runs, extract `u0_eval` on the $121 \times 121$ evaluation grid
2. Compute `u0_flip = -u0_eval + 2 * g(x_eval, y_eval)`
3. Wrap via `griddedInterpolant(..., 'spline')` as function handle

This automatically satisfies BCs since $u_0^{\text{base}} = g$ on $\partial\Omega$.

## Execution Order

1. **Baseline** runs first (P4, S1 depend on its `u0_eval`)
2. P1_eps0.5, P1_eps1.0, P3_center run next (independent, no dependencies)
3. P4_flip, S1_alpha0.5, S1_alpha2.0 run after baseline completes
4. S3_separable runs independently (pre-computed in script)
5. Post-processing runs after all 8 experiments complete

### Skip Logic

Before each run, check if `<output_dir>/<label>/u0_anchor_history.csv` exists. If so, skip and print message.

### Failure Handling

Each run is wrapped in `try-catch`. On failure:
- Record label, error message, and partial diagnostics to `failure_log.txt`
- Continue to next u0

## Output Structure

```
research_u0_multisolve/results/multi_u0_sweep_paper_example_5_1/
  baseline/                    <- solver output
  P1_eps0.5/
  P1_eps1.0/
  P3_center/
  P4_flip/
  S1_alpha0.5/
  S1_alpha2.0/
  S3_separable/
  summary/
    sweep_summary.csv          <- all runs' diagnostics
    pairwise_distance.csv      <- L-inf distance matrix
    distance_heatmap.png       <- log-scale heatmap
    diff_surface_*.png         <- for pairs with delta > 1e-4
```

## Summary Table Fields

| Field | Description |
|-------|-------------|
| `u0_label` | Candidate tag (e.g., P1_eps0.5) |
| `converged` | true/false |
| `final_t` | Final continuation parameter reached |
| `final_residual` | $\|R\|_\infty$ at termination |
| `cont_l2_error` | Continuous $L^2$ error (exact solution available) |
| `psd_ratio` | Final Hessian PSD ratio |
| `lambda_min` | Final $\lambda_{\min}$ |
| `cond_J` | Final Jacobian condition number |
| `failure_type` | If failed: newton_diverge / convexity_loss / steps_exhausted / linesearch_fail |

## Post-Processing

1. **Pairwise distance matrix**: For all converged pairs $(i,j)$, compute $\delta_\infty^{(ij)} = \max |u_i - u_j|$ on the $121\times121$ evaluation grid.

2. **Distance heatmap**: Plot $\log_{10}(\delta_\infty^{(ij)})$ as a color matrix with labeled axes.

3. **Difference surface plots**: For every pair with $\delta_\infty > 10^{-4}$, plot `surf(x, y, u_i - u_j)` with title showing the two labels and the distance value.

## Success Criteria

- All 8 runs complete (converged or with recorded failure)
- Summary CSV and distance matrix generated
- Heatmap clearly shows whether endpoints cluster or separate
- Any $\delta_\infty > 10^{-4}$ pairs are flagged for Phase 3 follow-up
