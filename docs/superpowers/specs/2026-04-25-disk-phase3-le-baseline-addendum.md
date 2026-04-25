# Phase 3 Lane-Emden Baseline Addendum — to the u0-anchor Disk Design

*Date*: 2026-04-25
*Author*: msi + Claude brainstorming session
*Status*: approved
*Scope*: technical addendum to `2026-04-14-u0-anchor-disk-design.md` §7.2 P3.1–P3.5, fixing the Lane-Emden equation form, the solver refactoring strategy, the analytic baseline source, and the two-run protocol that the main spec deliberately left to implementation time.

## A. Purpose and scope

The main u0-anchor disk spec (§7.2 P3.1–P3.5) outlined a Phase 3 baseline comparison between u0-anchor and Li-Wang's bifurcation method on the Lane-Emden problem. Brainstorming refined this into a more focused deliverable:

- **Goal**: run u0-anchor on Lane-Emden p = 3 on the disk, recover the first few bifurcation branches, and quantify per-branch numerical accuracy against an **analytic** linear-bifurcation tangent baseline (Crandall-Rabinowitz formula). Use the result as the paper's "comparison with existing methods" section.
- **Out-of-scope**: actually executing or wrapping Li-Wang's `amd*.m` scripts (1212–1350 lines of Chinese-encoded top-level scripts); manual transcription of numerical tables from the Li & Wang 2013 paper.

This document does **not** change any Phase 1 / 2a / 2b interface. It modifies two Phase 2b helpers (`disk_branch_cluster.m` and `disk_output_writer.m`) by adding optional parameters with defaults that preserve current behaviour, and refactors `disk_ma_solver.m` into a thin wrapper around a new generic `disk_homotopy_solver.m` (no signature change). All existing Phase 2a / 2b tests continue to pass.

The addendum **revises** the main spec §7.2 P3 in three places:

- **P3.3** (Li-Wang code wrapping) → reduced to "cite Li-Wang's method in prose; use analytic Crandall-Rabinowitz tangent as the quantitative baseline"
- **P3.4** ("Li-Wang vs us" comparison) → replaced by "tangent prediction vs us"
- **Selected λ** → instead of a single λ = 1, run twice at `λ ≈ 0.95 · λ_1` and `λ ≈ 0.95 · λ_3`, where the tangent expansion is accurate

## B. Lane-Emden equation, residual, Jacobian

**Equation**: `−Δu = λ u³` on the unit disk B(0,1), Dirichlet `u|∂B = 0`.

**u0-anchor homotopy**: same t-parametrisation as Phase 2a,

```
F(U, t) := (1 − t) · ( −Δu − λ u³ ) + t · ( u − u0 )    ,    t ∈ [0, 1]
```

so at t = 1 the equation is `u = u0` (anchor) and at t = 0 it is `−Δu = λ u³` (target).

**Pointwise grid residual** (at every Gauss tensor-grid node q):

```
R_grid(q) = (1 − t) · ( −(D_xx U)_q − (D_yy U)_q − λ · ((E U)_q)³ )
          + t · ( (E U)_q − (E U_0)_q )
```

**Galerkin spectral residual** (same `w_quad` as Phase 2a `disk_ma_residual`):

```
R_spec = E^T · diag(w_quad) · R_grid

w_quad(q) = B.wtx(i) · B.wty · B.rtx(i),    q = (i-1)*(4M+1) + k
```

**Jacobian**:

```
J_grid = (1 − t) · ( −D_xx − D_yy − 3 λ · diag( (E U).^2 ) · E ) + t · E
J_spec = E^T · diag(w_quad) · J_grid
```

LE is structurally simpler than MA: where MA's Jacobian has four `diag(...)·D_*` terms (two from the `det(H)` product and one each for `D_xy` and the quartic source), LE has two — `−D_xx − D_yy` (linear) and `−3λ diag(u²)·E` (cubic source).

**New files**:

- `disk_u0_anchor/lane_emden/disk_le_residual.m`
  Signature: `[R_spec, R_grid] = disk_le_residual(U, t, U0, lambda, B, Mat)`.
  Mirrors `disk_ma_residual` line for line; only the body of `R_grid` differs.
- `disk_u0_anchor/lane_emden/disk_le_jacobian.m`
  Signature: `J_spec = disk_le_jacobian(U, t, U0, lambda, B, Mat)`.
  Mirrors `disk_ma_jacobian`; only the `J_grid` body differs.

**Tests** (mirroring Phase 2a `test_disk_ma_residual` / `test_disk_ma_jacobian`):

- shape (R_spec dim × 1, R_grid Q × 1, J_spec dim × dim)
- `t = 1` ⇒ R_grid identically equals `Mat.E * (U − U0)` (anchor degenerate case)
- `t = 0`, `U = 0` ⇒ R_grid identically zero (trivial solution is exact)
- `t = 0`, random small U ⇒ R_grid equals `−(D_xx + D_yy)·U − λ·(E·U).^3` to tolerance 1e-12
- Jacobian central FD check at random small U: relative error of `(R(U+εe_k) − R(U−εe_k))/(2ε)` against `J·e_k` < 1e-6 for ε = 1e-6
- `t = 1` ⇒ J_spec equals `E^T · diag(w_quad) · E` (the polar quadrature mass matrix)

## C. Solver refactoring + thin-wrapper architecture

**New file**: `disk_u0_anchor/monge_ampere/disk_homotopy_solver.m`. The body of the existing `disk_ma_solver.m` (Newton + fixed-step t-homotopy + step-halving) is moved here verbatim, with the residual and Jacobian sourced from function handles instead of `disk_ma_residual` / `disk_ma_jacobian` directly:

```matlab
function result = disk_homotopy_solver(U_init, U0, B, Mat, residual_fn, jacobian_fn, opts)
    % residual_fn(U, t) -> [R_spec, R_grid]
    % jacobian_fn(U, t) -> J_spec
    % Same Newton + homotopy + halving logic that disk_ma_solver currently has,
    % only with res_fn / jac_fn calls instead of disk_ma_residual / disk_ma_jacobian.
```

**Modified**: `disk_u0_anchor/monge_ampere/disk_ma_solver.m` becomes a 5-line wrapper:

```matlab
function result = disk_ma_solver(U_init, U0, lambda, B, Mat, opts)
    res_fn = @(U, t) disk_ma_residual(U, t, U0, lambda, B, Mat);
    jac_fn = @(U, t) disk_ma_jacobian(U, t, U0, lambda, B, Mat);
    result = disk_homotopy_solver(U_init, U0, B, Mat, res_fn, jac_fn, opts);
end
```

**New file**: `disk_u0_anchor/lane_emden/disk_le_solver.m` — same wrapper pattern:

```matlab
function result = disk_le_solver(U_init, U0, lambda, B, Mat, opts)
    res_fn = @(U, t) disk_le_residual(U, t, U0, lambda, B, Mat);
    jac_fn = @(U, t) disk_le_jacobian(U, t, U0, lambda, B, Mat);
    result = disk_homotopy_solver(U_init, U0, B, Mat, res_fn, jac_fn, opts);
end
```

**Backward compatibility**: `disk_ma_solver`'s public signature `(U_init, U0, lambda, B, Mat, opts)` is unchanged; every Phase 2a / 2b caller (`disk_lambda_sweep`, `phase2_ma_multisolve_demo`, all smoke tests) is unaffected. The Phase 2a `test_disk_ma_solver` suite is re-run as a regression gate during Phase 3.

**New tests**:

- `test_disk_homotopy_solver.m`: a synthetic linear problem `F(U) = U − target`, Jacobian = I. Newton converges in 1 step at every t-level; the homotopy walks from t=1 to t=0 and the final U equals the target. This isolates the solver from any LE/MA-specific residual.
- `test_disk_le_solver.m`: smoke test at λ = 0.1 (well below λ_1) starting from `U_init = U0 = parab_neg`; assert `result.success && result.residual_history(end) < 1e-7`. Numerical accuracy of the recovered solution is left to the Phase 3 demo.

## D. Linear bifurcation tangent helper

**Theory**. For LE p = 3 on B(0,1) Dirichlet, every Dirichlet eigenvalue `λ_k` is a pitchfork bifurcation point of the trivial branch `u ≡ 0`. The Crandall-Rabinowitz tangent for `λ < λ_k`, `λ_k − λ` small, is

```
u(r, θ; λ)  ≈  ± a_k(λ) · φ_k(r, θ)  +  O((λ_k − λ)^{3/2})

a_k(λ) = sqrt( (λ_k − λ) / γ_k )
γ_k    = λ_k · ∫_B  φ_k⁴  dA   /   ∫_B  φ_k²  dA
```

with `φ_k` the k-th Dirichlet eigenfunction `−Δφ_k = λ_k φ_k`, `φ_k|∂B = 0`.

If we use polar quadrature with weights `w_quad(q) = B.wtx(i)·B.wty·B.rtx(i)` (consistent with Phase 2a) and L²-normalise φ_k so that `Σ_q w_quad(q) (E φ_k)_q² = 1`, then `γ_k = λ_k · Σ_q w_quad(q) (E φ_k)_q⁴` and `‖u‖_{L²} = a_k`.

**New file**: `disk_u0_anchor/lane_emden/disk_le_tangent_predict.m`.

Signature: `pred = disk_le_tangent_predict(B, Mat, k_target, lambda)`.

- `k_target` — index (1-based) into the O(2)-symmetric subset of Dirichlet eigenvectors (i.e. `k_target = 1` means "first k=0 mode", `k_target = 3` means "third k=0 mode" — same indexing used by `disk_anchor_gallery`).
- `lambda` — LE parameter at which to evaluate the tangent; must be strictly less than `λ_{k_target}`.

Return struct fields:

- `lambda_k`        — the bifurcation point `λ_{k_target}`
- `phi_k_U`         — L²-normalised eigenvector (size dim × 1)
- `gamma_k`         — γ_k as above
- `a_k_amplitude`   — `sqrt((lambda_k − lambda) / gamma_k)`
- `u_grid_inf_norm` — `a_k_amplitude * max_q |E·phi_k_U|`
- `u_grid_l2_norm`  — `a_k_amplitude` (because phi_k_U is L²-normalised)

**Implementation**:

1. `[lambdas, vectors] = disk_laplace_eig(B, Mat, n_eig_request)` with `n_eig_request = 2*(N+5)` capped at `dim`.
2. Filter to O(2)-symmetric eigenvectors using the same predicate as `disk_anchor_gallery` (sin and cos block ℓ∞ norms < 1e-8 of the full-vector ℓ∞).
3. If `numel(k0_indices) < k_target`, error.
4. `phi_k_U = vectors(:, k0_indices(k_target))`, normalised so `Σ_q w_quad·(E·phi_k_U)² = 1`.
5. `gamma_k = lambdas(k0_indices(k_target)) * Σ_q w_quad·(E·phi_k_U).^4`.
6. If `lambda >= lambdas(k0_indices(k_target))`, error with explicit message ("λ must be below the bifurcation point for the tangent expansion").
7. Compute `a_k_amplitude` and the two grid norms.

**Tests**:

- `gamma_1` against a reference value computed via MATLAB's `integral` on a manual quadrature of `J_0(j_1·r)^4` (with proper normalisation), tolerance 1e-6.
- `a_k_amplitude` is real and positive when `lambda < lambda_k`.
- `lambda > lambda_k` raises `disk_le_tangent_predict:lambdaAboveBifurcation`.
- Sanity: at `lambda = lambda_k − 0.01·lambda_k`, `u_grid_l2_norm = sqrt(0.01·lambda_k / gamma_k)` matches `a_k_amplitude` exactly.

## E. Anchors (reuse from Phase 2b)

`disk_anchor_gallery(B, Mat)` — already implemented in Phase 2b — returns the same five anchors used here unchanged: `flat`, `parab_neg`, `parab_pos`, `eig1_neg`, `eig3_neg`. Inf-norm-1 normalisation and the "negative-at-the-origin" sign convention are both preserved.

**Expected branch / anchor mapping**:

| Run | λ | Expected branches reached | Anchor → branch |
|---|---|---|---|
| Run 1 | `0.95 · λ_1 ≈ 5.4940` | `0`, `+u_1`, `−u_1` | `flat → 0`; `parab_pos → +u_1`; `parab_neg, eig1_neg → −u_1` |
| Run 3 | `0.95 · λ_3 ≈ 25.0566` | `0`, `±u_1`, `±u_3` (subset) | `eig3_neg → ±u_3`; `parab_neg, parab_pos, eig1_neg → ±u_1`; `flat → 0` |

Sign explanation (easy to miss):

- `eig1_neg` is `−φ_1 / max|φ_1|` (sign flip applied by `disk_anchor_gallery` so the origin value is negative); its u0-anchor homotopy lands on the branch with the same sign at the origin → `−u_1`.
- `parab_pos = +(1−r²)/max` is positive at the origin → reaches `+u_1`.
- `flat = 0` keeps `u ≡ 0` along the entire homotopy (the trivial branch is a valid LE solution).

→ Run 1 expects three clusters: `{0}`, `{parab_pos} = +u_1`, `{parab_neg, eig1_neg} = −u_1`. The two non-trivial clusters are matched to ±u_1 tangent predictions.

**LE accept-rule adaptation**. Phase 2b's `disk_branch_cluster` accepts a cluster when its representative has `convexity.min_eig ≥ −1e-8` AND `final_residual ≤ 1e-8` AND `success`. LE solutions are **not** required convex — the LE accept rule is

```
le_accepted == rep.success && rep.final_residual <= 1e-8
```

Implementation: extend `disk_branch_cluster` with an optional 5-th parameter `accept_fn`. Default value implements the current MA convexity rule (so all Phase 2b tests continue to pass unchanged). LE callers pass an LE rule function handle.

```matlab
function clusters = disk_branch_cluster(anchor_results, B, Mat, threshold, accept_fn)
    if nargin < 5 || isempty(accept_fn)
        accept_fn = @(rep, cv) (cv.min_eig >= -1e-8) ...
                            && rep.final_residual <= 1e-8 ...
                            && rep.success;
    end
    % … existing single-link logic, calling accept_fn(rep, cv) instead of inline
```

## F. Two-run protocol and output format

**Two runs, same configuration except for λ**. Default config: `N = 20, M = 20`, the 5-anchor gallery, `disk_le_solver`, Newton tol 1e-10, max iter 25, t-homotopy n_steps = 20, max_halvings = 6.

| Run id  | λ value             | Output sub-directory |
|---------|---------------------|----------------------|
| `run_1` | `0.95 · λ_1` ≈ 5.4940 | `output/disk_phase3_le_baseline/<run_label>/run_1_lambda_near_lambda1/` |
| `run_3` | `0.95 · λ_3` ≈ 25.0566 | `output/disk_phase3_le_baseline/<run_label>/run_3_lambda_near_lambda3/` |

`run_label` defaults to `<YYYY-MM-DD-HHMMSS>`; can be overridden via `options.run_label`. The actual values of `λ_1, λ_3` are computed at run time from `disk_laplace_eig`, not hard-coded.

**Per-run pipeline** (Phase 2b output stack, with two changes only):

1. Build `gallery = disk_anchor_gallery(B, Mat)`.
2. For each anchor: `result = disk_le_solver(g.U0, g.U0, lambda_run, B, Mat, opts)`.
3. Build `anchor_results` array (same struct shape as Phase 2b: `label, success, U_final, final_residual, l2_norm, min_hessian_eig, symmetry, cluster_id, failure_reason, history`).
4. `clusters = disk_branch_cluster(anchor_results, B, Mat, 1e-3, le_accept_fn)`.
5. `pred_pos_k = disk_le_tangent_predict(B, Mat, k_target, lambda_run)` for `k_target ∈ {1, 3}` (compute both predictions for both runs — closer-bifurcation prediction goes into the "matched" column for that run).
6. `[matched_branch, rel_err_l2, rel_err_inf] = disk_le_match_to_tangent(clusters, predictions)`.
7. Write `summary.md` + `history.csv` via `disk_output_writer` extended with an optional `extra_section` markdown string. The Phase 2b `lambda_sweep.png` is **not** emitted for Phase 3 runs (no λ-sweep here). Instead the demo writes a `anchor_residual_curves.png` separately — one line per anchor showing residual vs t.
8. For each accepted cluster: `disk_polar_plot(rep_U, B, Mat, run_dir/branch_<id>.png)`.

**Tangent comparison section** appended to each per-run `summary.md`:

```
## Tangent prediction comparison

Bifurcation points used:
  λ_1 = <value>   (1st O(2)-symmetric Dirichlet eigenvalue)
  λ_3 = <value>   (3rd O(2)-symmetric Dirichlet eigenvalue)

| cluster_id | members | l2_norm_us | inf_norm_us | symmetry | accepted | matched_branch | tangent_l2 | tangent_inf | rel_err_l2 | rel_err_inf |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 1 | flat | 0.000 | 0.000 | radial | true | trivial | 0.000 | 0.000 | n/a | n/a |
| 2 | parab_pos | 0.832 | 1.847 | radial | true | +u_1 | 0.812 | 1.812 | 2.4% | 1.9% |
| 3 | parab_neg, eig1_neg | 0.832 | 1.847 | radial | true | -u_1 | 0.812 | 1.812 | 2.4% | 1.9% |
```

**Combined report** at `output/disk_phase3_le_baseline/<run_label>/report.md`:

- One section per run summarising its `summary.md` cluster table (just the matched-branch + relative-error columns).
- Final conclusion line:

  `Phase 3 baseline summary: u0-anchor recovered K_1 ±u_1 branches at λ ≈ <run_1 λ> (rel.err.inf ≤ <max>%), and K_3 ±u_3 branches at λ ≈ <run_3 λ> (rel.err.inf ≤ <max>%).`

**`history.csv`**: per-anchor t-level rows, same as Phase 2b, with one new leading column `run_id` taking values `'run_1'` / `'run_3'` so the two runs' histories can live side-by-side after concatenation.

### F.helpers

- `disk_le_match_to_tangent(clusters, predictions) → [matched_branch_array, rel_err_l2_array, rel_err_inf_array]`
  - `predictions` is a struct array with fields `{label, u_grid_inf_norm, u_grid_l2_norm}`. The Phase 3 demo passes 5 predictions: `trivial` (zeros), `+u_1`, `-u_1`, `+u_3`, `-u_3`. ±u_k entries share `u_grid_*_norm` from `disk_le_tangent_predict` and differ only in label.
  - For each accepted cluster, walk the predictions, compute `|inf_norm_us − tangent_inf| / tangent_inf` (skip prediction if `tangent_inf = 0` and our cluster `inf_norm_us > 1e-6`); pick the prediction with the smallest such ratio. If all predictions yield ratio > 0.5, the cluster is `matched_branch = 'unmatched'` and the rel. errors are NaN.
  - Sign disambiguation between `+u_k` and `-u_k`: predictions have identical norms; we pick by sign of `Mat.E · cluster.representative_U` at `r ≈ 0` (smallest Gauss r-node, k=1). Positive → `+u_k`; negative → `-u_k`.

- `disk_le_report_writer(per_run_summaries, output_dir)`
  - `per_run_summaries` is a 1×2 cell of structs holding everything needed for the combined report (tangent comparison rows + run metadata).
  - Writes `report.md` with two cluster tables and the conclusion line.

- `disk_output_writer` extended:
  - New optional 6th parameter `extra_section` (default `''`). When non-empty, written verbatim as the last section of `summary.md` before the conclusion line. Phase 2b callers pass `''` (no behaviour change); Phase 3 demo passes the tangent comparison markdown.
  - New optional 7th parameter `emit_lambda_sweep_png` (default `true`). When `false`, the writer skips the `lambda_sweep.png` artifact. Phase 3 callers pass `false` because they have no λ-sweep to plot; instead the Phase 3 demo writes `anchor_residual_curves.png` separately (residual-vs-t curves, one line per anchor).
  - No other changes to `disk_output_writer`. Phase 2b callers (with default values for both new optional parameters) get identical behaviour.

### F.tests

- `test_disk_le_match_to_tangent.m`: hand-craft 3 clusters (trivial, +u_1, -u_1) and 5 predictions; verify matching is correct and rel.errs are within tolerance; verify the unmatched fallback when a cluster's norm is far from any prediction.
- `test_disk_le_report_writer.m`: hand-craft 2 per_run_summaries; verify `report.md` exists, contains "Phase 3 baseline summary:", contains both run-id labels, and the cluster tables are not empty.
- `test_phase3_baseline_compare_demo.m`: end-to-end smoke at `(N = 10, M = 3, max λ_3 may not be reachable at this resolution — see note)`; verify both run subdirectories exist; verify each contains `summary.md` and at least one `branch_*.png`; verify the combined `report.md` exists; verify "Phase 3 baseline summary:" appears.

  **Smoke-test note**: at `(N=10, M=3)` we have only `N=10` k=0 modes, so `disk_anchor_gallery` builds successfully, but the third O(2)-symmetric eigenvalue may have a different value than at production resolution. The smoke test does not assert on numerical accuracy — only on artifact presence and demo completion.

## G. File changes summary

**New** (8 new source files including the demo + 8 test files):

```
disk_u0_anchor/
├── lane_emden/                                (new sub-directory)
│   ├── disk_le_residual.m
│   ├── disk_le_jacobian.m
│   ├── disk_le_solver.m                       (thin wrapper)
│   ├── disk_le_tangent_predict.m
│   └── disk_le_match_to_tangent.m
├── monge_ampere/
│   └── disk_homotopy_solver.m                 (new — generic solver)
├── io/
│   └── disk_le_report_writer.m
├── demos/
│   └── phase3_baseline_compare_demo.m
└── tests/
    ├── test_disk_le_residual.m
    ├── test_disk_le_jacobian.m
    ├── test_disk_homotopy_solver.m
    ├── test_disk_le_solver.m
    ├── test_disk_le_tangent_predict.m
    ├── test_disk_le_match_to_tangent.m
    ├── test_disk_le_report_writer.m
    └── test_phase3_baseline_compare_demo.m
```

**Modified** (4 files, all additively or via thin-wrapper refactor):

- `disk_u0_anchor/monge_ampere/disk_ma_solver.m` — body shrunk to ~5 lines; signature unchanged. Logic moved to `disk_homotopy_solver.m`.
- `disk_u0_anchor/diagnostics/disk_branch_cluster.m` — gain optional 5th parameter `accept_fn`; default reproduces Phase 2b MA convexity rule.
- `disk_u0_anchor/io/disk_output_writer.m` — gain optional 6th parameter `extra_section` (default `''`) and 7th parameter `emit_lambda_sweep_png` (default `true`).
- `disk_u0_anchor/tests/run_all_tests.m` — add `addpath(fullfile(disk_root, 'lane_emden'))`.

**Untouched**: every Phase 1, Phase 2a, and Phase 2b file not listed above. The Phase 2b 5-anchor gallery is reused verbatim. All existing tests must continue to pass under `run_all_tests` as a regression gate.

## H. Out of scope (for this addendum)

- **Wrapping or running Li-Wang's `amd*.m` scripts** — Q1 brainstorming chose the analytic-tangent baseline over the literal-comparison option.
- **Manually transcribing numerical tables from Li & Wang 2013** — Q5 chose the analytic CR formula over hand-entered paper data.
- **Lane-Emden p ≠ 3** — main spec §2 non-goal; quintic, sublinear, weighted variants are out.
- **Multi-λ sweep within Phase 3** — Phase 2b's λ-sweep machinery is not invoked here; Phase 3 has two fixed λ values close to λ_1 and λ_3.
- **Non-radial branch detection** — the 5-anchor gallery is radial-biased; non-radial branches are reported only if a cluster happens to land on one (signalled by `disk_symmetry_class` returning `'non_radial'`).
- **Phase 4 / paper-writing workflow** — separate plan, post-Phase-3.

## I. Change log

- 2026-04-25 v0.1 — initial draft, approved in brainstorming session on this date.
