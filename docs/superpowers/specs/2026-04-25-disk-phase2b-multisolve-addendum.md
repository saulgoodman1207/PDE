# Phase 2b Multi-Solve Addendum — to the u0-anchor Disk Design

*Date*: 2026-04-25
*Author*: msi + Claude brainstorming session
*Status*: approved
*Scope*: technical addendum to `2026-04-14-u0-anchor-disk-design.md` §7.2 P2.4–P2.6, fixing the gallery / sweep / clustering / output decisions that the main spec deliberately left to implementation time.

## A. Purpose and scope

The main u0-anchor disk spec (§7.2 P2.4–P2.6) outlined the multi-solve demo in five points (anchor gallery, λ-sweep, multi-anchor run at λ*, distinct-branch criteria, output triplet) but left the operational details — exactly which anchors, which λ values, which inner products, which evaluation set, which output layout — to Phase 2b implementation time.

This addendum pins those down so the implementation plan can be written against a fixed brief.

This document does **not** modify any other section of the main spec, and it does **not** modify Phase 2a's `B` or `Mat` field sets. Everything Phase 2b adds lives under new sub-directories (`anchors/`, `diagnostics/`, `io/`, `demos/`); Phase 1 and Phase 2a files are untouched.

## B. Anchor gallery (P2.4)

Five anchors. Each is represented as a spectral coefficient vector `U0` of length `dim = 2M(N-1) + N`.

**Amplitude convention**: every non-trivial anchor is rescaled so that `max_q |Mat.E · U0| = 1` on the polar tensor grid. Rationale: the paraboloid baseline `−(1−r²)` has grid inf-norm 1; matching all anchors to that scale prevents the homotopy from being dominated either by an over-large anchor (Newton's first step too long when t is near 1) or an under-scaled one (anchor term `t·(u−u0)` drowned by the MA term during the t→0 ramp).

| # | label       | construction |
|---|-------------|--------------|
| 1 | `flat`      | `U0 = 0`. (Trivial anchor; no rescaling.) |
| 2 | `parab_neg` | least-squares fit of `−(1−r²)` against `Mat.E`; analytically lies in the φ-block (k=0) sub-space. Inf-norm already 1 by construction. |
| 3 | `parab_pos` | least-squares fit of `+(1−r²)` (sign-flipped `parab_neg`). |
| 4 | `eig1_neg`  | first O(2)-symmetric Dirichlet eigenvector from `disk_laplace_eig`; sign chosen so the value at the origin is negative; rescaled to grid inf-norm 1. |
| 5 | `eig3_neg`  | third O(2)-symmetric Dirichlet eigenvector; same sign + scale convention. |

**O(2)-symmetric filter**: `disk_laplace_eig`'s eigenvectors include sin/cos doublets for k ≥ 1 modes. An eigenvector is O(2)-symmetric (k = 0) iff its sin- and cos-block coefficients are all zero — i.e. only the φ segment is non-trivial. The filter walks the eigenvector list, picks the eigenvectors satisfying that condition, sorts by eigenvalue, and returns the 1st and 3rd (the 2nd and higher k=0 modes are skipped to give a wider radial-frequency spread between the two seed modes).

**Origin sign convention**: for k=0 eigenvectors, the value at the origin is `Σ_j U(j) · φ_j(0)`. Compute this scalar; if positive, multiply `U0` by `-1` so the anchor is "negative at the origin", matching the paraboloid convention.

**Implementation**: `disk_anchor_gallery(B, Mat) → cell array of {label, U0}`.

## C. λ-sweep protocol (P2.5 steps 1–3)

**Grid**: `λ_grid = [0.1, 0.3, 1, 3, 6, 10, 14, 20]` (8 log-spaced points).

**Anchor**: `parab_neg` for the entire sweep. Rationale: it is the most "convex-like" anchor and is expected to converge over the broadest λ range, giving a stable backbone curve.

**Procedure**: for each `λ_i`, call

```
disk_ma_solver(U_init = U0_parab_neg,
               U0     = U0_parab_neg,
               lambda = λ_i,
               B, Mat, opts)
```

Record one row per λ:
`lambda, success, final_residual, l2_norm_u, min_hessian_eig, max_hessian_eig, indef_ratio, total_newton_iters, cpu_seconds`.

**Automatic λ\* selection rule**: choose the smallest `λ` in `λ_grid` such that
1. `success == true`
2. `final_residual ≤ 1e-8`
3. `min_hessian_eig ≥ −1e-8` (solution still convex)
4. *at least one* λ value adjacent to it in `λ_grid` also satisfies (1)–(3) (avoids selecting a fold-edge point)

**Manual override**: the demo accepts `options.lambda_star_override`. When set, automatic selection is bypassed and the override value is used directly. This makes the demo reproducible across reruns and lets the paper pin a specific λ\* permanently once chosen.

**Implementation**: `disk_lambda_sweep(λ_grid, U0_anchor, B, Mat, opts) → table of sweep rows`.

## D. L² distance metric

Single helper: `disk_l2_distance(U_A, U_B, B, Mat) → scalar`.

```
d²(A, B) = Σ_q  w_quad(q) · ((Mat.E · (U_A − U_B))_q)²

w_quad(q) = B.wtx(i) · B.wty · B.rtx(i),    q = (i-1)(4M+1) + k
```

Returns `sqrt(d²)`. Same `w_quad` formula as `disk_ma_residual` (Phase 2a); no duplicate definition allowed — both call sites compute it identically inline (this is acceptable; it is a 4-line loop with no logic).

**Tests**:

- Identical inputs → distance 0.
- `U_A = 0`, `U_B` = LS fit of `(1−r²)` → numerical match against analytic
  `∫₀¹ ∫₀^{2π} (1−r²)² · r dθ dr = π/3`
  to tolerance `1e-10`.
- Triangle inequality: `d(A,C) ≤ d(A,B) + d(B,C)` on three random `U` vectors (sanity, not a proof).

## E. Convexity check

Single helper: `disk_convexity_check(U, Mat) → struct(min_eig, max_eig, indef_ratio)`.

At each Gauss-Legendre tensor-grid node `q` the 2×2 Hessian
`H(q) = [u_xx(q), u_xy(q); u_xy(q), u_yy(q)]`
has closed-form eigenvalues:

```
trace(q) = (Mat.D_xx + Mat.D_yy) · U   evaluated at q
disc(q)  = sqrt( ((Mat.D_xx − Mat.D_yy) · U)_q² + 4 · ((Mat.D_xy · U)_q)² )
λ_min(q) = (trace(q) − disc(q)) / 2
λ_max(q) = (trace(q) + disc(q)) / 2
```

Returned fields:
- `min_eig    = min over q of λ_min(q)`. Used for the P2.6 convexity gate (`min_eig ≥ −1e-8`).
- `max_eig    = max over q of λ_max(q)`. Reported for the spectrum upper bound.
- `indef_ratio = #{q : λ_min(q) < −1e-8 AND λ_max(q) > 1e-8} / Q`. Fraction of nodes where the Hessian is indefinite; useful for the paper figures.

**No special r=0 treatment.** Smallest Gauss node is `r ≈ 0.003` at `N = 20`; continuity of the Hessian guarantees a nearby-node alarm if anything pathological happens at the origin (decision in Q4).

**Tests** (LS-fit each target on the (N=20, M=10) basis, then verify):
- `u = (x² + y²) / 2` → `min_eig ≈ max_eig ≈ 1` (tol 1e-6)
- `u = x²` → `min_eig ≈ 0`, `max_eig ≈ 2`, `indef_ratio ≈ 0`
- `u = x² − y²` → `min_eig ≈ −2`, `max_eig ≈ 2`, `indef_ratio ≈ 1`

## F. Branch clustering

Five anchors → at most five `U_final` (subset that converged). Cluster them into K distinct branches by single-link clustering on §D's L² distance with threshold `1e-3` (taken from main-spec §7.2 P2.6).

**Helper**: `disk_branch_cluster(anchor_results, B, Mat, threshold) → cell array of cluster structs`.

Each cluster struct contains:
- `representative_U` — the cluster member with smallest `final_residual`.
- `member_anchors` — cell array of anchor labels in the cluster.
- `intra_cluster_max_dist` — maximum pairwise L² inside the cluster (≤ threshold by construction).
- `convexity` — `disk_convexity_check(representative_U, Mat)`.
- `l2_norm` — `sqrt(Σ_q w_quad · (Mat.E · representative_U)_q²)`.
- `symmetry` — `disk_symmetry_class(representative_U, B)`.
- `accepted` — boolean: `true` iff `convexity.min_eig ≥ −1e-8` AND representative's `final_residual ≤ 1e-8`.

**Single-link implementation**: build the 5×5 distance matrix; union-find merges any pair `(i, j)` with `d(i, j) ≤ threshold`.

**Phase 2b acceptance gate**: `#{accepted clusters} ≥ 2` (matches main-spec §7.2 P2 acceptance).

**Tests**:
- Five identical `U` → 1 cluster.
- Five mutually-distant random `U` → 5 clusters.
- A–B distance < threshold; A–C distance > threshold; B–C distance < threshold → all three merge into 1 cluster (single-link transitive closure).

## G. Symmetry classification (minimal)

Single helper: `disk_symmetry_class(U, B) → string`, returning `'radial'` or `'non_radial'`.

**Decision rule**:

```
energy_total      = Σ_a  U(a)²                                    (over all dim entries)
energy_nonradial  = Σ_a  U(a)²  for a in (sin segment ∪ cos segment)

class = 'radial'     if energy_nonradial / max(energy_total, eps) < 1e-6
        'non_radial' otherwise
```

(Equivalently: a vector is `'radial'` iff all its k≥1 mode coefficients are at noise level relative to its φ-block coefficients.)

**Rationale for not going finer**: the Phase 2b acceptance gate is "≥ 2 distinct convex solutions"; finer subgroup classification (Z₂, Z₄, etc.) is not required for that gate. Main spec §10 explicitly notes that both branches are *expected* to be radially symmetric. Phase 2b only needs to flag the surprise case ("a non-radial branch appeared") — a single-bit classification suffices. Finer classification, if needed, lives in a future addendum or paper-revision pass.

**Tests**:
- `U = U0_parab_neg` (LS-fit of `−(1−r²)`, lives in φ-block) → `'radial'`.
- `U = e_a` for `a` in cos(2θ) segment → `'non_radial'`.
- `U = U0_parab_neg + 1e-4 · e_{cos2}` → `'non_radial'` (above threshold).
- `U = U0_parab_neg + 1e-8 · e_{cos2}` → `'radial'` (noise floor).

## H. Output format and helpers (P2.5)

Output directory: `output/disk_phase2b_multisolve/<run_label>/` where `<run_label>` is `<YYYY-MM-DD-HHMMSS>` by default, or user-supplied via `options.run_label`.

Three artifacts, written by `disk_output_writer.m`:

### H.1 `summary.md`

In order:

1. **Run metadata**: `N`, `M`, automatic vs override λ\*, λ\* value, Newton tolerance, max homotopy steps, total CPU seconds, git short hash (via `git rev-parse --short HEAD`).
2. **λ-sweep table** (Markdown). Columns:
   `lambda | success | final_residual | l2_norm | min_hessian_eig | max_hessian_eig | indef_ratio | newton_iters | cpu_seconds`.
   The selected λ\* row is annotated (e.g. with a trailing `← λ*`).
3. **Per-anchor results table** at λ\*. Columns:
   `anchor_label | success | final_residual | l2_norm | min_hessian_eig | symmetry | cluster_id | failure_reason`.
4. **Cluster table**. Columns:
   `cluster_id | member_anchors | l2_norm_rep | min_hessian_eig_rep | symmetry | accepted`.
5. **Conclusion line**:
   `Phase 2b acceptance: K accepted convex branches at λ* = <value>.`

### H.2 `history.csv`

One row per `(anchor, t-level)` pair. Columns:
`anchor_label, lambda, t, residual, newton_iters, l2_norm_at_t, min_hessian_eig_at_t, max_hessian_eig_at_t, indef_ratio_at_t`.

This includes every level visited by the homotopy (including failed levels and step-halving retries — flagged via the residual column being above `opts.newton.tol`).

### H.3 PNG

- `lambda_sweep.png`: x = `lambda` (log axis), left y = `l2_norm`, right y = `min_hessian_eig`. Dashed vertical line at λ\*. One line plot, two y-axes.
- `branch_<cluster_id>.png`: one per accepted cluster. 3D surface plot of the representative solution rendered via `disk_polar_plot`.

### H.4 Helpers

**`disk_polar_plot(U, B, Mat, output_path)`**: take `Mat.E · U` reshaped to `(N+1) × (4M+1)`, interpolate via `interp2` onto a Cartesian `[-1, 1]²` grid (default 100 × 100), mask points with `x² + y² > 1`, render via `surf` with `view(3)`, save PNG to `output_path`. Style follows `liwang_reference/ht.m`'s polar→Cartesian approach but is a self-contained function (testable).

**`disk_output_writer(run_metadata, sweep_table, anchor_results, clusters, output_dir)`**: writes the three text artifacts (`summary.md` + `history.csv`) and the `lambda_sweep.png`. The per-cluster PNGs are written by the demo orchestrator after clustering, not by this writer.

### H.6 Demo orchestrator role

`phase2_ma_multisolve_demo.m` is intentionally a thin orchestrator with no novel logic, so no separate "multi-anchor solver" helper is introduced. Its body in pseudocode:

1. Build `B = disk_basis_build(N, M)`, `Mat = disk_matrices(B)`.
2. `gallery = disk_anchor_gallery(B, Mat)` (§B).
3. `sweep = disk_lambda_sweep(λ_grid, gallery.parab_neg.U0, B, Mat, opts)` (§C).
4. Pick `λ*` (auto rule from §C, or `options.lambda_star_override`).
5. **Inline loop** over `gallery`: for each anchor `g`, call `disk_ma_solver(g.U0, g.U0, λ*, B, Mat, opts)`; collect results into `anchor_results` array.
6. `clusters = disk_branch_cluster(anchor_results, B, Mat, 1e-3)` (§F).
7. `disk_output_writer(run_metadata, sweep, anchor_results, clusters, output_dir)`.
8. For each accepted cluster, `disk_polar_plot(cluster.representative_U, B, Mat, output_dir/branch_<id>.png)`.

### H.5 Tests (lightweight; mostly I/O sanity)

- `disk_polar_plot`: render `U = U0_parab_neg`; check the output PNG exists and has nonzero size. No pixel diffing.
- `disk_output_writer`: pass hand-crafted metadata + a 2-row sweep_table + a 1-cluster anchor_results; after writing, read back `summary.md` via `fileread` and regex-match the expected anchor labels and the conclusion line; read back `history.csv` via `readtable` and verify the column count and row count.

## I. File changes summary

**New** (10 source files + 8 test files + 1 demo):

```
disk_u0_anchor/
├── anchors/
│   └── disk_anchor_gallery.m           (§B)
├── diagnostics/
│   ├── disk_l2_distance.m              (§D)
│   ├── disk_convexity_check.m          (§E)
│   ├── disk_branch_cluster.m           (§F)
│   └── disk_symmetry_class.m           (§G)
├── monge_ampere/
│   └── disk_lambda_sweep.m             (§C)
├── io/
│   ├── disk_polar_plot.m               (§H.4)
│   └── disk_output_writer.m            (§H.4)
├── demos/
│   └── phase2_ma_multisolve_demo.m     (§C + §F + §H orchestrator)
└── tests/
    ├── test_disk_anchor_gallery.m
    ├── test_disk_l2_distance.m
    ├── test_disk_convexity_check.m
    ├── test_disk_branch_cluster.m
    ├── test_disk_symmetry_class.m
    ├── test_disk_lambda_sweep.m
    ├── test_disk_polar_plot.m
    └── test_disk_output_writer.m
```

**Modified**:

- `disk_u0_anchor/tests/run_all_tests.m` — extend `addpath` list with `anchors/`, `diagnostics/`, `io/`, `demos/`.

**Untouched**:

- All Phase 1 files (basis, helpers, laplacian, existing tests).
- All Phase 2a files (`disk_basis_build`, `disk_matrices`, `monge_ampere/disk_ma_residual`, `monge_ampere/disk_ma_jacobian`, `monge_ampere/disk_ma_solver`, their helpers and tests).
- The Phase 2 Hessian addendum's `B` and `Mat` field sets are frozen.

## J. Out of scope (for this addendum)

- **Non-radial branch exploration** — main-spec §10 stretch goal; Phase 2b only flags non-radial branches if they appear, but does not seed any non-radial anchors.
- **Cartesian-resampled Hessian colour maps** — §E decision A excludes this; the spectrum diagnostics live on the polar tensor grid.
- **Subgroup symmetry classification** (O(2), Z₂, Z₄, …) — §G is binary radial / non_radial only.
- **λ-continuation with adaptive step (instead of grid sampling)** — §C decision B excludes this.
- **Phase 3 baseline comparison** (Li-Wang bifurcation vs u0-anchor on Lane-Emden) — main-spec §7.2 Phase 3, separate plan.

## K. Change log

- 2026-04-25 v0.1 — initial draft, approved in brainstorming session on this date.
