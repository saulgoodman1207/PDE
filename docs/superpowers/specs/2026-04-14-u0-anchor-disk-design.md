# u0-anchor Homotopy on the Unit Disk: Design Spec

*Date*: 2026-04-14
*Author*: msi + Claude brainstorming session
*Status*: draft, pending user review

## 1. Goal

Port the u0-anchor homotopy method from the square (0,1)² to the unit disk
B(0,1) ⊂ ℝ², so that it can produce **multiple distinct convex solutions** of
the Monge-Ampère equation

```
det(D² u) = λ (1 + u⁴),   u|∂B = 0
```

on a domain that satisfies **all** hypotheses of Wang (1992) Theorem 5.1
(strictly convex Ω, f ≥ f₀ > 0, zero Dirichlet data, ±u symmetry).

The paper needs at least one concrete λ value at which u0-anchor, seeded by
different anchor functions u₀, returns ≥ 2 different convex solutions. This
is the core empirical claim the disk-domain work is meant to support.

## 2. Non-goals

* We are **not** refactoring the existing square-domain solver
  (`u0_anchor_monge_ampere_homotopy_demo.m`). That file is treated as read-only
  reference material.
* We are **not** attempting a domain-agnostic kernel that both the square and
  the disk can plug into. Square and disk code bases stay independent.
* We are **not** tackling fully non-symmetric branches in the first
  Monge-Ampère pass; non-radial branches are a stretch goal after the radial
  multiplicity is confirmed.
* We are **not** re-deriving the theoretical multiplicity result. Wang (1992)
  Theorem 5.1 is taken as given; our role is empirical verification.

## 3. Background

### 3.1 Why the disk

`det(D²u) = λ(1+u⁴)` on the unit square has only a single convex solution
(confirmed numerically in the current multi-u0 sweep work) because the square
is not strictly convex. Wang's Theorem 5.1 is inapplicable. Moving to the
unit disk restores strict convexity and, with ±u symmetry of the right-hand
side, is expected to give at least two distinct convex solutions for small λ.

### 3.2 Reference methodology: Li-Wang 2013

Li & Wang, *Pseudospectral methods for computing the multiple solutions of
the Lane-Emden equation*, JCP 255 (2013), provides the exact disk spectral
infrastructure we need:

* **Basis** (Shen 1997 III / Fourier-Legendre pseudospectral, paper §3.2
  notation):
  - k = 0 angular mode: radial basis `φ_j(r) = L_j(r) − L_{j+1}(r)`,
    j = 0, …, N − 1. Vanishes at r = 1 only (no pole constraint needed for
    a purely radial term).
  - k ≥ 1 angular modes (`sin kθ`, `cos kθ`): radial basis
    `ψ_j(r) = L_j(r) − L_{j+2}(r)`, j = 0, …, N − 2. Vanishes at both r = 0
    and r = 1, which implicitly enforces the pole condition for non-axisymmetric
    modes.
  - The Li-Wang reference MATLAB code names these the opposite way: its
    `psi1` is our `φ` (paper's φ), and its `psi` is our `ψ` (paper's ψ).
    We follow the paper; cross-reference notes live in module header
    comments where relevant.
* **Closed-form sparse matrices** (eqs. 3.4–3.9 of the paper, also implemented
  verbatim in `amd.m` lines 22–76): A, A1, B, C, C1 encode the r-weighted
  inner products needed for the Laplacian on the disk.
* **Bifurcation + continuation algorithm** for multiple Lane-Emden solutions
  (§3.1). We will use this as a baseline to compare against u0-anchor.

The reference MATLAB code shipped with the paper lives at
`C:/Users/msi/Desktop/scodex/liwang/` and includes `r_jacobi.m`, `gauss.m`,
`amd.m` (disk, n=10, m=12), `amd_gj.m` (n=20, m=30), `amd_gj2.m`,
`amd_gjf.m` (square — not relevant for the disk work), and `ht.m` (polar
plot helper).

### 3.3 What the Li-Wang code gives us vs. what we still have to build

Can be reused or ported nearly verbatim:

* `r_jacobi.m`, `gauss.m` — Gauss-Legendre quadrature generators.
* Matrix formulas for A, A1, B, C, C1 (lines 22–76 of `amd.m`).
* The eigenvalue-assembly loop for the Laplacian (lines 78–125 of `amd.m`) —
  direct "ground truth" for our Phase 1 validation.
* `ht.m` — polar → Cartesian interpolation + mesh for plotting.

Must be reimplemented from scratch:

* Anything Hessian-related (Monge-Ampère has no counterpart in the paper).
* Our own t-homotopy driver (u0-anchor, not ε-bifurcation).
* Vectorized quadrature (Li-Wang quadrature loops are 4–6 deep and are not
  usable at production resolutions).
* Function-based decomposition (Li-Wang is all top-level scripts).

## 4. Top-level design decisions (already agreed)

| Decision | Choice |
|----------|--------|
| Primary goal | **B**: demonstrate u0-anchor on the disk for MA |
| Symmetry | Full 2D polar (not radial-only from the start) |
| Code location | **A**: new independent files, no refactor of square solver |
| Pole regularization | **D**: Li-Wang / Shen 1997 III basis (`ψ_j`, `φ_j`) |
| Phased plan | **B**: Lane-Emden validation → MA extension → baseline |
| Li-Wang code reuse | **A+C mix**: keep original code read-only as reference;
our new code is an independent, function-based, vectorized reimplementation |

## 5. Architecture and file layout

New code sits under two roots:

```
research_u0_multisolve/
├── liwang_reference/          # NEW — verbatim copy of Li-Wang 2013 code
│   ├── amd.m                  # (read-only, for cross-check and baseline)
│   ├── amd_gj.m
│   ├── amd_gj2.m
│   ├── amd_gjf.m              # (square — kept but unused for disk work)
│   ├── gauss.m
│   ├── r_jacobi.m
│   └── ht.m
└── scripts/
    └── (existing square sweep scripts stay here)

disk_u0_anchor/                # NEW — our disk solver
├── basis/
│   ├── disk_basis_build.m     # ψ_j, φ_j evaluation + Gauss-Legendre nodes
│   └── disk_matrices.m        # A, A1, B, C, C1 (Laplacian); plus Hessian mats
├── laplacian/
│   ├── disk_laplace_eig.m     # Phase 1 validation: -Δ eigenvalues on disk
│   └── disk_lane_emden.m      # Phase 3: Lane-Emden via u0-anchor (and via
│                              #   Li-Wang bifurcation for comparison)
├── monge_ampere/
│   ├── disk_hessian_apply.m   # polar-coordinate Hessian at Gauss nodes
│   ├── disk_ma_residual.m     # F(U, t) = (1−t)(det H − f) + t(u − u0)
│   ├── disk_ma_jacobian.m     # DF(U, t)
│   └── disk_ma_solver.m       # t-homotopy + Newton wrapper
├── anchors/
│   └── disk_anchor_gallery.m  # eigenfunction-based u0 candidates
├── diagnostics/
│   ├── disk_convexity_check.m # Hessian min eigenvalue
│   └── disk_symmetry_class.m  # classify branch by symmetry group
├── io/
│   ├── disk_output_writer.m   # MD + CSV + PNG, matching existing style
│   └── disk_polar_plot.m      # ht.m-style surfaces in polar coords
└── demos/
    ├── phase1_laplace_eig_demo.m      # reproduce Li-Wang λ₀ values
    ├── phase2_ma_multisolve_demo.m    # main disk-MA paper deliverable
    └── phase3_baseline_compare_demo.m # u0-anchor vs Li-Wang bifurcation
```

Rationale for subdirectories: each one has a single purpose (basis, operator
assembly, solver, anchors, diagnostics, I/O). Any file should be
understandable without reading its internals from the outside; the top-level
`demos/` scripts stitch them together per phase.

## 6. Module APIs

The goal here is to pin down interfaces so each module can be implemented
and tested independently. Exact argument lists are suggestive, not final.

### 6.1 `disk_basis_build(N, M)`

Returns a struct `B` with:

* `B.N`, `B.M` — truncation parameters (radial, angular one-sided)
* `B.rtx(1:N+1)`, `B.wtx(1:N+1)` — Gauss-Legendre nodes and weights on [0,1]
* `B.rty(1:4M+1)`, `B.wty` — angular quadrature nodes (equispaced) and weight
* `B.phi (N,   N+1)` — `φ_j(r_q) = L_j(r_q) − L_{j+1}(r_q)` for k = 0 mode
  (paper §3.2)
* `B.psi (N−1, N+1)` — `ψ_j(r_q) = L_j(r_q) − L_{j+2}(r_q)` for k ≥ 1 modes
  (paper §3.2)
* `B.le (N+1, N+1)` — Legendre polynomial values at nodes (used downstream)

### 6.2 `disk_matrices(B)`

Returns struct `M` with:

* `M.A`, `M.A1`, `M.B`, `M.C`, `M.C1` — Laplacian matrices (Li-Wang 3.4–3.9)
* `M.H_rr`, `M.H_rt`, `M.H_tt`, … — **new** Hessian component matrices
  (Phase 2 adds these; Phase 1 does not need them)

Matrices are **sparse** and precomputed once per (N, M).

### 6.3 `disk_laplace_eig(B, M, k_requested)`

Returns first `k_requested` eigenvalues and eigenfunctions of -Δ on B(0,1) with
Dirichlet BC. Used only for (a) Phase 1 validation, and (b) generating anchor
candidates for Phase 2.

### 6.4 `disk_hessian_apply(U, r, θ)`

Given spectral coefficients `U` in the disk basis, returns `u_xx, u_yy, u_xy`
on the tensor grid (r-nodes × θ-nodes) via the standard polar chain rule
applied twice (from `(u_r, u_θ)` to `(u_x, u_y)`, then again to second
derivatives). The worked-out formulas involve `u_rr, u_rθ, u_θθ, u_r, u_θ`
and trigonometric combinations of θ; the explicit derivation and its
sign conventions belong in the module header comment of
`disk_hessian_apply.m`, not in this spec.

Per-component radial/angular derivative matrices needed for this evaluation
are precomputed in `disk_matrices`.

### 6.5 `disk_ma_residual(U, t, u0, lambda, B, M)` and `disk_ma_jacobian(...)`

Implements the anchored homotopy

```
F(U, t) := (1 − t) · [det(D²u) − λ(1 + u⁴)] + t · (u − u0) = 0
```

and its Jacobian w.r.t. `U`. Same homotopy form as the existing square
solver; only the discretization backend changes.

### 6.6 `disk_ma_solver(problem, options)`

t-homotopy + Newton wrapper. Outputs a result struct whose field names
**match** the existing square solver (`result.success`,
`result.residual_history`, `result.t_values`, `result.hessian_lambda_min`,
etc.), so downstream tooling and paper scripts do not need case-by-case
branching.

### 6.7 `disk_output_writer(problem, result, output_dir)`

Writes the same triplet the existing square case produces:
`summary.md` + `history.csv` + a PNG directory. The PNG writer uses the
polar-coordinate interpolation of `ht.m` (`interp2` on (r, θ) then
Cartesian mesh).

## 7. Phase deliverables

### Phase 1 — Fourier-Legendre disk basis and Laplacian eigenpairs

**Goal**: have a trusted, vectorized, function-based implementation of the
disk spectral infrastructure; verify against Li-Wang 2013 eigenvalue table.

Deliverables:

* P1.1 `disk_basis_build.m` — nodes, weights, `ψ`, `φ`
* P1.2 `disk_matrices.m` — Laplacian matrices A, A1, B, C, C1 only
* P1.3 `disk_laplace_eig.m` — assembles the block operator, calls `eig`
* P1.4 `phase1_laplace_eig_demo.m` — runs at (N=20, M=30); outputs table of
  first 10 eigenvalues
* P1.5 Unit tests:
  - orthogonality of `ψ_j`, `φ_j` against Legendre numerically
  - A, B, C reproduce Li-Wang's hand-picked rows (cross-check against
    `amd.m` matrix construction)
  - Dirichlet values at r = 1 identically zero for any admissible
    coefficient vector
* P1.6 Validation gate: cross-check eigenvalues against a **live run** of
  Li-Wang `amd.m`; pairwise relative error < 1e-6 for λ₀ = 5.7832,
  14.682, 26.375, 30.471, 40.706, 49.218, 57.583, 70.850.

Acceptance: P1.6 passes.

### Phase 2 — u0-anchor Monge-Ampère on the disk

**Goal**: the main paper deliverable — find ≥ 2 distinct convex solutions of
`det(D²u) = λ(1 + u⁴)` on the disk at a selected λ*, from different u0
anchors.

Deliverables:

* P2.1 Polar-coordinate Hessian apply (§6.4) and the corresponding
  radial/angular derivative matrices, added to `disk_matrices.m`
* P2.2 `disk_ma_residual.m`, `disk_ma_jacobian.m`
* P2.3 `disk_ma_solver.m` — port the t-homotopy scheduler from the square
  solver (fixed-step or adaptive, with the same level-based retry logic)
* P2.4 `disk_anchor_gallery.m` — produces anchor candidates from Laplacian
  eigenfunctions (at minimum: the first few O(2) symmetric radial modes,
  plus the flat anchor `u0 ≡ 0` and `u0 = -(1 − r²)` as references)
* P2.5 `phase2_ma_multisolve_demo.m`:
  1. Precompute basis at (N=20, M=20)
  2. Run a coarse λ-sweep in [0.1, 20] from a single anchor to map where
     fold/bifurcation structure lives
  3. Choose a λ* at which the diagnostic shows multiple convex branches
  4. Run the full u0 gallery (≥ 5 anchors) at λ*; for each, record success,
     final residual, L² norm, convexity ratio, symmetry class
  5. Emit `summary.md` + `history.csv` + per-branch PNG surfaces
* P2.6 Diagnostic criteria for "distinct branches":
  - L² distance between two converged solutions > 1e-3
  - Both must be convex (min Hessian eigenvalue ≥ −1e-8)
  - Both must satisfy residual inf-norm ≤ 1e-8

Acceptance: Two anchors converge to two convex solutions separated by L²
distance > 1e-3 at some λ* in [0.1, 20].

### Phase 3 — Baseline comparison against Li-Wang bifurcation method

**Goal**: publication-grade baseline. Run the Li-Wang bifurcation algorithm
and our u0-anchor method on the **same** Lane-Emden disk problem and
compare branch coverage, success rate, and runtime.

Li-Wang is **not** applicable to Monge-Ampère (the MA operator does not
bifurcate from u ≡ 0 linearly in λ), so the comparison must be done on
Lane-Emden. This makes the paper claim: "on Lane-Emden, u0-anchor is
competitive with bifurcation; on Monge-Ampère, u0-anchor still works while
bifurcation is inapplicable."

Deliverables:

* P3.1 `disk_lane_emden.m` — Lane-Emden residual / Jacobian, same basis and
  Gauss quadrature as Phase 1/2
* P3.2 u0-anchor driver for Lane-Emden (t-homotopy between u0 and LE
  target), reusing `disk_ma_solver.m`'s scheduling with a swappable residual
  function
* P3.3 Thin wrappers that expose Li-Wang `amd.m` and `amd_gj.m` as functions
  returning comparable result structs (wrap, do not rewrite the internals)
* P3.4 `phase3_baseline_compare_demo.m`:
  - fixed Lane-Emden target (p = 3, one λ)
  - run u0-anchor with the same anchor gallery as Phase 2
  - run Li-Wang bifurcation with their prescribed eigenfunction seeds
  - tabulate: # branches found, CPU time, per-branch L² norm, symmetry class
* P3.5 Section-ready MD report for the paper

This replaces the earlier P1.4 "reproduce Li-Wang multi-solution figures"
idea — reproduction happens here, inside the actual comparison, not as a
standalone Phase 1 step.

Acceptance: a side-by-side table and plot that can drop into the paper's
"comparison with existing methods" section.

## 8. Data structures that cross phase boundaries

* **`problem`** (all phases): struct with fields `case_name`, `lambda`, `p`
  (for LE), `N`, `M`, `anchor_fun`, `t_start`, `t_end`, `t_schedule`,
  `newton_tol`, `max_iters`, etc. Same field names as the existing square
  solver where applicable.
* **`B`** basis struct (§6.1)
* **`M`** operator struct (§6.2)
* **`result`** struct (output of every solver call): `success`, `t_values`,
  `U_values{t}`, `residual_history`, `jacobian_cond`, `hessian_lambda_min`,
  `hessian_lambda_max`, `hessian_psd_ratio`, `branch_symmetry_class`,
  `l2_norm`, `cpu_seconds`, `failure_reason`.

## 9. Validation strategy summary

| Layer | How validated |
|-------|--------------|
| Gauss-Legendre quadrature | Integrate monomials r^k exactly up to 2N-1 |
| Basis ψ, φ | Dirichlet-at-r=1, orthogonality residuals |
| Laplacian matrices A..C1 | Row-by-row vs. Li-Wang 2013 formulas AND vs. `amd.m` live output |
| Laplacian eigenvalues | Match Li-Wang `amd.m` within 1e-6 |
| Hessian apply (polar) | Differentiation test: apply to analytic u(r,θ) = (1−r²)²·cos(2θ) and compare to analytic u_xx, u_yy, u_xy |
| MA residual | Plug in the analytic manufactured Gaussian-bump-style convex function used in the square solver; residual should be O(machine) up to spectral truncation |
| MA convergence | History plot shows monotone residual decay along t |
| Multi-solution claim (P2) | Two distinct converged solutions, both convex, both residual < 1e-8, L² dist > 1e-3 |
| Phase 3 baseline | Both methods find some common branches on Lane-Emden; summary table |

## 10. Risks and open questions

* **Hessian matrix derivation**: the 4 radial and 3 angular derivative
  operators in polar coordinates need careful derivation and their sparse
  structure needs to be worked out. This is the largest net-new piece of
  math in Phase 2.
* **Wang Thm 5.1 multiplicity quantification**: the theorem asserts
  existence of multiple convex solutions for "small λ" without giving a
  sharp threshold. λ* in [0.1, 20] is a guess; the coarse sweep in
  `phase2_ma_multisolve_demo.m` is responsible for localizing it.
* **Non-radial branches**: even on the disk with radially symmetric f, the
  second convex branch might still be radial (the two convex solutions are
  both O(2)-symmetric but with different amplitudes). If that is the case,
  only the m = 0 angular sector is active and we can downshift M with no
  loss — a potentially large speedup.
* **Li-Wang code performance**: their quadrature is implemented as 4–6-deep
  nested loops without vectorization. At (n=20, m=30) this is plausibly slow
  enough to be impractical for an interactive development cycle; actual
  runtime needs to be measured in Phase 1 before scheduling Phase 3. Our
  own vectorized rewrite is the primary mitigation.
* **Numerical conditioning at high M and near-boundary r**: Legendre
  polynomials at r close to 1 combined with the 2M+1 angular basis can
  condition the Jacobian poorly. Expect to cap M at 20–30 for Phase 2 until
  preconditioning is addressed.

## 11. Out of scope (for this spec)

* Implementation plan (step-by-step task breakdown, ordering, dependencies)
  — will be produced by the writing-plans skill after this spec is approved.
* Paper-writing plan (which figures/tables go in which section).
* Generalization to other right-hand sides (1 + u², 1 + u²u_x², etc.)
  beyond the Wang (1+u⁴) showcase.
* Generalization to 3D balls.

## 12. Change log

* 2026-04-14 v0.1 — initial draft.
* 2026-04-14 v0.2 — swap φ/ψ to match Li-Wang paper §3.2 notation; add
  explicit mapping note to the Li-Wang MATLAB code's `psi1`/`psi` naming.
