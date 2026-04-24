# Hessian Polar-Coordinate Conventions — Addendum to the u0-anchor Disk Design

*Date*: 2026-04-24
*Author*: msi + Claude brainstorming session
*Status*: approved
*Scope*: technical addendum to `2026-04-14-u0-anchor-disk-design.md` §6.4, fixing the Hessian math conventions that the main spec deliberately left to the module-level header comments.

## A. Purpose and scope

The main u0-anchor disk spec (§6.4) postponed the exact polar-coordinate Hessian formulas and the radial-derivative matrix conventions to the implementation stage. This addendum pins them down before Phase 2a begins so that the implementation plan can be written against fixed math.

This document does **not** modify any other section of the main spec. Everything here is consistent with the existing coefficient layout, the existing `B` basis struct, and the existing `Mat` matrix struct — it only **adds** fields to those structs and fixes evaluation formulas.

## B. Coefficient vector layout (unchanged from Phase 1)

Let `N` be the radial truncation and `M` the one-sided angular truncation. The total spectral dimension is

```
dim = 2 * M * (N - 1) + N
```

The coefficient vector `U ∈ R^dim` is laid out in three contiguous segments, in this order (1-based index):

| Segment | Start | End | Length | Radial basis | Angular basis |
|---|---|---|---|---|---|
| `sin(m θ)`, `m = 1..M` | `(m-1)(N-1) + 1` | `m(N-1)` | `M(N-1)` | `ψ_j(r)` (j = 0..N-2) | `sin(m θ)` |
| `cos(0 · θ)` ≡ 1 | `M(N-1) + 1` | `M(N-1) + N` | `N` | `φ_j(r)` (j = 0..N-1) | 1 |
| `cos(m θ)`, `m = 1..M` | `M(N-1) + N + (m-1)(N-1) + 1` | `M(N-1) + N + m(N-1)` | `M(N-1)` | `ψ_j(r)` (j = 0..N-2) | `cos(m θ)` |

where

- `φ_j(r) = L_j(r) − L_{j+1}(r)`, vanishes at `r = 1` (Phase 1, Shen III)
- `ψ_j(r) = L_j(r) − L_{j+2}(r)`, vanishes at `r ∈ {0, 1}` (Phase 1, Shen III)
- `L_j` is the shifted Legendre polynomial on `[0, 1]`

This is exactly the block order used by `disk_laplace_eig.m`'s `blkdiag` assembly and by `test_against_liwang_live` — reusing it lets Phase 2 matrices plug directly into Phase 1's verified block structure.

## C. Radial derivative tables (new fields in `B`)

Phase 1's `disk_basis_build(N, M)` returns `B.phi (N, N+1)` and `B.psi (N-1, N+1)` — the basis function values at the Gauss-Legendre nodes `B.rtx(1:N+1)`.

Phase 2 adds four derivative tables to the same `B` struct, evaluated at the same nodes:

| Field | Size | Meaning |
|---|---|---|
| `B.phi_r`  | `(N, N+1)`   | `φ_j'(r_q)`  |
| `B.phi_rr` | `(N, N+1)`   | `φ_j''(r_q)` |
| `B.psi_r`  | `(N-1, N+1)` | `ψ_j'(r_q)`  |
| `B.psi_rr` | `(N-1, N+1)` | `ψ_j''(r_q)` |

### Recurrence (implementation reference)

Let `L_j(r)` be the shifted Legendre polynomial on `[0,1]` with the Phase 1 recurrence
`L_{j+1}(x) = ((2j+1)(2x-1) L_j − j L_{j-1}) / (j+1)` and `L_0 = 1, L_1 = 2x-1`.

A first-derivative recurrence compatible with the shifted definition is obtained by differentiating the three-term recurrence:

```
L_{j+1}'(x) = ((2j+1)(2 L_j + (2x-1) L_j') − j L_{j-1}') / (j+1)
L_0' = 0
L_1' = 2
```

The second-derivative recurrence is obtained by differentiating once more:

```
L_{j+1}''(x) = ((2j+1)(4 L_j' + (2x-1) L_j'') − j L_{j-1}'') / (j+1)
L_0'' = 0
L_1'' = 0
```

`φ_j'`, `φ_j''`, `ψ_j'`, `ψ_j''` then follow trivially from the definitions in §B (e.g. `ψ_j' = L_j' − L_{j+2}'`).

### Helper

A new helper `disk_u0_anchor/basis/helpers/legendre_deriv_at_nodes.m` takes `(j_max, rtx)` and returns two tables `Ld(1..j_max, :)` and `Ldd(1..j_max, :)` via the recurrences above. `disk_basis_build.m` calls it once and combines the outputs to fill the four new fields.

## D. Hessian component matrices (new fields in `Mat`)

Let the tensor grid be `(r_i, θ_k)` for `i = 1..N+1` and `k = 1..4M+1`, where `r_i = B.rtx(i)` (Gauss-Legendre on `[0,1]`) and `θ_k = B.rty(k)` (equispaced on `[0, 2π)`, `4M+1` nodes — same as Phase 1). The linearized grid index is `q = (i-1)(4M+1) + k`, size `Q = (N+1)(4M+1)`.

Phase 2 adds the following fields to `Mat`:

| Field | Size | Meaning (applied to `U`) |
|---|---|---|
| `Mat.E`    | `Q × dim` | `u(r_i, θ_k)`     |
| `Mat.D_r`  | `Q × dim` | `u_r(r_i, θ_k)`   |
| `Mat.D_t`  | `Q × dim` | `u_θ(r_i, θ_k)`   |
| `Mat.D_xx` | `Q × dim` | `u_{xx}(r_i, θ_k)` |
| `Mat.D_yy` | `Q × dim` | `u_{yy}(r_i, θ_k)` |
| `Mat.D_xy` | `Q × dim` | `u_{xy}(r_i, θ_k)` |

Storage: **dense**. Rationale: the angular sin/cos mixing in `D_xx`, `D_yy`, `D_xy` produces nearly-full blocks in the angular direction. Sparse storage offers no savings here. At `(N=20, M=20)` the spectral dimension is `dim = 2·M·(N-1) + N = 780` and the grid is `Q = (N+1)(4M+1) = 1701`, so each matrix is `1701 × 780 ≈ 1.33M` entries ≈ `10.6 MB` in `double`; six matrices ≈ `64 MB`, acceptable. If `N, M` are pushed past 30/30 later, revisit via a "radial-small-matrices × angular-FFT" factorization — out of scope here.

The Phase 1 matrices `Mat.A, A1, B, C, C1` remain unchanged.

### `disk_matrices(B)` always builds everything

Phase 2 extends `disk_matrices.m` to build Laplacian + Hessian matrices unconditionally (no flag, no opt-in). Rationale: one function, one struct, cheap enough to precompute once per `(N, M)`. Phase 1 demos pick up the new fields at zero cost (they just don't reference them).

### Test-field update

The existing `test_disk_matrices/test_fields_present` test lists the expected fields. Phase 2 extends the `expected` list from

```matlab
expected = {'A', 'A1', 'B', 'C', 'C1'}
```

to

```matlab
expected = {'A', 'A1', 'B', 'C', 'C1', 'E', 'D_r', 'D_t', 'D_xx', 'D_yy', 'D_xy'}
```

## E. Cartesian Hessian from polar derivatives

Let `c = cos θ_k`, `s = sin θ_k`, `r = r_i`. Then

```
u_xx = c² u_{rr} − 2 (c s / r) u_{rθ} + (s² / r²) u_{θθ}
       + (s² / r) u_r + (2 c s / r²) u_θ

u_yy = s² u_{rr} + 2 (c s / r) u_{rθ} + (c² / r²) u_{θθ}
       + (c² / r) u_r − (2 c s / r²) u_θ

u_xy = c s · u_{rr} + ((c² − s²) / r) u_{rθ} − (c s / r²) u_{θθ}
       − (c s / r) u_r + ((s² − c²) / r²) u_θ
```

Derivation: `∂_x = c ∂_r − (s/r) ∂_θ`, `∂_y = s ∂_r + (c/r) ∂_θ`; apply twice and collect terms. Each of `u_r, u_θ, u_{rr}, u_{rθ}, u_{θθ}` at a grid point is a **linear** function of `U` built from (radial-derivative table × angular basis value), so `D_xx, D_yy, D_xy` are obtained by plugging these linear forms into the above and collecting.

The explicit columnwise construction — block by block (sin block / φ block / cos block), using `B.phi`, `B.phi_r`, `B.phi_rr`, `B.psi`, `B.psi_r`, `B.psi_rr` and the analytic angular factors — goes in the header comment of `disk_matrices.m`. It is mechanical but bulky; keeping it out of this spec keeps the spec readable.

## F. Handling of `r → 0`

Phase 1 chose Shen III basis functions specifically to absorb the coordinate singularity at the origin:

- `k = 0` (the `φ_j` block): only `cos(0 · θ) ≡ 1` angular factor, so `u_θ ≡ 0` and `u_{θθ} ≡ 0`. Every term involving `1/r` or `1/r²` that multiplies `u_θ` or `u_{θθ}` drops out.
- `k ≥ 1` (the `ψ_j` blocks): `ψ_j(r) = L_j(r) − L_{j+2}(r)` vanishes at `r = 0`, and its radial expansion near the origin starts at `r^|k|` (standard Shen III property). So `u_θ / r² ∼ r^|k| / r²` vanishes for `|k| ≥ 2`, is finite for `|k| = 1`, and is identically zero for `|k| = 0`.

Practical implication: the formulas in §E have **no actual singularity** on the quadrature grid, because

1. Gauss-Legendre nodes are strictly in `(0, 1)` (never at `r = 0`), and
2. the coefficients of `1/r`, `1/r²` on each angular mode decay as `r^|k|` or better.

**Decision: no ad-hoc regularization.** Numerically evaluate the formulas exactly as written.

**Validation gate**: the manufactured Hessian test (§G.1) must hit inf-norm relative error `< 1e-8` at `(N=20, M=20)`. If it does not, revisit this section (candidate fallbacks: coordinate reweighting, near-origin smoothing, or r-expansion truncation by mode).

## G. Tests and acceptance

### G.1 Manufactured Hessian test — `test_disk_hessian_apply.m`

- Choose `u(r, θ) = (1 − r²)² · cos(2θ)` (the function specified in main-spec §9).
- Analytic derivatives (compute in polar, convert once):
  ```
  u_r   = −4 r (1 − r²) cos(2θ)
  u_rr  = (−4 + 12 r²) cos(2θ)
  u_θ   = −2 (1 − r²)² sin(2θ)
  u_rθ  =  8 r (1 − r²) sin(2θ)
  u_θθ  = −4 (1 − r²)² cos(2θ)
  ```
  and substitute into §E to get analytic `u_xx, u_yy, u_xy` on each `(r_i, θ_k)`.
- Build the spectral coefficient vector `U` by unweighted least-squares fit at the tensor-grid nodes: `U = Mat.E \ u_grid_vec`, where `u_grid_vec` is `u(r_i, θ_k)` flattened in `(i, k)` → `q = (i-1)(4M+1) + k` order. Rationale: the manufactured `u = (1−r²)² cos(2θ)` lives entirely in the `cos(2θ)` block, so `E` has full column rank at `(N=20, M=20)`; MATLAB's backslash returns the QR least-squares solution.
- Compute `Mat.D_xx * U`, `Mat.D_yy * U`, `Mat.D_xy * U`, reshape to `(N+1) × (4M+1)`, compare to analytic.
- **Acceptance**: at `(N=20, M=20)`, max over the three components of `max |numeric − analytic| / max |analytic|` is `< 1e-8`.

### G.2 Radial-derivative table self-consistency — `test_disk_basis_derivatives.m`

- For each of `B.phi_r`, `B.phi_rr`, `B.psi_r`, `B.psi_rr`, evaluate the raw basis function at `r_q ± ε` via the same Legendre recurrence, compute the centered finite difference, and compare.
- **Acceptance**: with `ε = 1e-5`, inf-norm `< 1e-6` for first derivatives; `< 1e-4` for second derivatives (second-difference noise floor at `ε = 1e-5` is `∼ 10^-4`).
- This test is a **unit test** of the derivative-table generation path, independent of the polar formulas in §E.

### G.3 Laplacian-Hessian consistency — `test_disk_hessian_vs_laplace_consistency.m`

- Take the first Phase 1 Laplacian eigenpair `(λ_1, u_1)` where `u_1` is a Phase 1 eigenvector (already a Phase 1 output). Spec expectation: `λ_1 ≈ 5.7832`.
- Build `Mat.D_xx * u_1 + Mat.D_yy * u_1 + λ_1 · Mat.E * u_1`.
- **Acceptance**: inf-norm `< 1e-8`.
- This is a cross-check: it couples the Hessian-build path with the Phase-1-verified Laplacian path and confirms `Δ = u_xx + u_yy` agrees numerically with the block Laplacian `K`.

## H. File changes summary

**Modified (Phase 1 files, additive)**:

- `disk_u0_anchor/basis/disk_basis_build.m` — add `phi_r, phi_rr, psi_r, psi_rr`
- `disk_u0_anchor/basis/disk_matrices.m` — add `E, D_r, D_t, D_xx, D_yy, D_xy`
- `disk_u0_anchor/tests/test_disk_basis_build.m` — extend `expected_fields`
- `disk_u0_anchor/tests/test_disk_matrices.m` — extend `expected_fields`

**New**:

- `disk_u0_anchor/basis/helpers/legendre_deriv_at_nodes.m`
- `disk_u0_anchor/tests/test_disk_basis_derivatives.m` (§G.2)
- `disk_u0_anchor/tests/test_disk_hessian_apply.m` (§G.1)
- `disk_u0_anchor/tests/test_disk_hessian_vs_laplace_consistency.m` (§G.3)

**Untouched**:

- `disk_u0_anchor/laplacian/disk_laplace_eig.m` and all its tests — the Phase 1 Laplacian path is a verified fixed point; Phase 2 does not modify it.
- All `research_u0_multisolve/liwang_reference/*` reference files.
- All Phase 1 plan and main spec documents.

## I. Out of scope (for this addendum)

- MA residual, MA Jacobian assembly, homotopy solver, anchor gallery — those live in the main spec §7.2 and get their own implementation plan (Phase 2a covers P2.1–P2.3; this addendum only nails down P2.1's math conventions).
- Performance tuning / sparse factorizations for `D_xx, D_yy, D_xy` — defer until `N, M ≥ 30`.
- Radial-only reduction when `M = 0` — noted as a potential speedup in main-spec §10; Phase 2 does not exploit it yet.

## J. Change log

- 2026-04-24 v0.1 — initial draft, approved in brainstorming session on this date.
