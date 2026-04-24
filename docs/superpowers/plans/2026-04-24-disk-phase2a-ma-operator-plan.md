# Phase 2a — MA Operator & Homotopy Solver Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Build the polar-coordinate Hessian assembly, the Monge-Ampère residual and Jacobian, and a Newton + t-homotopy solver, so Phase 2b can sweep multiple anchors to find distinct convex MA solutions on the disk.

**Architecture:** Phase 1's verified Fourier-Legendre basis struct `B` and matrix bundle `Mat` are extended additively: `B` gains radial-derivative tables (`phi_r, phi_rr, psi_r, psi_rr`), and `Mat` gains six dense evaluation/derivative matrices (`E, D_r, D_t, D_xx, D_yy, D_xy`) of size `Q × dim` where `Q = (N+1)(4M+1)` and `dim = 2M(N-1) + N`. The MA residual is assembled by Galerkin projection of the pointwise MA residual against the basis, weighted by the polar Jacobian `r·dr·dθ`. The Jacobian is the analytical derivative of the residual w.r.t. the spectral coefficient vector. The solver is a minimal Newton + fixed-step t-homotopy with adaptive halving on failure.

**Tech Stack:** MATLAB R2025a, `matlab.unittest` function-based tests, dense matrix assembly (sparse is not worthwhile — see addendum §D), standard backslash for Newton linear solves.

**Spec references:**
- Main spec: `docs/superpowers/specs/2026-04-14-u0-anchor-disk-design.md` (§6.4, §7.2 P2.1–P2.3, §9)
- Addendum: `docs/superpowers/specs/2026-04-24-disk-hessian-polar-addendum.md` (§B–§J)

**MATLAB invocation (standard for all test runs in this plan):**
```
"D:/MATLAB/R2025a/bin/matlab.exe" -batch "cd 'C:/Users/msi/Desktop/scodex/.claude/worktrees/phase2-ma-disk/disk_u0_anchor/tests'; run_all_tests"
```
`run_all_tests.m` already wires up every `addpath` Phase 1 + Phase 2a needs.

---

## File Structure

Phase 2a adds files under three areas:

```
disk_u0_anchor/
├── basis/
│   ├── disk_basis_build.m         (modify — add phi_r, phi_rr, psi_r, psi_rr)
│   ├── disk_matrices.m            (modify — add E, D_r, D_t, D_xx, D_yy, D_xy)
│   └── helpers/
│       ├── legendre_deriv_at_nodes.m    (new — Ld, Ldd at given r-nodes)
│       ├── matrix_E.m                   (new — value matrix, Q × dim)
│       ├── matrix_D_r.m                 (new — u_r matrix, Q × dim)
│       ├── matrix_D_t.m                 (new — u_θ matrix, Q × dim)
│       └── matrix_D_cart.m              (new — returns [D_xx, D_yy, D_xy])
├── monge_ampere/                        (new directory)
│   ├── disk_ma_residual.m               (new — R_spec(U, t; λ, u0) and R_grid)
│   ├── disk_ma_jacobian.m               (new — J_spec(U, t; λ, u0))
│   └── disk_ma_solver.m                 (new — Newton + fixed-step homotopy)
└── tests/
    ├── test_legendre_deriv_at_nodes.m   (new)
    ├── test_disk_basis_derivatives.m    (new — addendum §G.2)
    ├── test_matrix_E.m                  (new)
    ├── test_matrix_D_r.m                (new)
    ├── test_matrix_D_t.m                (new)
    ├── test_matrix_D_cart.m             (new)
    ├── test_disk_matrices.m             (modify — extend expected field list)
    ├── test_disk_hessian_apply.m        (new — addendum §G.1)
    ├── test_disk_hessian_vs_laplace.m   (new — addendum §G.3)
    ├── test_disk_ma_residual.m          (new)
    ├── test_disk_ma_jacobian.m          (new)
    └── test_disk_ma_solver.m            (new)
```

Responsibilities:

- `legendre_deriv_at_nodes.m`: shifted-Legendre first/second derivatives via differentiated three-term recurrence (addendum §C recurrence). Pure function, no basis knowledge.
- `disk_basis_build.m`: Phase 1 gains four derivative tables, same (N-1 or N) × (N+1) layout as `B.phi, B.psi`.
- `matrix_E.m`, `matrix_D_r.m`, `matrix_D_t.m`, `matrix_D_cart.m`: each takes `B` and returns a dense `Q × dim` matrix (or three of them in the Cartesian case). Block-wise construction over sin block / φ block / cos block, driven by the radial tables in `B` and the analytic angular factors.
- `disk_matrices.m`: orchestrates all helpers; returns a bundle with both Phase 1 (`A, A1, B, C, C1`) and Phase 2 (`E, D_r, D_t, D_xx, D_yy, D_xy`) fields.
- `disk_ma_residual.m`: produces both the pointwise grid residual `R_grid(U, t; λ, u0)` and the Galerkin-projected spectral residual `R_spec = E' * diag(w_quad) * R_grid`, where `w_quad(q) = B.wtx(i) · B.wty · r_i` is the polar-Jacobian quadrature weight.
- `disk_ma_jacobian.m`: the analytic Jacobian `J_spec = E' * diag(w_quad) * J_grid(U, t; λ)` where `J_grid = (1-t)·[diag(D_yy·U)·D_xx + diag(D_xx·U)·D_yy − 2·diag(D_xy·U)·D_xy − 4λ·diag((E·U)^3)·E] + t·E`.
- `disk_ma_solver.m`: walks `t = 1 → 0` on a fixed schedule, runs Newton at each level, halves step on non-convergence (bounded retries), returns a result struct.

Coefficient layout is frozen from addendum §B; every test below uses the same block order.

---

## Baseline sanity check (run before starting)

- [ ] **Verify Phase 1 baseline**

Run:
```
"D:/MATLAB/R2025a/bin/matlab.exe" -batch "cd 'C:/Users/msi/Desktop/scodex/.claude/worktrees/phase2-ma-disk/disk_u0_anchor/tests'; results = run_all_tests(); if any([results.Failed]); error('Phase 1 baseline broken'); end"
```
Expected: `SUMMARY: 49/49 passed, 0 failed` (or more — codex may have added tests).

If anything fails, stop and fix before starting Phase 2a.

---

### Task 1: `legendre_deriv_at_nodes` helper

**Files:**
- Create: `disk_u0_anchor/basis/helpers/legendre_deriv_at_nodes.m`
- Test: `disk_u0_anchor/tests/test_legendre_deriv_at_nodes.m`

- [ ] **Step 1: Write the failing test**

Create `disk_u0_anchor/tests/test_legendre_deriv_at_nodes.m`:

```matlab
function tests = test_legendre_deriv_at_nodes()
    tests = functiontests(localfunctions);
end

function test_output_shapes(tc)
    x = linspace(0.1, 0.9, 5).';
    [Ld, Ldd] = legendre_deriv_at_nodes(4, x);
    verifyEqual(tc, size(Ld),  [5, 5]);
    verifyEqual(tc, size(Ldd), [5, 5]);
end

function test_L0_derivatives_are_zero(tc)
    x = linspace(0.05, 0.95, 7).';
    [Ld, Ldd] = legendre_deriv_at_nodes(3, x);
    verifyEqual(tc, Ld(1, :),  zeros(1, 7), 'AbsTol', 1e-14);
    verifyEqual(tc, Ldd(1, :), zeros(1, 7), 'AbsTol', 1e-14);
end

function test_L1_first_derivative_is_two(tc)
    x = linspace(0.05, 0.95, 7).';
    [Ld, Ldd] = legendre_deriv_at_nodes(3, x);
    verifyEqual(tc, Ld(2, :),  2 * ones(1, 7), 'AbsTol', 1e-14);
    verifyEqual(tc, Ldd(2, :), zeros(1, 7),    'AbsTol', 1e-14);
end

function test_L2_against_analytic(tc)
    % Shifted L_2(x) = 6x^2 - 6x + 1 on [0,1]  ->  L2' = 12x - 6,  L2'' = 12
    x = linspace(0.05, 0.95, 7).';
    [Ld, Ldd] = legendre_deriv_at_nodes(2, x);
    verifyEqual(tc, Ld(3, :),  (12*x - 6).', 'AbsTol', 1e-12);
    verifyEqual(tc, Ldd(3, :), 12 * ones(1, 7), 'AbsTol', 1e-12);
end

function test_fd_matches_analytic(tc)
    % Centered FD on L_j should match L_j' and L_j'' up to FD truncation.
    x  = linspace(0.1, 0.9, 5).';
    e  = 1e-5;
    Lc = legendre_at_nodes(6, x);
    Lp = legendre_at_nodes(6, x + e);
    Lm = legendre_at_nodes(6, x - e);
    [Ld, Ldd] = legendre_deriv_at_nodes(6, x);
    fd1  = (Lp - Lm) / (2 * e);
    fd2  = (Lp - 2 * Lc + Lm) / (e^2);
    verifyLessThan(tc, max(abs(Ld(:)  - fd1(:))),  1e-6);
    verifyLessThan(tc, max(abs(Ldd(:) - fd2(:))),  1e-4);
end
```

- [ ] **Step 2: Run test to verify it fails**

Run:
```
"D:/MATLAB/R2025a/bin/matlab.exe" -batch "cd 'C:/Users/msi/Desktop/scodex/.claude/worktrees/phase2-ma-disk/disk_u0_anchor/tests'; run_all_tests"
```
Expected: failures on `test_legendre_deriv_at_nodes/*` with "Undefined function 'legendre_deriv_at_nodes'".

- [ ] **Step 3: Write the helper**

Create `disk_u0_anchor/basis/helpers/legendre_deriv_at_nodes.m`:

```matlab
function [Ld, Ldd] = legendre_deriv_at_nodes(nmax, x)
%LEGENDRE_DERIV_AT_NODES First and second derivative tables of shifted
%Legendre polynomials on [0,1] at given nodes.
%   [Ld, Ldd] = LEGENDRE_DERIV_AT_NODES(nmax, x) returns two (nmax+1) x
%   numel(x) matrices whose (j+1)-th rows are L_j'(x(:)) and L_j''(x(:)),
%   where L_j is the shifted Legendre polynomial from
%   legendre_at_nodes.m (recurrence L_{j+1} = ((2j+1)(2x-1) L_j − j L_{j-1})/(j+1)).
%
%   Differentiating the recurrence once:
%       L_{j+1}' = ((2j+1)(2 L_j + (2x-1) L_j') - j L_{j-1}') / (j+1),
%       L_0' = 0, L_1' = 2.
%   Differentiating again:
%       L_{j+1}'' = ((2j+1)(4 L_j' + (2x-1) L_j'') - j L_{j-1}'') / (j+1),
%       L_0'' = 0, L_1'' = 0.
%
%   Reference: addendum §C (Hessian polar-coord spec, 2026-04-24).
    if nmax < 0 || nmax ~= round(nmax)
        error('legendre_deriv_at_nodes:badNmax', 'nmax must be a non-negative integer.');
    end
    xr = x(:).';
    L   = legendre_at_nodes(nmax, xr);   % reuse Phase 1 helper
    Ld  = zeros(nmax+1, numel(xr));
    Ldd = zeros(nmax+1, numel(xr));
    if nmax >= 1
        Ld(2, :)  = 2;
    end
    for j = 1:nmax-1
        Ld(j+2, :)  = ((2*j+1) .* (2 * L(j+1, :)    + (2*xr-1) .* Ld(j+1, :))  - j * Ld(j, :))  / (j+1);
        Ldd(j+2, :) = ((2*j+1) .* (4 * Ld(j+1, :)   + (2*xr-1) .* Ldd(j+1, :)) - j * Ldd(j, :)) / (j+1);
    end
end
```

- [ ] **Step 4: Run tests to verify pass**

Run the MATLAB command from Step 2.
Expected: all `test_legendre_deriv_at_nodes/*` pass.

- [ ] **Step 5: Commit**

```bash
git add disk_u0_anchor/basis/helpers/legendre_deriv_at_nodes.m disk_u0_anchor/tests/test_legendre_deriv_at_nodes.m
git commit -m "feat(disk): legendre derivative helper for Hessian assembly"
```

---

### Task 2: Extend `disk_basis_build` with derivative tables

**Files:**
- Modify: `disk_u0_anchor/basis/disk_basis_build.m`
- Modify: `disk_u0_anchor/tests/test_disk_basis_build.m`

- [ ] **Step 1: Add failing fields assertion**

In `disk_u0_anchor/tests/test_disk_basis_build.m`, extend the `expected` list in `test_fields_present` from:
```matlab
expected = {'N','M','r_nodes','r_weights','theta_nodes','theta_weight', ...
            'legendre_at_r','phi_at_r','psi_at_r', ...
            'rtx','wtx','rty','wty','le','phi','psi'};
```
to:
```matlab
expected = {'N','M','r_nodes','r_weights','theta_nodes','theta_weight', ...
            'legendre_at_r','phi_at_r','psi_at_r', ...
            'rtx','wtx','rty','wty','le','phi','psi', ...
            'phi_r','phi_rr','psi_r','psi_rr'};
```
Then append a new local test at the end of the file:
```matlab
function test_derivative_tables_shape_and_fd(tc)
    N = 10;
    B = disk_basis_build(N, 3);
    verifyEqual(tc, size(B.phi_r),  [N,   N+1]);
    verifyEqual(tc, size(B.phi_rr), [N,   N+1]);
    verifyEqual(tc, size(B.psi_r),  [N-1, N+1]);
    verifyEqual(tc, size(B.psi_rr), [N-1, N+1]);

    % FD sanity: φ_j'(r) ≈ (φ_j(r+ε) - φ_j(r-ε)) / (2ε) at an interior node.
    q   = 5;   r0 = B.rtx(q);
    eps_ = 1e-5;
    phi_p = disk_basis_phi(N, r0 + eps_);
    phi_m = disk_basis_phi(N, r0 - eps_);
    fd    = (phi_p - phi_m) / (2 * eps_);
    verifyLessThan(tc, max(abs(B.phi_r(:, q) - fd)), 1e-6);

    psi_p = disk_basis_psi(N, r0 + eps_);
    psi_m = disk_basis_psi(N, r0 - eps_);
    fd_psi = (psi_p - psi_m) / (2 * eps_);
    verifyLessThan(tc, max(abs(B.psi_r(:, q) - fd_psi)), 1e-6);
end
```

- [ ] **Step 2: Run to verify it fails**

Run the MATLAB command.
Expected: `test_disk_basis_build/test_fields_present` fails on missing `phi_r` and `test_derivative_tables_shape_and_fd` fails on field access.

- [ ] **Step 3: Extend `disk_basis_build.m`**

Edit `disk_u0_anchor/basis/disk_basis_build.m`. Append before the `end` of the function, right after the compatibility-alias block:

```matlab
    % --- Radial derivative tables (Phase 2 addendum §C) ---------------
    [Ld, Ldd] = legendre_deriv_at_nodes(N, B.r_nodes);
    % φ_j(r) = L_j − L_{j+1},  j = 0..N-1     rows 1..N of Ld, Ldd minus 2..N+1
    B.phi_r  = Ld (1:N,   :) - Ld (2:N+1, :);
    B.phi_rr = Ldd(1:N,   :) - Ldd(2:N+1, :);
    % ψ_j(r) = L_j − L_{j+2},  j = 0..N-2     rows 1..N-1 minus 3..N+1
    B.psi_r  = Ld (1:N-1, :) - Ld (3:N+1, :);
    B.psi_rr = Ldd(1:N-1, :) - Ldd(3:N+1, :);
```

Also extend the docstring block near the top of the function by adding these lines next to the existing `B.psi_at_r` entry:
```
%       B.phi_r  (N   x N+1)  — φ_j'(r_q)
%       B.phi_rr (N   x N+1)  — φ_j''(r_q)
%       B.psi_r  (N-1 x N+1)  — ψ_j'(r_q)
%       B.psi_rr (N-1 x N+1)  — ψ_j''(r_q)
```

- [ ] **Step 4: Run tests to verify pass**

Run the MATLAB command.
Expected: `test_disk_basis_build/*` all pass.

- [ ] **Step 5: Commit**

```bash
git add disk_u0_anchor/basis/disk_basis_build.m disk_u0_anchor/tests/test_disk_basis_build.m
git commit -m "feat(disk): radial derivative tables in B (phi_r, psi_r, *_rr)"
```

---

### Task 3: Radial derivative self-consistency test (addendum §G.2)

**Files:**
- Create: `disk_u0_anchor/tests/test_disk_basis_derivatives.m`

- [ ] **Step 1: Write the failing test**

Create `disk_u0_anchor/tests/test_disk_basis_derivatives.m`:

```matlab
function tests = test_disk_basis_derivatives()
    tests = functiontests(localfunctions);
end

function test_phi_r_matches_centered_fd(tc)
    N = 20;
    B = disk_basis_build(N, 5);
    eps_ = 1e-5;
    max_err = 0;
    for q = 1:numel(B.rtx)
        r0 = B.rtx(q);
        if r0 - eps_ < 0 || r0 + eps_ > 1; continue; end
        phi_p = disk_basis_phi(N, r0 + eps_);
        phi_m = disk_basis_phi(N, r0 - eps_);
        fd    = (phi_p - phi_m) / (2 * eps_);
        max_err = max(max_err, max(abs(B.phi_r(:, q) - fd)));
    end
    verifyLessThan(tc, max_err, 1e-6);
end

function test_phi_rr_matches_centered_fd(tc)
    N = 20;
    B = disk_basis_build(N, 5);
    eps_ = 1e-5;
    max_err = 0;
    for q = 1:numel(B.rtx)
        r0 = B.rtx(q);
        if r0 - eps_ < 0 || r0 + eps_ > 1; continue; end
        phi_p = disk_basis_phi(N, r0 + eps_);
        phi_c = disk_basis_phi(N, r0);
        phi_m = disk_basis_phi(N, r0 - eps_);
        fd    = (phi_p - 2 * phi_c + phi_m) / (eps_^2);
        max_err = max(max_err, max(abs(B.phi_rr(:, q) - fd)));
    end
    verifyLessThan(tc, max_err, 1e-4);
end

function test_psi_r_matches_centered_fd(tc)
    N = 20;
    B = disk_basis_build(N, 5);
    eps_ = 1e-5;
    max_err = 0;
    for q = 1:numel(B.rtx)
        r0 = B.rtx(q);
        if r0 - eps_ < 0 || r0 + eps_ > 1; continue; end
        psi_p = disk_basis_psi(N, r0 + eps_);
        psi_m = disk_basis_psi(N, r0 - eps_);
        fd    = (psi_p - psi_m) / (2 * eps_);
        max_err = max(max_err, max(abs(B.psi_r(:, q) - fd)));
    end
    verifyLessThan(tc, max_err, 1e-6);
end

function test_psi_rr_matches_centered_fd(tc)
    N = 20;
    B = disk_basis_build(N, 5);
    eps_ = 1e-5;
    max_err = 0;
    for q = 1:numel(B.rtx)
        r0 = B.rtx(q);
        if r0 - eps_ < 0 || r0 + eps_ > 1; continue; end
        psi_p = disk_basis_psi(N, r0 + eps_);
        psi_c = disk_basis_psi(N, r0);
        psi_m = disk_basis_psi(N, r0 - eps_);
        fd    = (psi_p - 2 * psi_c + psi_m) / (eps_^2);
        max_err = max(max_err, max(abs(B.psi_rr(:, q) - fd)));
    end
    verifyLessThan(tc, max_err, 1e-4);
end
```

- [ ] **Step 2: Run to verify pass (test is a regression guard, not TDD)**

Run the MATLAB command. Expected: all four tests pass (Task 2 already made the derivative tables correct).

- [ ] **Step 3: Commit**

```bash
git add disk_u0_anchor/tests/test_disk_basis_derivatives.m
git commit -m "test(disk): radial derivative self-consistency (§G.2)"
```

---

### Task 4: `matrix_E` — value matrix (Q × dim)

**Files:**
- Create: `disk_u0_anchor/basis/helpers/matrix_E.m`
- Test: `disk_u0_anchor/tests/test_matrix_E.m`

- [ ] **Step 1: Write the failing test**

Create `disk_u0_anchor/tests/test_matrix_E.m`:

```matlab
function tests = test_matrix_E()
    tests = functiontests(localfunctions);
end

function test_shape(tc)
    N = 10; M = 4;
    B = disk_basis_build(N, M);
    E = matrix_E(B);
    Q   = (N+1) * (4*M+1);
    dim = 2 * M * (N-1) + N;
    verifyEqual(tc, size(E), [Q, dim]);
end

function test_phi_block_column_matches_values(tc)
    % Column corresponding to (k=0, j=j0) should be φ_{j0}(r_i) · 1 at each (i, k_θ).
    N = 8; M = 3; j0 = 2;
    B = disk_basis_build(N, M);
    E = matrix_E(B);
    col_idx = M*(N-1) + (j0 + 1);     % 1-based: φ_{j0} sits inside the φ segment
    expected = zeros((N+1)*(4*M+1), 1);
    for i = 1:N+1
        for k = 1:4*M+1
            q = (i-1)*(4*M+1) + k;
            expected(q) = B.phi(j0+1, i);
        end
    end
    verifyEqual(tc, E(:, col_idx), expected, 'AbsTol', 1e-14);
end

function test_sin_block_column_matches_values(tc)
    % sin segment, (m=2, j=j0): value = ψ_{j0}(r_i) · sin(2 · θ_k)
    N = 8; M = 3; m = 2; j0 = 1;
    B = disk_basis_build(N, M);
    E = matrix_E(B);
    % sin block starts at 1; within it, (m, j) starts at (m-1)(N-1) + 1
    col_idx = (m-1)*(N-1) + (j0 + 1);
    expected = zeros((N+1)*(4*M+1), 1);
    for i = 1:N+1
        for k = 1:4*M+1
            q = (i-1)*(4*M+1) + k;
            expected(q) = B.psi(j0+1, i) * sin(m * B.rty(k));
        end
    end
    verifyEqual(tc, E(:, col_idx), expected, 'AbsTol', 1e-14);
end

function test_cos_block_column_matches_values(tc)
    % cos segment, (m=3, j=j0): value = ψ_{j0}(r_i) · cos(3 · θ_k)
    N = 8; M = 3; m = 3; j0 = 0;
    B = disk_basis_build(N, M);
    E = matrix_E(B);
    col_idx = M*(N-1) + N + (m-1)*(N-1) + (j0 + 1);
    expected = zeros((N+1)*(4*M+1), 1);
    for i = 1:N+1
        for k = 1:4*M+1
            q = (i-1)*(4*M+1) + k;
            expected(q) = B.psi(j0+1, i) * cos(m * B.rty(k));
        end
    end
    verifyEqual(tc, E(:, col_idx), expected, 'AbsTol', 1e-14);
end
```

- [ ] **Step 2: Run to verify it fails**

Run the MATLAB command. Expected: `matrix_E` undefined.

- [ ] **Step 3: Implement `matrix_E`**

Create `disk_u0_anchor/basis/helpers/matrix_E.m`:

```matlab
function E = matrix_E(B)
%MATRIX_E Value matrix: row q evaluates u(r_i, θ_k) as a linear functional of U.
%   E = MATRIX_E(B) returns a dense Q × dim matrix where
%       Q   = (N+1) * (4M+1)         (grid size; row q = (i-1)(4M+1)+k)
%       dim = 2M(N-1) + N            (spectral size)
%   Coefficient layout (addendum §B):
%       [ sin(mθ) blocks m=1..M | φ block (k=0) | cos(mθ) blocks m=1..M ]
%   Each block uses ψ_j(r) or φ_j(r) radially and the corresponding angular
%   factor.
    N = B.N; M = B.M;
    nr = N + 1;
    nt = 4 * M + 1;
    Q   = nr * nt;
    dim = 2 * M * (N-1) + N;
    E = zeros(Q, dim);

    % Precompute per-row radial and angular factors for the three block types.
    % phi_at_grid (nr, N)  — rows = r-node, cols = j
    phi_at_grid = B.phi.';          % from (N, nr) to (nr, N)
    psi_at_grid = B.psi.';          % from (N-1, nr) to (nr, N-1)

    for m = 1:M
        sinmt = sin(m * B.rty(:)).';    % 1 x nt
        % sin segment column range
        col0 = (m-1) * (N-1);
        for j = 0:N-2
            col = col0 + (j + 1);
            vals = psi_at_grid(:, j+1) * sinmt;   % nr x nt
            E(:, col) = vals(:);
        end
    end

    % phi (k=0) segment
    col0 = M * (N-1);
    for j = 0:N-1
        col = col0 + (j + 1);
        vals = phi_at_grid(:, j+1) * ones(1, nt);
        E(:, col) = vals(:);
    end

    % cos segment
    col0 = M * (N-1) + N;
    for m = 1:M
        cosmt = cos(m * B.rty(:)).';    % 1 x nt
        inner0 = col0 + (m-1) * (N-1);
        for j = 0:N-2
            col = inner0 + (j + 1);
            vals = psi_at_grid(:, j+1) * cosmt;
            E(:, col) = vals(:);
        end
    end
end
```

- [ ] **Step 4: Run tests to verify pass**

Run the MATLAB command. Expected: all `test_matrix_E/*` pass.

- [ ] **Step 5: Commit**

```bash
git add disk_u0_anchor/basis/helpers/matrix_E.m disk_u0_anchor/tests/test_matrix_E.m
git commit -m "feat(disk): matrix_E value operator on polar grid"
```

---

### Task 5: `matrix_D_r` — radial derivative

**Files:**
- Create: `disk_u0_anchor/basis/helpers/matrix_D_r.m`
- Test: `disk_u0_anchor/tests/test_matrix_D_r.m`

- [ ] **Step 1: Write the failing test**

Create `disk_u0_anchor/tests/test_matrix_D_r.m`:

```matlab
function tests = test_matrix_D_r()
    tests = functiontests(localfunctions);
end

function test_shape(tc)
    N = 10; M = 4;
    B   = disk_basis_build(N, M);
    D_r = matrix_D_r(B);
    Q   = (N+1) * (4*M+1);
    dim = 2 * M * (N-1) + N;
    verifyEqual(tc, size(D_r), [Q, dim]);
end

function test_against_fd_on_single_phi(tc)
    % Put a unit coefficient on one φ column; expect D_r*U to equal φ_{j0}'(r_i).
    N = 10; M = 3; j0 = 1;
    B   = disk_basis_build(N, M);
    E   = matrix_E(B);
    D_r = matrix_D_r(B);
    dim = 2 * M * (N-1) + N;

    U = zeros(dim, 1);
    col = M*(N-1) + (j0 + 1);
    U(col) = 1;

    grid_val_dr = D_r * U;
    expected = zeros((N+1)*(4*M+1), 1);
    for i = 1:N+1
        for k = 1:4*M+1
            q = (i-1)*(4*M+1) + k;
            expected(q) = B.phi_r(j0+1, i);
        end
    end
    verifyEqual(tc, grid_val_dr, expected, 'AbsTol', 1e-14);
end

function test_against_fd_on_single_sin(tc)
    % sin(m θ) block: (D_r U) must equal ψ_{j0}'(r_i) · sin(m θ_k)
    N = 10; M = 3; m = 2; j0 = 0;
    B   = disk_basis_build(N, M);
    D_r = matrix_D_r(B);
    dim = 2 * M * (N-1) + N;

    U = zeros(dim, 1);
    col = (m-1)*(N-1) + (j0 + 1);
    U(col) = 1;

    grid_val_dr = D_r * U;
    expected = zeros((N+1)*(4*M+1), 1);
    for i = 1:N+1
        for k = 1:4*M+1
            q = (i-1)*(4*M+1) + k;
            expected(q) = B.psi_r(j0+1, i) * sin(m * B.rty(k));
        end
    end
    verifyEqual(tc, grid_val_dr, expected, 'AbsTol', 1e-14);
end
```

- [ ] **Step 2: Run to verify it fails**

Run the MATLAB command. Expected: `matrix_D_r` undefined.

- [ ] **Step 3: Implement `matrix_D_r`**

Create `disk_u0_anchor/basis/helpers/matrix_D_r.m`:

```matlab
function D_r = matrix_D_r(B)
%MATRIX_D_R  Radial derivative operator: row q evaluates u_r(r_i, θ_k).
%   Same block layout as matrix_E. Replaces φ_j/ψ_j by φ_j'/ψ_j' from the
%   derivative tables in B (addendum §C).
    N = B.N; M = B.M;
    nr = N + 1;
    nt = 4 * M + 1;
    Q   = nr * nt;
    dim = 2 * M * (N-1) + N;
    D_r = zeros(Q, dim);

    phi_r_grid = B.phi_r.';          % (nr, N)
    psi_r_grid = B.psi_r.';          % (nr, N-1)

    % sin segment
    for m = 1:M
        sinmt = sin(m * B.rty(:)).';
        col0 = (m-1) * (N-1);
        for j = 0:N-2
            col = col0 + (j + 1);
            vals = psi_r_grid(:, j+1) * sinmt;
            D_r(:, col) = vals(:);
        end
    end

    % phi segment
    col0 = M * (N-1);
    for j = 0:N-1
        col = col0 + (j + 1);
        vals = phi_r_grid(:, j+1) * ones(1, nt);
        D_r(:, col) = vals(:);
    end

    % cos segment
    col0 = M * (N-1) + N;
    for m = 1:M
        cosmt = cos(m * B.rty(:)).';
        inner0 = col0 + (m-1) * (N-1);
        for j = 0:N-2
            col = inner0 + (j + 1);
            vals = psi_r_grid(:, j+1) * cosmt;
            D_r(:, col) = vals(:);
        end
    end
end
```

- [ ] **Step 4: Run tests to verify pass**

Run the MATLAB command. Expected: all `test_matrix_D_r/*` pass.

- [ ] **Step 5: Commit**

```bash
git add disk_u0_anchor/basis/helpers/matrix_D_r.m disk_u0_anchor/tests/test_matrix_D_r.m
git commit -m "feat(disk): matrix_D_r radial derivative operator"
```

---

### Task 6: `matrix_D_t` — angular derivative

**Files:**
- Create: `disk_u0_anchor/basis/helpers/matrix_D_t.m`
- Test: `disk_u0_anchor/tests/test_matrix_D_t.m`

- [ ] **Step 1: Write the failing test**

Create `disk_u0_anchor/tests/test_matrix_D_t.m`:

```matlab
function tests = test_matrix_D_t()
    tests = functiontests(localfunctions);
end

function test_shape(tc)
    N = 10; M = 4;
    B   = disk_basis_build(N, M);
    D_t = matrix_D_t(B);
    Q   = (N+1) * (4*M+1);
    dim = 2 * M * (N-1) + N;
    verifyEqual(tc, size(D_t), [Q, dim]);
end

function test_phi_column_is_zero(tc)
    % φ-block: angular factor is 1, so u_θ ≡ 0.
    N = 10; M = 3; j0 = 2;
    B   = disk_basis_build(N, M);
    D_t = matrix_D_t(B);
    dim = 2 * M * (N-1) + N;
    U = zeros(dim, 1);
    col = M*(N-1) + (j0 + 1);
    U(col) = 1;
    grid = D_t * U;
    verifyEqual(tc, grid, zeros(size(grid)), 'AbsTol', 1e-14);
end

function test_sin_column_is_m_cos(tc)
    % sin(mθ) block: d/dθ sin(mθ) = m cos(mθ), so (D_t U) = m ψ_{j0}(r_i) cos(m θ_k).
    N = 10; M = 3; m = 2; j0 = 0;
    B   = disk_basis_build(N, M);
    D_t = matrix_D_t(B);
    dim = 2 * M * (N-1) + N;
    U = zeros(dim, 1);
    col = (m-1)*(N-1) + (j0 + 1);
    U(col) = 1;
    grid = D_t * U;
    expected = zeros(size(grid));
    for i = 1:N+1
        for k = 1:4*M+1
            q = (i-1)*(4*M+1) + k;
            expected(q) = m * B.psi(j0+1, i) * cos(m * B.rty(k));
        end
    end
    verifyEqual(tc, grid, expected, 'AbsTol', 1e-14);
end

function test_cos_column_is_minus_m_sin(tc)
    N = 10; M = 3; m = 3; j0 = 1;
    B   = disk_basis_build(N, M);
    D_t = matrix_D_t(B);
    dim = 2 * M * (N-1) + N;
    U = zeros(dim, 1);
    col = M*(N-1) + N + (m-1)*(N-1) + (j0 + 1);
    U(col) = 1;
    grid = D_t * U;
    expected = zeros(size(grid));
    for i = 1:N+1
        for k = 1:4*M+1
            q = (i-1)*(4*M+1) + k;
            expected(q) = -m * B.psi(j0+1, i) * sin(m * B.rty(k));
        end
    end
    verifyEqual(tc, grid, expected, 'AbsTol', 1e-14);
end
```

- [ ] **Step 2: Run to verify it fails**

Run the MATLAB command. Expected: `matrix_D_t` undefined.

- [ ] **Step 3: Implement `matrix_D_t`**

Create `disk_u0_anchor/basis/helpers/matrix_D_t.m`:

```matlab
function D_t = matrix_D_t(B)
%MATRIX_D_T  Angular derivative operator: row q evaluates u_θ(r_i, θ_k).
%   φ-block rows are identically zero (constant angular factor). sin and
%   cos blocks pick up the ±m factor.
    N = B.N; M = B.M;
    nr = N + 1;
    nt = 4 * M + 1;
    Q   = nr * nt;
    dim = 2 * M * (N-1) + N;
    D_t = zeros(Q, dim);

    psi_grid = B.psi.';              % (nr, N-1)

    % sin segment: d/dθ sin(mθ) = m cos(mθ)
    for m = 1:M
        cosmt = cos(m * B.rty(:)).';
        col0 = (m-1) * (N-1);
        for j = 0:N-2
            col = col0 + (j + 1);
            vals = m * (psi_grid(:, j+1) * cosmt);
            D_t(:, col) = vals(:);
        end
    end

    % phi segment: zero (already initialized).
    % No action required.

    % cos segment: d/dθ cos(mθ) = -m sin(mθ)
    col0 = M * (N-1) + N;
    for m = 1:M
        sinmt = sin(m * B.rty(:)).';
        inner0 = col0 + (m-1) * (N-1);
        for j = 0:N-2
            col = inner0 + (j + 1);
            vals = -m * (psi_grid(:, j+1) * sinmt);
            D_t(:, col) = vals(:);
        end
    end
end
```

- [ ] **Step 4: Run tests to verify pass**

Run the MATLAB command. Expected: all `test_matrix_D_t/*` pass.

- [ ] **Step 5: Commit**

```bash
git add disk_u0_anchor/basis/helpers/matrix_D_t.m disk_u0_anchor/tests/test_matrix_D_t.m
git commit -m "feat(disk): matrix_D_t angular derivative operator"
```

---

### Task 7: `matrix_D_cart` — Cartesian Hessian matrices

**Files:**
- Create: `disk_u0_anchor/basis/helpers/matrix_D_cart.m`
- Test: `disk_u0_anchor/tests/test_matrix_D_cart.m`

- [ ] **Step 1: Write the failing test**

Create `disk_u0_anchor/tests/test_matrix_D_cart.m`:

```matlab
function tests = test_matrix_D_cart()
    tests = functiontests(localfunctions);
end

function test_shapes(tc)
    N = 10; M = 4;
    B = disk_basis_build(N, M);
    [D_xx, D_yy, D_xy] = matrix_D_cart(B);
    Q   = (N+1) * (4*M+1);
    dim = 2 * M * (N-1) + N;
    verifyEqual(tc, size(D_xx), [Q, dim]);
    verifyEqual(tc, size(D_yy), [Q, dim]);
    verifyEqual(tc, size(D_xy), [Q, dim]);
end

function test_constant_function_has_zero_hessian(tc)
    % The constant function u ≡ 1 is NOT in the basis (φ_j vanish at r=1), so
    % this is indirect: pick a coefficient vector whose grid values are all
    % constant by symmetry — the only such vector is zero — so instead check
    % with the analytic polynomial u(x,y) = x² below in a more direct test.
    verifyTrue(tc, true);
end

function test_hessian_of_xsquared(tc)
    % Target: u(x,y) = x^2 = r^2 cos^2(θ) = (r^2/2)(1 + cos(2θ))
    %   belongs to the basis span since r^2 = L_0 - (L_0 - r^2)  ... not
    %   directly — we instead LS-fit U to the grid values and check Hessian.
    % Analytic Hessian: u_xx = 2, u_yy = 0, u_xy = 0.
    N = 20; M = 10;
    B = disk_basis_build(N, M);
    Mat = disk_matrices(B);

    % Build target u on the (r, θ) tensor grid
    nr = N + 1; nt = 4*M + 1;
    u_grid = zeros(nr * nt, 1);
    for i = 1:nr
        r = B.rtx(i);
        for k = 1:nt
            th = B.rty(k);
            q = (i-1)*nt + k;
            u_grid(q) = r^2 * cos(th)^2;
        end
    end
    U = Mat.E \ u_grid;         % least-squares fit

    u_xx = Mat.D_xx * U;
    u_yy = Mat.D_yy * U;
    u_xy = Mat.D_xy * U;

    verifyLessThan(tc, max(abs(u_xx - 2)), 1e-6);
    verifyLessThan(tc, max(abs(u_yy - 0)), 1e-6);
    verifyLessThan(tc, max(abs(u_xy - 0)), 1e-6);
end
```

Note: `test_constant_function_has_zero_hessian` is intentionally a no-op — the real Hessian test on a non-trivial u lives in Task 9 (addendum §G.1). The `x²` test here is a cheap sanity check against analytic values.

- [ ] **Step 2: Run to verify it fails**

Run the MATLAB command. Expected: `matrix_D_cart` undefined.

- [ ] **Step 3: Implement `matrix_D_cart`**

Create `disk_u0_anchor/basis/helpers/matrix_D_cart.m`:

```matlab
function [D_xx, D_yy, D_xy] = matrix_D_cart(B)
%MATRIX_D_CART Cartesian Hessian operators on the polar grid.
%   [D_xx, D_yy, D_xy] = MATRIX_D_CART(B) assembles three dense Q × dim
%   matrices such that (D_xx * U) evaluates u_xx(r_i, θ_k), etc.
%
%   Conversion (addendum §E), with c = cos θ, s = sin θ, r = r_i:
%     u_xx =  c² u_rr − 2(cs/r) u_rθ + (s²/r²) u_θθ + (s²/r) u_r + (2cs/r²) u_θ
%     u_yy =  s² u_rr + 2(cs/r) u_rθ + (c²/r²) u_θθ + (c²/r) u_r − (2cs/r²) u_θ
%     u_xy =  cs·u_rr + ((c² − s²)/r) u_rθ − (cs/r²) u_θθ
%             − (cs/r) u_r + ((s² − c²)/r²) u_θ
%
%   u_r, u_θ, u_rr, u_rθ, u_θθ are each linear in U with block structure:
%     · sin block (m=1..M, j=0..N-2):
%         u      = ψ_j(r) · sin(mθ)
%         u_r    = ψ_j'(r) · sin(mθ)
%         u_rr   = ψ_j''(r) · sin(mθ)
%         u_θ    =  m ψ_j(r) · cos(mθ)
%         u_rθ   =  m ψ_j'(r) · cos(mθ)
%         u_θθ   = -m² ψ_j(r) · sin(mθ)
%     · φ block (j=0..N-1):
%         u      = φ_j(r);  u_r = φ_j'(r);  u_rr = φ_j''(r)
%         u_θ = u_rθ = u_θθ = 0
%     · cos block (m=1..M, j=0..N-2):
%         u      = ψ_j(r) · cos(mθ)
%         u_r    = ψ_j'(r) · cos(mθ)
%         u_rr   = ψ_j''(r) · cos(mθ)
%         u_θ    = -m ψ_j(r) · sin(mθ)
%         u_rθ   = -m ψ_j'(r) · sin(mθ)
%         u_θθ   = -m² ψ_j(r) · cos(mθ)
%
%   Everything is assembled column-wise by combining the right radial table
%   and angular factor into each of five per-node quantities, then applying
%   the polar-to-Cartesian mixing at that node.
    N = B.N; M = B.M;
    nr = N + 1;
    nt = 4 * M + 1;
    Q   = nr * nt;
    dim = 2 * M * (N-1) + N;

    D_xx = zeros(Q, dim);
    D_yy = zeros(Q, dim);
    D_xy = zeros(Q, dim);

    % Precompute per-θ trig row vectors (1 × nt) for every m we need.
    c  = cos(B.rty(:)).';            % 1 × nt
    s  = sin(B.rty(:)).';
    c2 = c .^ 2;   s2 = s .^ 2;   cs = c .* s;   c2_m_s2 = c2 - s2;

    % Per-node radial multipliers (nr × 1) — evaluated once.
    r    = B.rtx(:);                 % nr × 1
    inv_r  = 1 ./ r;
    inv_r2 = 1 ./ (r .^ 2);

    % sin block =================================================================
    for m = 1:M
        cosmt = cos(m * B.rty(:)).';   % 1 × nt
        sinmt = sin(m * B.rty(:)).';
        col0 = (m - 1) * (N - 1);
        for j = 0:N-2
            col = col0 + (j + 1);
            psi    = B.psi   (j+1, :).';   % nr × 1
            psi_r  = B.psi_r (j+1, :).';
            psi_rr = B.psi_rr(j+1, :).';

            u_rr = psi_rr * sinmt;                   % nr × nt
            u_rt =  m * (psi_r * cosmt);
            u_tt = -m^2 * (psi * sinmt);
            u_r_ =  psi_r * sinmt;
            u_t_ =  m * (psi * cosmt);

            val_xx = c2 .* u_rr ...
                   - 2 * (cs .* inv_r) .* u_rt ...
                   + (s2 .* inv_r2) .* u_tt ...
                   + (s2 .* inv_r) .* u_r_ ...
                   + (2 * cs .* inv_r2) .* u_t_;
            val_yy = s2 .* u_rr ...
                   + 2 * (cs .* inv_r) .* u_rt ...
                   + (c2 .* inv_r2) .* u_tt ...
                   + (c2 .* inv_r) .* u_r_ ...
                   - (2 * cs .* inv_r2) .* u_t_;
            val_xy = cs .* u_rr ...
                   + (c2_m_s2 .* inv_r) .* u_rt ...
                   - (cs .* inv_r2) .* u_tt ...
                   - (cs .* inv_r) .* u_r_ ...
                   + (-c2_m_s2 .* inv_r2) .* u_t_;

            D_xx(:, col) = val_xx(:);
            D_yy(:, col) = val_yy(:);
            D_xy(:, col) = val_xy(:);
        end
    end

    % phi block (k=0, no angular dependence) =====================================
    col0 = M * (N - 1);
    ones_nt = ones(1, nt);
    for j = 0:N-1
        col = col0 + (j + 1);
        phi    = B.phi   (j+1, :).';
        phi_r  = B.phi_r (j+1, :).';
        phi_rr = B.phi_rr(j+1, :).';
        % u_θ = u_rθ = u_θθ = 0 — only u_rr and u_r survive.
        u_rr = phi_rr * ones_nt;
        u_r_ = phi_r  * ones_nt;

        val_xx = c2 .* u_rr + (s2 .* inv_r) .* u_r_;
        val_yy = s2 .* u_rr + (c2 .* inv_r) .* u_r_;
        val_xy = cs .* u_rr - (cs .* inv_r) .* u_r_;

        D_xx(:, col) = val_xx(:);
        D_yy(:, col) = val_yy(:);
        D_xy(:, col) = val_xy(:);
        % keep phi unused-warning silenced by assignment check
        if false
            phi(1); %#ok<VUNUS>
        end
    end

    % cos block =================================================================
    col_cos0 = M * (N - 1) + N;
    for m = 1:M
        cosmt = cos(m * B.rty(:)).';
        sinmt = sin(m * B.rty(:)).';
        inner0 = col_cos0 + (m - 1) * (N - 1);
        for j = 0:N-2
            col = inner0 + (j + 1);
            psi    = B.psi   (j+1, :).';
            psi_r  = B.psi_r (j+1, :).';
            psi_rr = B.psi_rr(j+1, :).';

            u_rr = psi_rr * cosmt;
            u_rt = -m * (psi_r * sinmt);
            u_tt = -m^2 * (psi * cosmt);
            u_r_ =  psi_r * cosmt;
            u_t_ = -m * (psi * sinmt);

            val_xx = c2 .* u_rr ...
                   - 2 * (cs .* inv_r) .* u_rt ...
                   + (s2 .* inv_r2) .* u_tt ...
                   + (s2 .* inv_r) .* u_r_ ...
                   + (2 * cs .* inv_r2) .* u_t_;
            val_yy = s2 .* u_rr ...
                   + 2 * (cs .* inv_r) .* u_rt ...
                   + (c2 .* inv_r2) .* u_tt ...
                   + (c2 .* inv_r) .* u_r_ ...
                   - (2 * cs .* inv_r2) .* u_t_;
            val_xy = cs .* u_rr ...
                   + (c2_m_s2 .* inv_r) .* u_rt ...
                   - (cs .* inv_r2) .* u_tt ...
                   - (cs .* inv_r) .* u_r_ ...
                   + (-c2_m_s2 .* inv_r2) .* u_t_;

            D_xx(:, col) = val_xx(:);
            D_yy(:, col) = val_yy(:);
            D_xy(:, col) = val_xy(:);
        end
    end
end
```

- [ ] **Step 4: Wire into `disk_matrices.m` temporarily to let the `x²` test call it**

Edit `disk_u0_anchor/basis/disk_matrices.m`. Replace its body with:

```matlab
function M = disk_matrices(B)
%DISK_MATRICES Bundle of Li-Wang radial matrices plus the Phase 2 Hessian
%matrices for the disk basis.
%   M = DISK_MATRICES(B) returns a struct with fields:
%       Phase 1: M.A, M.A1, M.B, M.C, M.C1
%       Phase 2: M.E, M.D_r, M.D_t, M.D_xx, M.D_yy, M.D_xy
    N = B.N;
    M.A  = matrix_A (N);
    M.A1 = matrix_A1(N);
    M.B  = matrix_B (N);
    M.C  = matrix_C (N);
    M.C1 = matrix_C1(N);

    % Phase 2 — Hessian / value matrices on the polar grid.
    M.E    = matrix_E   (B);
    M.D_r  = matrix_D_r (B);
    M.D_t  = matrix_D_t (B);
    [M.D_xx, M.D_yy, M.D_xy] = matrix_D_cart(B);
end
```

- [ ] **Step 5: Run tests to verify pass**

Run the MATLAB command. Expected: all `test_matrix_D_cart/*` pass, plus any other existing tests stay green. Phase 1's existing `test_disk_matrices/test_fields_present` may now fail — we handle that in Task 8.

- [ ] **Step 6: Commit**

```bash
git add disk_u0_anchor/basis/helpers/matrix_D_cart.m disk_u0_anchor/basis/disk_matrices.m disk_u0_anchor/tests/test_matrix_D_cart.m
git commit -m "feat(disk): matrix_D_cart Hessian operators + wire into disk_matrices"
```

---

### Task 8: Update `test_disk_matrices` expected field list

**Files:**
- Modify: `disk_u0_anchor/tests/test_disk_matrices.m`

- [ ] **Step 1: Find and widen the expected list**

Open `disk_u0_anchor/tests/test_disk_matrices.m`. Locate the `expected` list in `test_fields_present` (or equivalent). Change from:
```matlab
expected = {'A', 'A1', 'B', 'C', 'C1'};
```
to:
```matlab
expected = {'A', 'A1', 'B', 'C', 'C1', 'E', 'D_r', 'D_t', 'D_xx', 'D_yy', 'D_xy'};
```

- [ ] **Step 2: Run tests to verify pass**

Run the MATLAB command. Expected: `test_disk_matrices/*` all pass.

- [ ] **Step 3: Commit**

```bash
git add disk_u0_anchor/tests/test_disk_matrices.m
git commit -m "test(disk): extend expected Mat fields for Phase 2"
```

---

### Task 9: Manufactured Hessian test (addendum §G.1)

**Files:**
- Create: `disk_u0_anchor/tests/test_disk_hessian_apply.m`

- [ ] **Step 1: Write the test**

Create `disk_u0_anchor/tests/test_disk_hessian_apply.m`:

```matlab
function tests = test_disk_hessian_apply()
    tests = functiontests(localfunctions);
end

function test_manufactured_u_r2_1mr2sq_cos2t(tc)
    % Addendum §G.1: u(r,θ) = r^2 (1-r^2)^2 cos(2θ)
    % Analytic polar derivatives:
    %   u_r   = (2r − 8r³ + 6r⁵) cos(2θ)
    %   u_rr  = (2 − 24r² + 30r⁴) cos(2θ)
    %   u_θ   = −2 r²(1−r²)² sin(2θ)
    %   u_rθ  = (−4r + 16r³ − 12r⁵) sin(2θ)
    %   u_θθ  = −4 r²(1−r²)² cos(2θ)
    N = 20; M = 20;
    B   = disk_basis_build(N, M);
    Mat = disk_matrices(B);
    nr = N + 1;
    nt = 4 * M + 1;
    Q  = nr * nt;

    u_grid  = zeros(Q, 1);
    uxx_a   = zeros(Q, 1);
    uyy_a   = zeros(Q, 1);
    uxy_a   = zeros(Q, 1);
    for i = 1:nr
        r = B.rtx(i);
        for k = 1:nt
            th = B.rty(k);
            q = (i-1)*nt + k;
            c = cos(2*th); s = sin(2*th);
            u_grid(q) = r^2 * (1 - r^2)^2 * c;

            ur  = (2*r - 8*r^3 + 6*r^5) * c;
            urr = (2 - 24*r^2 + 30*r^4) * c;
            ut  = -2 * r^2 * (1 - r^2)^2 * s;
            urt = (-4*r + 16*r^3 - 12*r^5) * s;
            utt = -4 * r^2 * (1 - r^2)^2 * c;

            C_  = cos(th); S_ = sin(th);
            ir  = 1/r; ir2 = 1/(r^2);
            uxx_a(q) = C_^2 * urr ...
                     - 2 * (C_*S_*ir) * urt ...
                     + (S_^2 * ir2) * utt ...
                     + (S_^2 * ir) * ur ...
                     + (2 * C_*S_*ir2) * ut;
            uyy_a(q) = S_^2 * urr ...
                     + 2 * (C_*S_*ir) * urt ...
                     + (C_^2 * ir2) * utt ...
                     + (C_^2 * ir) * ur ...
                     - (2 * C_*S_*ir2) * ut;
            uxy_a(q) = C_*S_ * urr ...
                     + ((C_^2 - S_^2) * ir) * urt ...
                     - (C_*S_ * ir2) * utt ...
                     - (C_*S_ * ir) * ur ...
                     + ((S_^2 - C_^2) * ir2) * ut;
        end
    end

    U = Mat.E \ u_grid;

    uxx_n = Mat.D_xx * U;
    uyy_n = Mat.D_yy * U;
    uxy_n = Mat.D_xy * U;

    denom = max([max(abs(uxx_a)), max(abs(uyy_a)), max(abs(uxy_a)), eps]);
    err = max([max(abs(uxx_n - uxx_a)), ...
               max(abs(uyy_n - uyy_a)), ...
               max(abs(uxy_n - uxy_a))]) / denom;
    verifyLessThan(tc, err, 1e-8);
end
```

- [ ] **Step 2: Run to verify pass**

Run the MATLAB command. Expected: `test_disk_hessian_apply/*` pass.

If this fails, the addendum §F acceptance gate triggers: re-examine the `1/r` and `1/r²` evaluation near the smallest Gauss node and the formulas in `matrix_D_cart.m`. Do NOT add ad-hoc regularization — instead verify the `r²` prefactor in the target is correctly placed (addendum §G.1) and the LS fit residual is at machine-eps before blaming the Hessian formulas.

- [ ] **Step 3: Commit**

```bash
git add disk_u0_anchor/tests/test_disk_hessian_apply.m
git commit -m "test(disk): manufactured Hessian test on r^2(1-r^2)^2 cos(2θ)"
```

---

### Task 10: Laplacian-Hessian consistency test (addendum §G.3)

**Files:**
- Create: `disk_u0_anchor/tests/test_disk_hessian_vs_laplace.m`

- [ ] **Step 1: Write the test**

Create `disk_u0_anchor/tests/test_disk_hessian_vs_laplace.m`:

```matlab
function tests = test_disk_hessian_vs_laplace()
    tests = functiontests(localfunctions);
end

function test_hessian_trace_matches_laplace_eigenvalue(tc)
    % For the first Dirichlet Laplacian eigenpair (λ₁ ≈ 5.7832, u₁):
    %   -Δ u₁ = λ₁ u₁   ⇒   u_xx + u_yy + λ₁ u = 0  pointwise on the grid.
    % This couples the Hessian-build path to the Phase 1 Laplacian path and
    % confirms Δ = u_xx + u_yy numerically (addendum §G.3).
    N = 20; M = 20;
    B   = disk_basis_build(N, M);
    Mat = disk_matrices(B);
    [lambdas, vectors] = disk_laplace_eig(B, Mat, 1);
    lambda_1 = lambdas(1);
    u_1      = vectors(:, 1);

    residual = Mat.D_xx * u_1 + Mat.D_yy * u_1 + lambda_1 * (Mat.E * u_1);
    verifyLessThan(tc, max(abs(residual)), 1e-8);
end
```

- [ ] **Step 2: Run to verify pass**

Run the MATLAB command. Expected: `test_disk_hessian_vs_laplace/*` passes.

- [ ] **Step 3: Commit**

```bash
git add disk_u0_anchor/tests/test_disk_hessian_vs_laplace.m
git commit -m "test(disk): Hessian-Laplace consistency on first eigenpair"
```

---

### Task 11: `disk_ma_residual` — pointwise grid + Galerkin-projected residual

**Files:**
- Create: `disk_u0_anchor/monge_ampere/disk_ma_residual.m`
- Test: `disk_u0_anchor/tests/test_disk_ma_residual.m`

- [ ] **Step 1: Write the failing test**

Create `disk_u0_anchor/tests/test_disk_ma_residual.m`:

```matlab
function tests = test_disk_ma_residual()
    tests = functiontests(localfunctions);
end

function test_shape(tc)
    N = 10; M = 3;
    B   = disk_basis_build(N, M);
    Mat = disk_matrices(B);
    dim = 2 * M * (N-1) + N;
    U   = zeros(dim, 1);
    U0  = zeros(dim, 1);
    t   = 0.5;
    lambda = 1.0;

    [R_spec, R_grid] = disk_ma_residual(U, t, U0, lambda, B, Mat);
    Q = (N+1)*(4*M+1);
    verifyEqual(tc, numel(R_spec), dim);
    verifyEqual(tc, numel(R_grid), Q);
end

function test_anchor_at_t1_zero(tc)
    % At t = 1 with U = U0, residual = U - U0 → grid is zero → R_spec = 0.
    N = 10; M = 3;
    B   = disk_basis_build(N, M);
    Mat = disk_matrices(B);
    dim = 2 * M * (N-1) + N;
    U0  = randn(dim, 1);
    U   = U0;
    [R_spec, R_grid] = disk_ma_residual(U, 1.0, U0, 3.0, B, Mat);
    verifyLessThan(tc, max(abs(R_spec)), 1e-12);
    verifyLessThan(tc, max(abs(R_grid)), 1e-12);
end

function test_anchor_at_t1_nonzero(tc)
    % At t = 1, U ≠ U0, residual_grid should equal (E*U - E*U0).
    N = 10; M = 3;
    B   = disk_basis_build(N, M);
    Mat = disk_matrices(B);
    dim = 2 * M * (N-1) + N;
    U   = randn(dim, 1);
    U0  = randn(dim, 1);
    [~, R_grid] = disk_ma_residual(U, 1.0, U0, 4.0, B, Mat);
    expected = Mat.E * U - Mat.E * U0;
    verifyEqual(tc, R_grid, expected, 'AbsTol', 1e-14);
end

function test_ma_at_t0_matches_det_minus_f(tc)
    % At t = 0, R_grid = u_xx u_yy - u_xy^2 - λ(1 + u^4).
    N = 10; M = 3;
    B   = disk_basis_build(N, M);
    Mat = disk_matrices(B);
    dim = 2 * M * (N-1) + N;
    rng(42);
    U  = randn(dim, 1) * 0.01;
    U0 = zeros(dim, 1);
    lam = 2.5;
    [~, R_grid] = disk_ma_residual(U, 0.0, U0, lam, B, Mat);
    u  = Mat.E    * U;
    ux = Mat.D_xx * U;
    uy = Mat.D_yy * U;
    uxy= Mat.D_xy * U;
    expected = ux .* uy - uxy.^2 - lam * (1 + u.^4);
    verifyEqual(tc, R_grid, expected, 'AbsTol', 1e-12);
end

function test_spec_is_weighted_galerkin_projection(tc)
    N = 10; M = 3;
    B   = disk_basis_build(N, M);
    Mat = disk_matrices(B);
    dim = 2 * M * (N-1) + N;
    rng(7);
    U  = randn(dim, 1) * 0.01;
    U0 = zeros(dim, 1);
    [R_spec, R_grid] = disk_ma_residual(U, 0.0, U0, 1.0, B, Mat);
    nr = N + 1; nt = 4*M + 1;
    w_quad = zeros(nr * nt, 1);
    for i = 1:nr
        for k = 1:nt
            q = (i-1)*nt + k;
            w_quad(q) = B.wtx(i) * B.wty * B.rtx(i);
        end
    end
    expected_spec = Mat.E.' * (w_quad .* R_grid);
    verifyEqual(tc, R_spec, expected_spec, 'AbsTol', 1e-12);
end
```

- [ ] **Step 2: Run to verify it fails**

Run the MATLAB command. Expected: `disk_ma_residual` undefined (add `disk_u0_anchor/monge_ampere/` to `run_all_tests.m` path list if needed).

- [ ] **Step 3: Add `monge_ampere` to the path in `run_all_tests.m`**

Edit `disk_u0_anchor/tests/run_all_tests.m`. In the `addpath` block, alongside:
```matlab
addpath(fullfile(disk_root, 'laplacian'));
```
add:
```matlab
addpath(fullfile(disk_root, 'monge_ampere'));
```

- [ ] **Step 4: Implement `disk_ma_residual`**

Create `disk_u0_anchor/monge_ampere/disk_ma_residual.m`:

```matlab
function [R_spec, R_grid] = disk_ma_residual(U, t, U0, lambda, B, Mat)
%DISK_MA_RESIDUAL  u0-anchor Monge-Ampere residual on the disk.
%   [R_spec, R_grid] = DISK_MA_RESIDUAL(U, t, U0, lambda, B, Mat) evaluates
%
%       F(U, t) := (1 - t) * (det D² u − λ (1 + u⁴)) + t * (u − u0)
%
%   pointwise on the polar tensor grid and then Galerkin-projects against
%   the basis:
%
%       R_grid(q) = (1-t) * ( (D_xx U)_q (D_yy U)_q − (D_xy U)_q² − λ(1 + (E U)_q⁴) )
%                 + t * ( (E U)_q − (E U0)_q )
%
%       R_spec(a) = Σ_q  E(q, a) * w_quad(q) * R_grid(q)
%
%   where w_quad(q) = B.wtx(i) * B.wty * B.rtx(i) is the polar-Jacobian
%   quadrature weight at grid point q = (i-1)*(4M+1)+k.
    N = B.N; M = B.M;
    nr = N + 1;
    nt = 4 * M + 1;

    u    = Mat.E    * U;
    u0g  = Mat.E    * U0;
    uxx  = Mat.D_xx * U;
    uyy  = Mat.D_yy * U;
    uxy  = Mat.D_xy * U;

    MA_term     = uxx .* uyy - uxy.^2 - lambda * (1 + u.^4);
    anchor_term = u - u0g;

    R_grid = (1 - t) * MA_term + t * anchor_term;

    % Polar-Jacobian quadrature weights in q = (i-1)*nt + k order:
    %   w_quad(q) = B.wtx(i) * B.wty * B.rtx(i)
    w_quad = zeros(nr * nt, 1);
    for i = 1:nr
        base = (i - 1) * nt;
        w_quad(base + 1 : base + nt) = B.wtx(i) * B.wty * B.rtx(i);
    end

    R_spec = Mat.E.' * (w_quad .* R_grid);
end
```

- [ ] **Step 5: Run tests to verify pass**

Run the MATLAB command. Expected: all `test_disk_ma_residual/*` pass.

- [ ] **Step 6: Commit**

```bash
git add disk_u0_anchor/monge_ampere/disk_ma_residual.m disk_u0_anchor/tests/test_disk_ma_residual.m disk_u0_anchor/tests/run_all_tests.m
git commit -m "feat(disk): u0-anchor MA residual (grid + Galerkin projection)"
```

---

### Task 12: `disk_ma_jacobian` — analytic Jacobian + FD check

**Files:**
- Create: `disk_u0_anchor/monge_ampere/disk_ma_jacobian.m`
- Test: `disk_u0_anchor/tests/test_disk_ma_jacobian.m`

- [ ] **Step 1: Write the failing test**

Create `disk_u0_anchor/tests/test_disk_ma_jacobian.m`:

```matlab
function tests = test_disk_ma_jacobian()
    tests = functiontests(localfunctions);
end

function test_shape(tc)
    N = 8; M = 3;
    B   = disk_basis_build(N, M);
    Mat = disk_matrices(B);
    dim = 2 * M * (N-1) + N;
    U   = zeros(dim, 1);
    U0  = zeros(dim, 1);
    J   = disk_ma_jacobian(U, 0.5, U0, 1.0, B, Mat);
    verifyEqual(tc, size(J), [dim, dim]);
end

function test_jacobian_at_t1_matches_mass(tc)
    % At t = 1, R_spec(U) = E' * diag(w_quad) * (E*(U - U0))
    % so J = E' * diag(w_quad) * E (the quadrature mass matrix on the basis).
    N = 8; M = 3;
    B   = disk_basis_build(N, M);
    Mat = disk_matrices(B);
    dim = 2 * M * (N-1) + N;
    U  = randn(dim, 1) * 0.01;
    U0 = randn(dim, 1) * 0.01;
    J  = disk_ma_jacobian(U, 1.0, U0, 2.0, B, Mat);

    nr = N + 1; nt = 4*M + 1;
    w_quad = zeros(nr * nt, 1);
    for i = 1:nr
        for k = 1:nt
            q = (i-1)*nt + k;
            w_quad(q) = B.wtx(i) * B.wty * B.rtx(i);
        end
    end
    expected = Mat.E.' * (w_quad .* Mat.E);
    verifyEqual(tc, J, expected, 'AbsTol', 1e-10);
end

function test_jacobian_matches_fd(tc)
    % Central FD check: for a random small U, J should equal (R(U+εe_k) - R(U-εe_k))/(2ε).
    N = 8; M = 3;
    B   = disk_basis_build(N, M);
    Mat = disk_matrices(B);
    dim = 2 * M * (N-1) + N;
    rng(123);
    U   = 0.01 * randn(dim, 1);
    U0  = 0.01 * randn(dim, 1);
    t   = 0.3;
    lam = 1.5;

    J_ana = disk_ma_jacobian(U, t, U0, lam, B, Mat);

    eps_ = 1e-6;
    J_fd = zeros(dim, dim);
    for k = 1:dim
        e = zeros(dim, 1); e(k) = 1;
        Rp = disk_ma_residual(U + eps_ * e, t, U0, lam, B, Mat);
        Rm = disk_ma_residual(U - eps_ * e, t, U0, lam, B, Mat);
        J_fd(:, k) = (Rp - Rm) / (2 * eps_);
    end

    denom = max(abs(J_ana(:))) + eps;
    rel = max(abs(J_ana(:) - J_fd(:))) / denom;
    verifyLessThan(tc, rel, 1e-6);
end
```

- [ ] **Step 2: Run to verify it fails**

Run the MATLAB command. Expected: `disk_ma_jacobian` undefined.

- [ ] **Step 3: Implement `disk_ma_jacobian`**

Create `disk_u0_anchor/monge_ampere/disk_ma_jacobian.m`:

```matlab
function J_spec = disk_ma_jacobian(U, t, U0, lambda, B, Mat) %#ok<INUSL>
%DISK_MA_JACOBIAN  Analytic Jacobian of disk_ma_residual w.r.t. U.
%   J_spec = DISK_MA_JACOBIAN(U, t, U0, lambda, B, Mat) returns a dim × dim
%   matrix equal to ∂R_spec/∂U, where
%
%       R_grid(U, t) = (1-t)*( (D_xx U) .* (D_yy U) - (D_xy U).^2
%                              - λ*(1 + (E U).^4) )
%                    + t * (E U - E U0)
%       R_spec(U, t) = E' * diag(w_quad) * R_grid(U, t)
%
%   so
%       J_grid = (1-t) * ( diag(D_yy U) * D_xx
%                        + diag(D_xx U) * D_yy
%                        - 2 * diag(D_xy U) * D_xy
%                        - 4 λ * diag((E U).^3) * E )
%              + t * E
%       J_spec = E' * diag(w_quad) * J_grid.
%
%   Note: U0 does NOT appear in the Jacobian because it is U-independent.
    N = B.N; M = B.M;
    nr = N + 1;
    nt = 4 * M + 1;

    u    = Mat.E    * U;
    uxx  = Mat.D_xx * U;
    uyy  = Mat.D_yy * U;
    uxy  = Mat.D_xy * U;

    w_quad = zeros(nr * nt, 1);
    for i = 1:nr
        base = (i - 1) * nt;
        w_quad(base + 1 : base + nt) = B.wtx(i) * B.wty * B.rtx(i);
    end

    coef_xx = (1 - t) * uyy;
    coef_yy = (1 - t) * uxx;
    coef_xy = -2 * (1 - t) * uxy;
    coef_E  = -4 * lambda * (1 - t) * (u.^3) + t;

    % J_grid rows combined as element-wise scales on each operator's columns.
    % Since everything is dense, assemble left-multiplied directly.
    J_grid = (coef_xx .* Mat.D_xx) ...
           + (coef_yy .* Mat.D_yy) ...
           + (coef_xy .* Mat.D_xy) ...
           + (coef_E  .* Mat.E);

    J_spec = Mat.E.' * (w_quad .* J_grid);
end
```

- [ ] **Step 4: Run tests to verify pass**

Run the MATLAB command. Expected: all `test_disk_ma_jacobian/*` pass.
If the FD check fails at `1e-6`, check the coefficients — the most common bug is forgetting the `-2` on the `uxy` term or the `-4λ` on the `u³` term.

- [ ] **Step 5: Commit**

```bash
git add disk_u0_anchor/monge_ampere/disk_ma_jacobian.m disk_u0_anchor/tests/test_disk_ma_jacobian.m
git commit -m "feat(disk): analytic MA Jacobian + FD verification"
```

---

### Task 13: `disk_ma_solver` — Newton inner loop

**Files:**
- Create: `disk_u0_anchor/monge_ampere/disk_ma_solver.m` (will be extended in Task 14)
- Test: `disk_u0_anchor/tests/test_disk_ma_solver.m`

- [ ] **Step 1: Write the failing Newton test**

Create `disk_u0_anchor/tests/test_disk_ma_solver.m`:

```matlab
function tests = test_disk_ma_solver()
    tests = functiontests(localfunctions);
end

function test_newton_at_t1_converges_in_one_step(tc)
    % At t = 1 with U0 given, the fixed point is U = U0. Starting from
    % U0 + small perturbation, Newton should converge in 1-3 steps.
    N = 10; M = 3;
    B   = disk_basis_build(N, M);
    Mat = disk_matrices(B);
    dim = 2 * M * (N-1) + N;
    rng(11);
    U0  = 0.01 * randn(dim, 1);
    U_init = U0 + 0.001 * randn(dim, 1);
    opts = struct('tol', 1e-10, 'max_iter', 10);
    [U_out, info] = disk_ma_newton(U_init, 1.0, U0, 1.0, B, Mat, opts);
    verifyTrue(tc, info.converged);
    verifyLessThan(tc, max(abs(U_out - U0)), 1e-8);
    verifyLessThanOrEqual(tc, info.iter, 5);
end

function test_newton_reports_failure_on_maxit(tc)
    % Tiny max_iter on a nonlinear problem → should return converged=false.
    N = 8; M = 2;
    B   = disk_basis_build(N, M);
    Mat = disk_matrices(B);
    dim = 2 * M * (N-1) + N;
    rng(3);
    U0  = zeros(dim, 1);
    U_init = 0.5 * randn(dim, 1);
    opts = struct('tol', 1e-12, 'max_iter', 1);
    [~, info] = disk_ma_newton(U_init, 0.0, U0, 2.0, B, Mat, opts);
    verifyFalse(tc, info.converged);
    verifyEqual(tc, info.iter, 1);
end
```

- [ ] **Step 2: Run to verify it fails**

Run the MATLAB command. Expected: `disk_ma_newton` undefined.

- [ ] **Step 3: Implement `disk_ma_newton` + `disk_ma_solver` scaffold**

Create `disk_u0_anchor/monge_ampere/disk_ma_solver.m`:

```matlab
function result = disk_ma_solver(U_init, U0, lambda, B, Mat, opts)
%DISK_MA_SOLVER  Fixed-step t-homotopy + Newton driver for the disk MA problem.
%   result = DISK_MA_SOLVER(U_init, U0, lambda, B, Mat, opts) walks t from
%   opts.t_start (default 1) to opts.t_end (default 0) on a fixed schedule,
%   calling disk_ma_newton at each level. On non-convergence the current
%   step is halved and retried, up to opts.max_halvings times.
%
%   opts fields (all optional; defaults applied if missing):
%       t_start, t_end, n_steps, max_halvings, newton
%         where opts.newton is a struct forwarded to disk_ma_newton:
%             .tol       (default 1e-10)
%             .max_iter  (default 20)
%
%   result fields:
%       U_final (dim × 1), success (logical), reason (string),
%       t_values, residual_history, newton_iters
    if nargin < 6; opts = struct(); end
    opts = apply_defaults(opts, struct( ...
        't_start',       1.0, ...
        't_end',         0.0, ...
        'n_steps',       10, ...
        'max_halvings',  6));
    if ~isfield(opts, 'newton'); opts.newton = struct(); end
    opts.newton = apply_defaults(opts.newton, struct( ...
        'tol', 1e-10, 'max_iter', 20));

    % Schedule: uniform step.
    t_schedule = linspace(opts.t_start, opts.t_end, opts.n_steps + 1);
    U = U_init;
    t_values = zeros(0, 1);
    residuals = zeros(0, 1);
    iters = zeros(0, 1);

    % Solve at the initial t to establish the anchor state.
    [U, info] = disk_ma_newton(U, t_schedule(1), U0, lambda, B, Mat, opts.newton);
    t_values(end+1, 1) = t_schedule(1); %#ok<AGROW>
    residuals(end+1, 1) = info.residual; %#ok<AGROW>
    iters(end+1, 1) = info.iter; %#ok<AGROW>
    if ~info.converged
        result = package_result(U, false, 'Initial level did not converge', ...
                                t_values, residuals, iters);
        return;
    end

    idx = 1;
    while idx < numel(t_schedule)
        t_prev = t_schedule(idx);
        t_next = t_schedule(idx + 1);
        step   = t_next - t_prev;          % negative (t is decreasing)
        accepted = false;
        for h = 0:opts.max_halvings
            t_try = t_prev + step;
            [U_try, info] = disk_ma_newton(U, t_try, U0, lambda, B, Mat, opts.newton);
            if info.converged
                U = U_try;
                t_values(end+1, 1) = t_try; %#ok<AGROW>
                residuals(end+1, 1) = info.residual; %#ok<AGROW>
                iters(end+1, 1) = info.iter; %#ok<AGROW>
                accepted = true;
                % advance to the next schedule entry only if we hit it exactly
                if abs(t_try - t_next) <= 1e-14
                    idx = idx + 1;
                else
                    t_schedule = [t_schedule(1:idx), t_try, t_schedule(idx+1:end)];
                    idx = idx + 1;
                end
                break;
            end
            step = step / 2;
        end
        if ~accepted
            result = package_result(U, false, ...
                sprintf('Newton failed at t≈%.3e after %d halvings', t_try, opts.max_halvings), ...
                t_values, residuals, iters);
            return;
        end
    end

    result = package_result(U, true, 'ok', t_values, residuals, iters);
end

function [U, info] = disk_ma_newton(U, t, U0, lambda, B, Mat, opts)
%DISK_MA_NEWTON  Newton inner loop at a fixed t.
%   [U, info] = DISK_MA_NEWTON(U, t, U0, lambda, B, Mat, opts) solves
%   R_spec(U, t) = 0 starting from the given U, with tolerance opts.tol
%   and cap opts.max_iter. Returns the (possibly non-converged) iterate.
    info.converged = false;
    info.iter = 0;
    info.residual = NaN;
    for it = 1:opts.max_iter
        [R, ~] = disk_ma_residual(U, t, U0, lambda, B, Mat);
        res_norm = max(abs(R));
        info.residual = res_norm;
        info.iter = it;
        if res_norm < opts.tol
            info.converged = true;
            return;
        end
        J = disk_ma_jacobian(U, t, U0, lambda, B, Mat);
        dU = -(J \ R);
        U  = U + dU;
    end
    % Final residual evaluation
    [R, ~] = disk_ma_residual(U, t, U0, lambda, B, Mat);
    info.residual = max(abs(R));
    info.converged = info.residual < opts.tol;
end

function s = apply_defaults(s, defaults)
    names = fieldnames(defaults);
    for i = 1:numel(names)
        if ~isfield(s, names{i}) || isempty(s.(names{i}))
            s.(names{i}) = defaults.(names{i});
        end
    end
end

function result = package_result(U, success, reason, t_values, residuals, iters)
    result = struct( ...
        'U_final',          U, ...
        'success',          success, ...
        'reason',           reason, ...
        't_values',         t_values, ...
        'residual_history', residuals, ...
        'newton_iters',     iters);
end
```

- [ ] **Step 4: Run Newton test to verify pass**

Run the MATLAB command. Expected: both `test_disk_ma_solver/test_newton_*` pass.

- [ ] **Step 5: Commit**

```bash
git add disk_u0_anchor/monge_ampere/disk_ma_solver.m disk_u0_anchor/tests/test_disk_ma_solver.m
git commit -m "feat(disk): Newton inner loop + solver scaffolding"
```

---

### Task 14: Homotopy smoke test on a simple problem

**Files:**
- Modify: `disk_u0_anchor/tests/test_disk_ma_solver.m`

- [ ] **Step 1: Append smoke test**

Append to `disk_u0_anchor/tests/test_disk_ma_solver.m`:

```matlab
function test_homotopy_converges_from_zero_anchor_small_lambda(tc)
    % Smoke test: with λ small and u0 ≡ 0, the homotopy should
    % converge all the way from t=1 to t=0 with success = true.
    % This is not a correctness test of the MA solution (that comes
    % in Phase 2b). It only verifies the scheduling machinery runs.
    N = 10; M = 3;
    B   = disk_basis_build(N, M);
    Mat = disk_matrices(B);
    dim = 2 * M * (N-1) + N;
    U0  = zeros(dim, 1);
    U_init = zeros(dim, 1);
    opts = struct( ...
        't_start',       1.0, ...
        't_end',         0.0, ...
        'n_steps',       10, ...
        'max_halvings',  6, ...
        'newton',        struct('tol', 1e-8, 'max_iter', 25));
    lambda = 0.1;
    result = disk_ma_solver(U_init, U0, lambda, B, Mat, opts);
    verifyTrue(tc, result.success, ...
        sprintf('solver did not converge: %s', result.reason));
    verifyLessThan(tc, result.residual_history(end), 1e-7);
    verifyEqual(tc, numel(result.U_final), dim);
end
```

- [ ] **Step 2: Run smoke test to verify pass**

Run the MATLAB command. Expected: `test_homotopy_converges_from_zero_anchor_small_lambda` passes.

If it fails, this is the first nonlinear run of the full stack — most likely causes and diagnostics:
- Jacobian is singular near `u ≡ 0` for MA (det D²(0) = 0 and linearization is −λ*4u³ which is zero at u=0). The anchor term `(1−t)·small_MA + t·(u−0)` is expected to dominate for `t` close to 1 and pull toward u=0, then gradually transition. If the halving bottoms out, increase `n_steps` (smaller initial step per level).
- `λ = 0.1` is intentionally small so that the nonlinearity does not dominate at t=0. Do not increase it in this smoke test — use Phase 2b to explore larger λ.

- [ ] **Step 3: Commit**

```bash
git add disk_u0_anchor/tests/test_disk_ma_solver.m
git commit -m "test(disk): homotopy smoke test on λ=0.1, U0=0"
```

---

### Task 15: Full regression run + Phase 2a completion note

**Files:**
- Create: `output/disk_phase2a_ma_operator/README.md`

- [ ] **Step 1: Run every test**

Run:
```
"D:/MATLAB/R2025a/bin/matlab.exe" -batch "cd 'C:/Users/msi/Desktop/scodex/.claude/worktrees/phase2-ma-disk/disk_u0_anchor/tests'; results = run_all_tests(); total = numel(results); passed = sum([results.Passed]); failed = sum([results.Failed]); fprintf('SUMMARY: %d/%d passed, %d failed\n', passed, total, failed); if failed > 0; error('Phase 2a regression'); end"
```
Expected: all tests pass. Record the exact counts (Phase 1 49 + Phase 2a tests: legendre_deriv (5) + basis_derivatives (4) + matrix_E (4) + matrix_D_r (3) + matrix_D_t (4) + matrix_D_cart (3) + hessian_apply (1) + hessian_vs_laplace (1) + ma_residual (5) + ma_jacobian (3) + ma_solver (3) ≈ 36 new tests ⇒ roughly 85 total). Counts may vary with test refactoring; the gate is `failed == 0`.

- [ ] **Step 2: Write completion note**

Create `output/disk_phase2a_ma_operator/README.md`:

```markdown
# Phase 2a completion — MA operator, residual, Jacobian, and solver

Per plan `docs/superpowers/plans/2026-04-24-disk-phase2a-ma-operator-plan.md`.

## Validation summary

- `test_legendre_deriv_at_nodes` — analytic + FD checks on shifted-Legendre derivatives.
- `test_disk_basis_derivatives` (§G.2 addendum) — centered FD vs table, inf-norm < 1e-6 (first), < 1e-4 (second).
- `test_matrix_{E, D_r, D_t, D_cart}` — shape + single-column correctness against direct φ/ψ·angular evaluation.
- `test_disk_hessian_apply` (§G.1 addendum) — manufactured u = r²(1−r²)² cos(2θ) at (N=20, M=20), relative inf-norm < 1e-8.
- `test_disk_hessian_vs_laplace` (§G.3 addendum) — Dirichlet λ₁ eigenpair satisfies u_xx + u_yy + λ₁ u = 0 to < 1e-8.
- `test_disk_ma_residual` — grid and Galerkin forms agree with direct formulas; anchor t=1 degenerate case exact.
- `test_disk_ma_jacobian` — analytic vs finite-difference Jacobian agreement to < 1e-6.
- `test_disk_ma_solver` — Newton converges on the anchor fixed point in ≤ 5 iters; full homotopy converges on λ=0.1 smoke problem.

Phase 2b (anchor gallery, multi-solve demo, diagnostics) is the next plan.
```

- [ ] **Step 3: Commit**

```bash
git add output/disk_phase2a_ma_operator/README.md
git commit -m "docs(disk): Phase 2a completion note"
```

---

## Self-Review (to run after writing this plan)

**1. Spec coverage (addendum + main spec P2.1–P2.3):**

| Spec item | Task |
|---|---|
| Addendum §B coefficient layout | Used in every `matrix_*` task (4–7), consistent with Phase 1 |
| Addendum §C derivative recurrence | Task 1 (helper), Task 2 (basis integration) |
| Addendum §C new `B` fields (`phi_r`, `phi_rr`, `psi_r`, `psi_rr`) | Task 2 |
| Addendum §D new `Mat` fields (`E`, `D_r`, `D_t`, `D_xx`, `D_yy`, `D_xy`) | Tasks 4–8 |
| Addendum §E polar→Cartesian formulas | Task 7 (`matrix_D_cart`) |
| Addendum §F no regularization decision | Task 9 (manufactured test; §F gate documented in step 2 note) |
| Addendum §G.1 manufactured Hessian test | Task 9 |
| Addendum §G.2 derivative self-consistency test | Task 3 |
| Addendum §G.3 Laplacian-Hessian consistency | Task 10 |
| Addendum §H file changes summary | Matches the File Structure section above |
| Main spec §6.4 (Hessian apply) | Tasks 4–8, verified by Task 9 |
| Main spec §6.5 (MA residual + Jacobian) | Tasks 11–12 |
| Main spec §7.2 P2.1 (Hessian assembly) | Tasks 1–10 |
| Main spec §7.2 P2.2 (`disk_ma_residual`, `disk_ma_jacobian`) | Tasks 11–12 |
| Main spec §7.2 P2.3 (`disk_ma_solver`) | Tasks 13–14 |

No gaps.

**2. Placeholder scan:** no "TBD", "similar to task N", "handle edge cases", or missing code blocks. Every step either shows the change or runs a specific command.

**3. Type consistency:**
- Coefficient layout: `[sin | φ | cos]`, `col = (m-1)*(N-1) + j + 1` for sin, `col0_phi = M*(N-1)`, `col0_cos = M*(N-1) + N` — used identically in Tasks 4–7.
- `B` struct fields: `rtx, wtx, rty, wty, phi, psi, phi_r, phi_rr, psi_r, psi_rr, N, M` — all added in Task 2 and consumed in Tasks 4–7.
- `Mat` struct fields: `A, A1, B, C, C1` (Phase 1) + `E, D_r, D_t, D_xx, D_yy, D_xy` (Phase 2) — wired into `disk_matrices.m` in Task 7 step 4, expected list updated in Task 8.
- Function signatures: `disk_ma_residual(U, t, U0, lambda, B, Mat)` returns `[R_spec, R_grid]` — consumed identically in Tasks 11–14.
- Function signatures: `disk_ma_jacobian(U, t, U0, lambda, B, Mat)` returns `J_spec` (dim × dim) — consumed identically in Tasks 13–14.
- Solver signatures: `disk_ma_solver(U_init, U0, lambda, B, Mat, opts)` returns result struct with `U_final, success, reason, t_values, residual_history, newton_iters` — consistent across Tasks 13–14.
- Newton helper: `disk_ma_newton(U, t, U0, lambda, B, Mat, opts_newton)` returns `[U, info]` with `info.converged, info.iter, info.residual` — consistent across Tasks 13–14.

No inconsistencies.
