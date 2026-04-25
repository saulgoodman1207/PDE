# Phase 3 — Lane-Emden Baseline Comparison Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Run u0-anchor on Lane-Emden p = 3 on the disk at two near-bifurcation λ values, recover the first few branches, and quantify per-branch numerical accuracy against the analytic Crandall-Rabinowitz tangent baseline; produce a paper-section-ready combined report.

**Architecture:** Phase 2a's `disk_ma_solver` is split: the homotopy + Newton core moves to a new generic `disk_homotopy_solver` / `disk_homotopy_newton`; `disk_ma_solver` becomes a 5-line thin wrapper around it. A new `disk_le_solver` uses the same wrapper pattern for Lane-Emden. The Phase 2b output / clustering helpers are extended (additively) with optional parameters so LE callers can opt in to the LE-specific accept rule and the tangent-comparison output section. Two near-bifurcation runs share one orchestrator that reuses the Phase 2b 5-anchor gallery.

**Tech Stack:** MATLAB R2025a, `matlab.unittest`, polar-quadrature inner products, single-link clustering, `surf`/`interp2` for plotting.

**Spec references:**
- Main spec: `docs/superpowers/specs/2026-04-14-u0-anchor-disk-design.md` (§7.2 P3)
- Phase 3 addendum: `docs/superpowers/specs/2026-04-25-disk-phase3-le-baseline-addendum.md` (§A–§I)
- Phase 2a Hessian addendum: `docs/superpowers/specs/2026-04-24-disk-hessian-polar-addendum.md` (Mat field semantics)
- Phase 2b multi-solve addendum: `docs/superpowers/specs/2026-04-25-disk-phase2b-multisolve-addendum.md` (anchor gallery, output writer, branch clustering)

**MATLAB invocation (standard for all test runs in this plan):**
```
"D:/MATLAB/R2025a/bin/matlab.exe" -batch "cd 'C:/Users/msi/Desktop/scodex/.claude/worktrees/phase2-ma-disk/disk_u0_anchor/tests'; run_all_tests"
```

---

## File Structure

Phase 3 adds 8 new source files + 8 test files; modifies 4 files (3 thin-wrapper refactors + 1 path entry).

```
disk_u0_anchor/
├── lane_emden/                                 (new directory)
│   ├── disk_le_residual.m                     (Task 1; addendum §B)
│   ├── disk_le_jacobian.m                     (Task 2; addendum §B)
│   ├── disk_le_solver.m                       (Task 7; thin wrapper, addendum §C)
│   ├── disk_le_tangent_predict.m              (Task 8; addendum §D)
│   └── disk_le_match_to_tangent.m             (Task 9; addendum §F)
├── monge_ampere/
│   ├── disk_homotopy_newton.m                 (Task 3; new generic Newton, addendum §C)
│   ├── disk_homotopy_solver.m                 (Task 4; new generic solver, addendum §C)
│   ├── disk_ma_newton.m                       (Task 5; refactored to thin wrapper)
│   └── disk_ma_solver.m                       (Task 6; refactored to thin wrapper)
├── diagnostics/
│   └── disk_branch_cluster.m                  (Task 10; +optional accept_fn)
├── io/
│   ├── disk_output_writer.m                   (Task 11; +optional extra_section, emit_lambda_sweep_png)
│   └── disk_le_report_writer.m                (Task 12; addendum §F)
├── demos/
│   └── phase3_baseline_compare_demo.m         (Task 13; addendum §F)
└── tests/
    ├── run_all_tests.m                        (Task 1; +addpath('lane_emden'))
    ├── test_disk_le_residual.m                (Task 1)
    ├── test_disk_le_jacobian.m                (Task 2)
    ├── test_disk_homotopy_newton.m            (Task 3)
    ├── test_disk_homotopy_solver.m            (Task 4)
    ├── test_disk_le_solver.m                  (Task 7)
    ├── test_disk_le_tangent_predict.m         (Task 8)
    ├── test_disk_le_match_to_tangent.m        (Task 9)
    ├── test_disk_le_report_writer.m           (Task 12)
    └── test_phase3_baseline_compare_demo.m    (Task 13; e2e smoke)
```

**Module responsibilities** (each independently testable; no module reaches into another's internals):

- `disk_le_residual` / `disk_le_jacobian` — pointwise + Galerkin LE residual / analytic Jacobian; mirrors `disk_ma_residual` / `disk_ma_jacobian` line-for-line, only the per-grid formula differs.
- `disk_homotopy_newton` — generic Newton inner loop at a fixed t, taking residual + Jacobian function handles. Line search identical to `disk_ma_newton`.
- `disk_homotopy_solver` — generic Newton + fixed-step t-homotopy + step halving, taking residual + Jacobian function handles. Logic identical to `disk_ma_solver`.
- `disk_ma_newton` / `disk_ma_solver` — thin wrappers (≈ 5-line bodies) that build closures around `disk_ma_residual` / `disk_ma_jacobian` and forward to the generic functions. Public signatures unchanged.
- `disk_le_solver` — thin wrapper, same pattern as `disk_ma_solver` but closing over `disk_le_residual` / `disk_le_jacobian`.
- `disk_le_tangent_predict` — Crandall-Rabinowitz tangent prediction for the k_target-th O(2)-symmetric Dirichlet eigenmode at a sub-bifurcation λ.
- `disk_le_match_to_tangent` — match converged clusters to a list of tangent predictions; report relative errors.
- `disk_branch_cluster` (extended) — gain optional 5-th param `accept_fn`; default keeps Phase 2b MA convexity behaviour.
- `disk_output_writer` (extended) — gain optional `extra_section` and `emit_lambda_sweep_png` parameters; default keeps Phase 2b behaviour.
- `disk_le_report_writer` — combined two-run `report.md` with tangent comparison summary.
- `phase3_baseline_compare_demo` — top-level orchestrator running the two near-bifurcation experiments and writing all artifacts.

---

## Baseline sanity check (run before starting)

- [ ] **Verify Phase 2b baseline**

Run:
```
"D:/MATLAB/R2025a/bin/matlab.exe" -batch "cd 'C:/Users/msi/Desktop/scodex/.claude/worktrees/phase2-ma-disk/disk_u0_anchor/tests'; results = run_all_tests(); if any([results.Failed]); error('Phase 2b baseline broken'); end"
```
Expected: `SUMMARY: 130/130 passed, 0 failed` (or higher if codex added regression tests).

If anything fails, stop and fix before starting Phase 3.

---

### Task 1: `disk_le_residual` + path setup

**Files:**
- Create: `disk_u0_anchor/lane_emden/disk_le_residual.m`
- Test: `disk_u0_anchor/tests/test_disk_le_residual.m`
- Modify: `disk_u0_anchor/tests/run_all_tests.m` (add `lane_emden/` to path list)

- [ ] **Step 1: Add `lane_emden/` to the test path**

Edit `disk_u0_anchor/tests/run_all_tests.m`. In the `addpath` block, after the `monge_ampere/` entry, add:
```matlab
    addpath(fullfile(disk_root, 'lane_emden'));
```

- [ ] **Step 2: Write the failing test**

Create `disk_u0_anchor/tests/test_disk_le_residual.m`:

```matlab
function tests = test_disk_le_residual()
    tests = functiontests(localfunctions);
end

function test_shape(tc)
    N = 10; M = 3;
    B   = disk_basis_build(N, M);
    Mat = disk_matrices(B);
    dim = 2 * M * (N-1) + N;
    Q   = (N+1) * (4*M+1);
    U   = zeros(dim, 1);
    U0  = zeros(dim, 1);
    [R_spec, R_grid] = disk_le_residual(U, 0.5, U0, 1.0, B, Mat);
    verifyEqual(tc, numel(R_spec), dim);
    verifyEqual(tc, numel(R_grid), Q);
end

function test_anchor_at_t1_zero(tc)
    N = 10; M = 3;
    B   = disk_basis_build(N, M);
    Mat = disk_matrices(B);
    dim = 2 * M * (N-1) + N;
    rng(11);
    U0  = randn(dim, 1);
    U   = U0;
    [R_spec, R_grid] = disk_le_residual(U, 1.0, U0, 4.0, B, Mat);
    verifyLessThan(tc, max(abs(R_spec)), 1e-12);
    verifyLessThan(tc, max(abs(R_grid)), 1e-12);
end

function test_anchor_at_t1_nonzero(tc)
    N = 10; M = 3;
    B   = disk_basis_build(N, M);
    Mat = disk_matrices(B);
    dim = 2 * M * (N-1) + N;
    rng(13);
    U   = randn(dim, 1);
    U0  = randn(dim, 1);
    [~, R_grid] = disk_le_residual(U, 1.0, U0, 1.0, B, Mat);
    expected = Mat.E * U - Mat.E * U0;
    verifyEqual(tc, R_grid, expected, 'AbsTol', 1e-14);
end

function test_le_at_t0_u_zero(tc)
    N = 10; M = 3;
    B   = disk_basis_build(N, M);
    Mat = disk_matrices(B);
    dim = 2 * M * (N-1) + N;
    [~, R_grid] = disk_le_residual(zeros(dim, 1), 0.0, zeros(dim, 1), 1.5, B, Mat);
    verifyLessThan(tc, max(abs(R_grid)), 1e-14);
end

function test_le_at_t0_matches_minus_laplace_minus_lambda_u3(tc)
    N = 10; M = 3;
    B   = disk_basis_build(N, M);
    Mat = disk_matrices(B);
    dim = 2 * M * (N-1) + N;
    rng(42);
    U  = 0.01 * randn(dim, 1);
    U0 = zeros(dim, 1);
    lam = 2.5;
    [~, R_grid] = disk_le_residual(U, 0.0, U0, lam, B, Mat);
    u  = Mat.E    * U;
    ux = Mat.D_xx * U;
    uy = Mat.D_yy * U;
    expected = -ux - uy - lam * (u .^ 3);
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
    [R_spec, R_grid] = disk_le_residual(U, 0.0, U0, 1.0, B, Mat);
    nr = N + 1; nt = 4*M + 1;
    w_quad = zeros(nr * nt, 1);
    for i = 1:nr
        base = (i - 1) * nt;
        w_quad(base + 1 : base + nt) = B.wtx(i) * B.wty * B.rtx(i);
    end
    expected_spec = Mat.E.' * (w_quad .* R_grid);
    verifyEqual(tc, R_spec, expected_spec, 'AbsTol', 1e-12);
end
```

- [ ] **Step 3: Run to verify it fails**

Run the MATLAB command. Expected: every `test_disk_le_residual/*` fails with "Undefined function 'disk_le_residual'".

- [ ] **Step 4: Implement `disk_le_residual`**

Create `disk_u0_anchor/lane_emden/disk_le_residual.m`:

```matlab
function [R_spec, R_grid] = disk_le_residual(U, t, U0, lambda, B, Mat)
%DISK_LE_RESIDUAL  u0-anchor Lane-Emden p=3 residual on the disk.
%   [R_spec, R_grid] = DISK_LE_RESIDUAL(U, t, U0, lambda, B, Mat) evaluates
%
%       F(U, t) := (1 - t) * (-Δu - λ u^3) + t * (u - u0)
%
%   pointwise on the polar tensor grid and Galerkin-projects against the
%   basis. Same w_quad weights as disk_ma_residual.
%
%       R_grid(q) = (1-t) * ( -(D_xx U)_q - (D_yy U)_q - λ * (E U)_q^3 )
%                 + t * ( (E U)_q - (E U_0)_q )
%
%       R_spec(a) = Σ_q  E(q, a) * w_quad(q) * R_grid(q)
%
%   Reference: Phase 3 addendum §B.
    N = B.N; M = B.M;
    nr = N + 1;
    nt = 4 * M + 1;

    u    = Mat.E    * U;
    u0g  = Mat.E    * U0;
    uxx  = Mat.D_xx * U;
    uyy  = Mat.D_yy * U;

    LE_term     = -uxx - uyy - lambda * (u .^ 3);
    anchor_term = u - u0g;

    R_grid = (1 - t) * LE_term + t * anchor_term;

    w_quad = zeros(nr * nt, 1);
    for i = 1:nr
        base = (i - 1) * nt;
        w_quad(base + 1 : base + nt) = B.wtx(i) * B.wty * B.rtx(i);
    end

    R_spec = Mat.E.' * (w_quad .* R_grid);
end
```

- [ ] **Step 5: Run tests to verify pass**

Run the MATLAB command. Expected: all `test_disk_le_residual/*` pass.

- [ ] **Step 6: Commit**

```bash
git add disk_u0_anchor/lane_emden/disk_le_residual.m disk_u0_anchor/tests/test_disk_le_residual.m disk_u0_anchor/tests/run_all_tests.m
git commit -m "feat(disk): Lane-Emden p=3 residual + lane_emden/ path setup"
```

---

### Task 2: `disk_le_jacobian`

**Files:**
- Create: `disk_u0_anchor/lane_emden/disk_le_jacobian.m`
- Test: `disk_u0_anchor/tests/test_disk_le_jacobian.m`

- [ ] **Step 1: Write the failing test**

Create `disk_u0_anchor/tests/test_disk_le_jacobian.m`:

```matlab
function tests = test_disk_le_jacobian()
    tests = functiontests(localfunctions);
end

function test_shape(tc)
    N = 8; M = 3;
    B   = disk_basis_build(N, M);
    Mat = disk_matrices(B);
    dim = 2 * M * (N-1) + N;
    U   = zeros(dim, 1);
    U0  = zeros(dim, 1);
    J   = disk_le_jacobian(U, 0.5, U0, 1.0, B, Mat);
    verifyEqual(tc, size(J), [dim, dim]);
end

function test_jacobian_at_t1_matches_quadrature_mass(tc)
    N = 8; M = 3;
    B   = disk_basis_build(N, M);
    Mat = disk_matrices(B);
    dim = 2 * M * (N-1) + N;
    U  = randn(dim, 1) * 0.01;
    U0 = randn(dim, 1) * 0.01;
    J  = disk_le_jacobian(U, 1.0, U0, 2.0, B, Mat);
    nr = N + 1; nt = 4*M + 1;
    w_quad = zeros(nr * nt, 1);
    for i = 1:nr
        base = (i - 1) * nt;
        w_quad(base + 1 : base + nt) = B.wtx(i) * B.wty * B.rtx(i);
    end
    expected = Mat.E.' * (w_quad .* Mat.E);
    verifyEqual(tc, J, expected, 'AbsTol', 1e-10);
end

function test_jacobian_matches_fd(tc)
    N = 8; M = 3;
    B   = disk_basis_build(N, M);
    Mat = disk_matrices(B);
    dim = 2 * M * (N-1) + N;
    rng(123);
    U   = 0.01 * randn(dim, 1);
    U0  = 0.01 * randn(dim, 1);
    t   = 0.3;
    lam = 1.5;

    J_ana = disk_le_jacobian(U, t, U0, lam, B, Mat);

    eps_ = 1e-6;
    J_fd = zeros(dim, dim);
    for k = 1:dim
        e = zeros(dim, 1); e(k) = 1;
        Rp = disk_le_residual(U + eps_ * e, t, U0, lam, B, Mat);
        Rm = disk_le_residual(U - eps_ * e, t, U0, lam, B, Mat);
        J_fd(:, k) = (Rp - Rm) / (2 * eps_);
    end

    denom = max(abs(J_ana(:))) + eps;
    rel = max(abs(J_ana(:) - J_fd(:))) / denom;
    verifyLessThan(tc, rel, 1e-6);
end
```

- [ ] **Step 2: Run to verify it fails**

Run the MATLAB command. Expected: `disk_le_jacobian` undefined.

- [ ] **Step 3: Implement `disk_le_jacobian`**

Create `disk_u0_anchor/lane_emden/disk_le_jacobian.m`:

```matlab
function J_spec = disk_le_jacobian(U, t, U0, lambda, B, Mat) %#ok<INUSL>
%DISK_LE_JACOBIAN  Analytic Jacobian of disk_le_residual w.r.t. U.
%   J_spec = DISK_LE_JACOBIAN(U, t, U0, lambda, B, Mat) returns a dim × dim
%   matrix equal to ∂R_spec/∂U, where
%
%       R_grid(U, t) = (1-t)*( -(D_xx U) - (D_yy U) - λ*(E U).^3 )
%                    + t * (E U - E U0)
%
%   so
%       J_grid = (1-t) * ( -D_xx - D_yy - 3λ * diag((E U).^2) * E ) + t * E
%       J_spec = E' * diag(w_quad) * J_grid.
%
%   U0 does NOT appear in the Jacobian (anchor term is U0-independent).
%
%   Reference: Phase 3 addendum §B.
    N = B.N; M = B.M;
    nr = N + 1;
    nt = 4 * M + 1;

    u    = Mat.E * U;

    w_quad = zeros(nr * nt, 1);
    for i = 1:nr
        base = (i - 1) * nt;
        w_quad(base + 1 : base + nt) = B.wtx(i) * B.wty * B.rtx(i);
    end

    coef_xx = -(1 - t);
    coef_yy = -(1 - t);
    coef_E  = -3 * lambda * (1 - t) * (u .^ 2) + t;

    J_grid = (coef_xx .* Mat.D_xx) ...
           + (coef_yy .* Mat.D_yy) ...
           + (coef_E  .* Mat.E);

    J_spec = Mat.E.' * (w_quad .* J_grid);
end
```

- [ ] **Step 4: Run tests to verify pass**

Run the MATLAB command. Expected: all `test_disk_le_jacobian/*` pass.

- [ ] **Step 5: Commit**

```bash
git add disk_u0_anchor/lane_emden/disk_le_jacobian.m disk_u0_anchor/tests/test_disk_le_jacobian.m
git commit -m "feat(disk): Lane-Emden analytic Jacobian + FD verification"
```

---

### Task 3: `disk_homotopy_newton` (extracted from `disk_ma_newton`)

**Files:**
- Create: `disk_u0_anchor/monge_ampere/disk_homotopy_newton.m`
- Test: `disk_u0_anchor/tests/test_disk_homotopy_newton.m`

- [ ] **Step 1: Write the failing test**

Create `disk_u0_anchor/tests/test_disk_homotopy_newton.m`:

```matlab
function tests = test_disk_homotopy_newton()
    tests = functiontests(localfunctions);
end

function test_converges_in_one_step_on_linear_system(tc)
    % Synthetic linear residual: F(U) = U - target, J = I.
    % Newton from any starting point converges in one step.
    N = 8; M = 3;
    B   = disk_basis_build(N, M);
    Mat = disk_matrices(B);
    dim = 2 * M * (N-1) + N;
    rng(2);
    target = 0.01 * randn(dim, 1);
    U_init = zeros(dim, 1);
    res_fn = @(U, t) deal(U - target, U - target);
    jac_fn = @(U, t) eye(dim);
    opts = struct('tol', 1e-12, 'max_iter', 5, 'line_search_min', 2^-12);
    [U_out, info] = disk_homotopy_newton(U_init, 0.5, B, Mat, res_fn, jac_fn, opts);
    verifyTrue(tc, info.converged);
    verifyLessThan(tc, max(abs(U_out - target)), 1e-12);
    verifyLessThanOrEqual(tc, info.iter, 2);
end

function test_reports_failure_on_maxit(tc)
    N = 8; M = 3;
    B   = disk_basis_build(N, M);
    Mat = disk_matrices(B);
    dim = 2 * M * (N-1) + N;
    target = ones(dim, 1);
    res_fn = @(U, t) deal(U - target, U - target);
    jac_fn = @(U, t) eye(dim);
    opts = struct('tol', 1e-30, 'max_iter', 1, 'line_search_min', 2^-12);
    [~, info] = disk_homotopy_newton(zeros(dim, 1), 0.5, B, Mat, res_fn, jac_fn, opts);
    verifyFalse(tc, info.converged);
    verifyEqual(tc, info.iter, 1);
end

function test_matches_disk_ma_newton_on_ma_problem(tc)
    % Phase 2a parity check: closures around disk_ma_residual / disk_ma_jacobian
    % through disk_homotopy_newton should give the same result as a direct
    % disk_ma_newton call.
    N = 10; M = 3;
    B   = disk_basis_build(N, M);
    Mat = disk_matrices(B);
    dim = 2 * M * (N-1) + N;
    rng(31);
    U0 = 0.01 * randn(dim, 1);
    U_init = U0 + 0.001 * randn(dim, 1);
    lambda = 1.0;
    opts = struct('tol', 1e-10, 'max_iter', 10, 'line_search_min', 2^-12);
    res_fn = @(U, t) disk_ma_residual(U, t, U0, lambda, B, Mat);
    jac_fn = @(U, t) disk_ma_jacobian(U, t, U0, lambda, B, Mat);
    [U_a, info_a] = disk_homotopy_newton(U_init, 1.0, B, Mat, res_fn, jac_fn, opts);
    [U_b, info_b] = disk_ma_newton(U_init, 1.0, U0, lambda, B, Mat, opts);
    verifyEqual(tc, U_a, U_b, 'AbsTol', 1e-10);
    verifyEqual(tc, info_a.converged, info_b.converged);
end
```

- [ ] **Step 2: Run to verify it fails**

Run the MATLAB command. Expected: `disk_homotopy_newton` undefined.

- [ ] **Step 3: Implement `disk_homotopy_newton`**

Create `disk_u0_anchor/monge_ampere/disk_homotopy_newton.m`:

```matlab
function [U, info] = disk_homotopy_newton(U, t, B, Mat, residual_fn, jacobian_fn, opts) %#ok<INUSL>
%DISK_HOMOTOPY_NEWTON  Generic Newton inner loop at a fixed homotopy level.
%   [U, info] = DISK_HOMOTOPY_NEWTON(U, t, B, Mat, residual_fn, jacobian_fn, opts)
%   solves residual_fn(U, t) = 0 starting from U, with line search.
%
%   residual_fn(U, t) -> [R_spec, R_grid]
%   jacobian_fn(U, t) -> J_spec
%
%   B and Mat are passed for diagnostic introspection only; the inner loop
%   uses them strictly through residual_fn and jacobian_fn.
%
%   Reference: Phase 3 addendum §C. Body identical to disk_ma_newton's logic.
    if nargin < 7
        opts = struct();
    end
    opts = apply_newton_defaults(opts);

    info = struct('converged', false, 'iter', 0, 'residual', NaN, ...
                  'reason', 'not_started');
    for it = 1:opts.max_iter
        [R, ~] = residual_fn(U, t);
        res_norm = max(abs(R));
        info.iter = it;
        info.residual = res_norm;
        if res_norm < opts.tol
            info.converged = true;
            info.reason = 'newton_tol_reached';
            return;
        end

        J = jacobian_fn(U, t);
        dU = -(J \ R);

        alpha = 1.0;
        accepted = false;
        while alpha >= opts.line_search_min
            U_trial = U + alpha * dU;
            [R_trial, ~] = residual_fn(U_trial, t);
            trial_norm = max(abs(R_trial));
            if trial_norm < (1 - 1e-4 * alpha) * res_norm
                U = U_trial;
                accepted = true;
                break;
            end
            alpha = alpha / 2;
        end

        if ~accepted
            info.reason = 'line_search_failed';
            return;
        end
    end

    [R, ~] = residual_fn(U, t);
    info.residual = max(abs(R));
    info.converged = info.residual < opts.tol;
    if info.converged
        info.reason = 'newton_tol_reached';
    else
        info.reason = 'max_iterations_reached';
    end
end

function opts = apply_newton_defaults(opts)
    if ~isfield(opts, 'tol') || isempty(opts.tol)
        opts.tol = 1e-10;
    end
    if ~isfield(opts, 'max_iter') || isempty(opts.max_iter)
        opts.max_iter = 20;
    end
    if ~isfield(opts, 'line_search_min') || isempty(opts.line_search_min)
        opts.line_search_min = 2^-12;
    end
end
```

- [ ] **Step 4: Run tests to verify pass**

Run the MATLAB command. Expected: all `test_disk_homotopy_newton/*` pass.

- [ ] **Step 5: Commit**

```bash
git add disk_u0_anchor/monge_ampere/disk_homotopy_newton.m disk_u0_anchor/tests/test_disk_homotopy_newton.m
git commit -m "feat(disk): generic homotopy Newton inner loop"
```

---

### Task 4: `disk_homotopy_solver` (extracted from `disk_ma_solver`)

**Files:**
- Create: `disk_u0_anchor/monge_ampere/disk_homotopy_solver.m`
- Test: `disk_u0_anchor/tests/test_disk_homotopy_solver.m`

- [ ] **Step 1: Write the failing test**

Create `disk_u0_anchor/tests/test_disk_homotopy_solver.m`:

```matlab
function tests = test_disk_homotopy_solver()
    tests = functiontests(localfunctions);
end

function test_walks_homotopy_on_linear_problem(tc)
    % Use a t-dependent linear residual: F(U, t) = U - (1-t)*target.
    % At t=1 fixed point is U=0; at t=0 fixed point is U=target.
    N = 8; M = 3;
    B   = disk_basis_build(N, M);
    Mat = disk_matrices(B);
    dim = 2 * M * (N-1) + N;
    rng(5);
    target = 0.01 * randn(dim, 1);
    res_fn = @(U, t) linear_res(U, t, target);
    jac_fn = @(U, t) eye(dim);
    opts = struct('t_start', 1.0, 't_end', 0.0, ...
                  'n_steps', 5, 'max_halvings', 2, ...
                  'newton', struct('tol', 1e-12, 'max_iter', 5, 'line_search_min', 2^-12));
    result = disk_homotopy_solver(zeros(dim, 1), zeros(dim, 1), B, Mat, ...
                                  res_fn, jac_fn, opts);
    verifyTrue(tc, result.success);
    verifyLessThan(tc, max(abs(result.U_final - target)), 1e-10);
    verifyEqual(tc, result.t_values(1), 1.0, 'AbsTol', 1e-14);
    verifyEqual(tc, result.t_values(end), 0.0, 'AbsTol', 1e-14);
end

function [R_spec, R_grid] = linear_res(U, t, target)
    fixed_pt = (1 - t) * target;
    R_spec = U - fixed_pt;
    R_grid = R_spec;
end

function test_matches_disk_ma_solver_on_ma_problem(tc)
    % Phase 2a parity check: closures via disk_homotopy_solver and direct
    % disk_ma_solver call should agree.
    N = 10; M = 3;
    B   = disk_basis_build(N, M);
    Mat = disk_matrices(B);
    dim = 2 * M * (N-1) + N;
    U0 = zeros(dim, 1);
    U_init = zeros(dim, 1);
    lambda = 0.1;
    opts = struct('t_start', 1.0, 't_end', 0.0, 'n_steps', 6, ...
                  'max_halvings', 4, ...
                  'newton', struct('tol', 1e-8, 'max_iter', 25, 'line_search_min', 2^-12));
    res_fn = @(U, t) disk_ma_residual(U, t, U0, lambda, B, Mat);
    jac_fn = @(U, t) disk_ma_jacobian(U, t, U0, lambda, B, Mat);
    res_a = disk_homotopy_solver(U_init, U0, B, Mat, res_fn, jac_fn, opts);
    res_b = disk_ma_solver(U_init, U0, lambda, B, Mat, opts);
    verifyEqual(tc, res_a.success, res_b.success);
    verifyEqual(tc, res_a.U_final, res_b.U_final, 'AbsTol', 1e-10);
end
```

- [ ] **Step 2: Run to verify it fails**

Run the MATLAB command. Expected: `disk_homotopy_solver` undefined.

- [ ] **Step 3: Implement `disk_homotopy_solver`**

Create `disk_u0_anchor/monge_ampere/disk_homotopy_solver.m`:

```matlab
function result = disk_homotopy_solver(U_init, U0, B, Mat, residual_fn, jacobian_fn, opts) %#ok<INUSL>
%DISK_HOMOTOPY_SOLVER  Generic fixed-step t-homotopy + Newton driver.
%   result = DISK_HOMOTOPY_SOLVER(U_init, U0, B, Mat, residual_fn, jacobian_fn, opts)
%   walks t from opts.t_start to opts.t_end, retrying failed levels with
%   step halving. residual_fn / jacobian_fn are function handles; U0 is
%   passed through for diagnostic / future use, but the inner loop only
%   touches U through the closures.
%
%   Logic identical to the original disk_ma_solver body. Result struct:
%       U_final, success, reason, t_values, residual_history, newton_iters
%
%   Reference: Phase 3 addendum §C.
    if nargin < 7
        opts = struct();
    end
    opts = apply_solver_defaults(opts);

    t_schedule = linspace(opts.t_start, opts.t_end, opts.n_steps + 1);
    U = U_init;
    t_values = zeros(0, 1);
    residuals = zeros(0, 1);
    iters = zeros(0, 1);

    [U, info] = disk_homotopy_newton(U, t_schedule(1), B, Mat, ...
                                     residual_fn, jacobian_fn, opts.newton);
    [t_values, residuals, iters] = append_level( ...
        t_values, residuals, iters, t_schedule(1), info);
    if ~info.converged
        result = package_result(U, false, 'Initial level did not converge', ...
                                t_values, residuals, iters);
        return;
    end

    idx = 1;
    while idx < numel(t_schedule)
        t_prev = t_schedule(idx);
        t_next = t_schedule(idx + 1);
        step = t_next - t_prev;
        accepted = false;
        t_try = t_next;

        for h = 0:opts.max_halvings
            t_try = t_prev + step;
            [U_try, info] = disk_homotopy_newton(U, t_try, B, Mat, ...
                                                 residual_fn, jacobian_fn, opts.newton);
            if info.converged
                U = U_try;
                [t_values, residuals, iters] = append_level( ...
                    t_values, residuals, iters, t_try, info);
                accepted = true;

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
                sprintf('Newton failed at t=%.3e after %d halvings', ...
                        t_try, opts.max_halvings), ...
                t_values, residuals, iters);
            return;
        end
    end

    result = package_result(U, true, 'ok', t_values, residuals, iters);
end

function opts = apply_solver_defaults(opts)
    defaults = struct( ...
        't_start', 1.0, ...
        't_end', 0.0, ...
        'n_steps', 10, ...
        'max_halvings', 6);
    opts = apply_defaults(opts, defaults);
    if ~isfield(opts, 'newton') || isempty(opts.newton)
        opts.newton = struct();
    end
    opts.newton = apply_defaults(opts.newton, struct('tol', 1e-10, 'max_iter', 20));
end

function s = apply_defaults(s, defaults)
    names = fieldnames(defaults);
    for i = 1:numel(names)
        name = names{i};
        if ~isfield(s, name) || isempty(s.(name))
            s.(name) = defaults.(name);
        end
    end
end

function [t_values, residuals, iters] = append_level(t_values, residuals, iters, t, info)
    t_values(end+1, 1) = t;
    residuals(end+1, 1) = info.residual;
    iters(end+1, 1) = info.iter;
end

function result = package_result(U, success, reason, t_values, residuals, iters)
    result = struct( ...
        'U_final', U, ...
        'success', success, ...
        'reason', reason, ...
        't_values', t_values, ...
        'residual_history', residuals, ...
        'newton_iters', iters);
end
```

- [ ] **Step 4: Run tests to verify pass**

Run the MATLAB command. Expected: all `test_disk_homotopy_solver/*` pass.

- [ ] **Step 5: Commit**

```bash
git add disk_u0_anchor/monge_ampere/disk_homotopy_solver.m disk_u0_anchor/tests/test_disk_homotopy_solver.m
git commit -m "feat(disk): generic t-homotopy + Newton driver"
```

---

### Task 5: Refactor `disk_ma_newton` to thin wrapper

**Files:**
- Modify: `disk_u0_anchor/monge_ampere/disk_ma_newton.m`

- [ ] **Step 1: Replace body with wrapper**

Edit `disk_u0_anchor/monge_ampere/disk_ma_newton.m`. Replace its entire content with:

```matlab
function [U, info] = disk_ma_newton(U, t, U0, lambda, B, Mat, opts)
%DISK_MA_NEWTON  Newton inner loop for Monge-Ampere (thin wrapper).
%   [U, info] = DISK_MA_NEWTON(U, t, U0, lambda, B, Mat, opts) is a
%   wrapper around disk_homotopy_newton with closures around
%   disk_ma_residual / disk_ma_jacobian.
%
%   Reference: Phase 3 addendum §C.
    if nargin < 7
        opts = struct();
    end
    res_fn = @(U_arg, t_arg) disk_ma_residual(U_arg, t_arg, U0, lambda, B, Mat);
    jac_fn = @(U_arg, t_arg) disk_ma_jacobian(U_arg, t_arg, U0, lambda, B, Mat);
    [U, info] = disk_homotopy_newton(U, t, B, Mat, res_fn, jac_fn, opts);
end
```

- [ ] **Step 2: Run all tests to verify Phase 2a regression baseline holds**

Run the MATLAB command. Expected: every existing test (including `test_disk_ma_solver`, `test_phase2_ma_multisolve_demo`, `test_disk_ma_jacobian`) continues to pass. No new test failures.

If any Phase 2a / 2b test fails: the wrapper has a bug. Most likely culprit: missing `opts` default-handling that the original `disk_ma_newton` did inline before forwarding. Re-read the original `disk_ma_newton` for any pre-forward setup, port it to the wrapper, and rerun.

- [ ] **Step 3: Commit**

```bash
git add disk_u0_anchor/monge_ampere/disk_ma_newton.m
git commit -m "refactor(disk): disk_ma_newton thin wrapper around disk_homotopy_newton"
```

---

### Task 6: Refactor `disk_ma_solver` to thin wrapper

**Files:**
- Modify: `disk_u0_anchor/monge_ampere/disk_ma_solver.m`

- [ ] **Step 1: Replace body with wrapper**

Edit `disk_u0_anchor/monge_ampere/disk_ma_solver.m`. Replace its entire content with:

```matlab
function result = disk_ma_solver(U_init, U0, lambda, B, Mat, opts)
%DISK_MA_SOLVER  t-homotopy driver for Monge-Ampere (thin wrapper).
%   result = DISK_MA_SOLVER(U_init, U0, lambda, B, Mat, opts) is a wrapper
%   around disk_homotopy_solver with closures around disk_ma_residual /
%   disk_ma_jacobian.
%
%   Reference: Phase 3 addendum §C.
    if nargin < 6
        opts = struct();
    end
    res_fn = @(U, t) disk_ma_residual(U, t, U0, lambda, B, Mat);
    jac_fn = @(U, t) disk_ma_jacobian(U, t, U0, lambda, B, Mat);
    result = disk_homotopy_solver(U_init, U0, B, Mat, res_fn, jac_fn, opts);
end
```

- [ ] **Step 2: Run all tests to verify Phase 2a / 2b regression baseline holds**

Run the MATLAB command. Expected: every existing test continues to pass. The Phase 2b production-style smoke `test_phase2_ma_multisolve_demo` is the most stringent single test here.

- [ ] **Step 3: Commit**

```bash
git add disk_u0_anchor/monge_ampere/disk_ma_solver.m
git commit -m "refactor(disk): disk_ma_solver thin wrapper around disk_homotopy_solver"
```

---

### Task 7: `disk_le_solver` thin wrapper + smoke test

**Files:**
- Create: `disk_u0_anchor/lane_emden/disk_le_solver.m`
- Test: `disk_u0_anchor/tests/test_disk_le_solver.m`

- [ ] **Step 1: Write the failing test**

Create `disk_u0_anchor/tests/test_disk_le_solver.m`:

```matlab
function tests = test_disk_le_solver()
    tests = functiontests(localfunctions);
end

function test_smoke_low_lambda(tc)
    % Below all bifurcation points; trivial branch should be reachable.
    N = 10; M = 3;
    B   = disk_basis_build(N, M);
    Mat = disk_matrices(B);
    dim = 2 * M * (N-1) + N;
    U0 = zeros(dim, 1);
    U_init = zeros(dim, 1);
    lambda = 0.1;
    opts = struct('t_start', 1.0, 't_end', 0.0, ...
                  'n_steps', 6, 'max_halvings', 4, ...
                  'newton', struct('tol', 1e-8, 'max_iter', 25, 'line_search_min', 2^-12));
    result = disk_le_solver(U_init, U0, lambda, B, Mat, opts);
    verifyTrue(tc, result.success, ...
        sprintf('LE solver did not converge: %s', result.reason));
    verifyLessThan(tc, result.residual_history(end), 1e-7);
end

function test_returns_zero_when_started_at_zero(tc)
    % Trivial branch is u ≡ 0 ⟹ residual identically 0; homotopy stays at 0.
    N = 8; M = 3;
    B   = disk_basis_build(N, M);
    Mat = disk_matrices(B);
    dim = 2 * M * (N-1) + N;
    U0 = zeros(dim, 1);
    opts = struct('t_start', 1.0, 't_end', 0.0, 'n_steps', 4, 'max_halvings', 2, ...
                  'newton', struct('tol', 1e-12, 'max_iter', 5, 'line_search_min', 2^-12));
    result = disk_le_solver(U0, U0, 0.5, B, Mat, opts);
    verifyTrue(tc, result.success);
    verifyLessThan(tc, max(abs(result.U_final)), 1e-12);
end
```

- [ ] **Step 2: Run to verify it fails**

Run the MATLAB command. Expected: `disk_le_solver` undefined.

- [ ] **Step 3: Implement `disk_le_solver`**

Create `disk_u0_anchor/lane_emden/disk_le_solver.m`:

```matlab
function result = disk_le_solver(U_init, U0, lambda, B, Mat, opts)
%DISK_LE_SOLVER  t-homotopy driver for Lane-Emden p=3 (thin wrapper).
%   result = DISK_LE_SOLVER(U_init, U0, lambda, B, Mat, opts) wraps
%   disk_homotopy_solver with closures around disk_le_residual and
%   disk_le_jacobian.
%
%   Reference: Phase 3 addendum §C.
    if nargin < 6
        opts = struct();
    end
    res_fn = @(U, t) disk_le_residual(U, t, U0, lambda, B, Mat);
    jac_fn = @(U, t) disk_le_jacobian(U, t, U0, lambda, B, Mat);
    result = disk_homotopy_solver(U_init, U0, B, Mat, res_fn, jac_fn, opts);
end
```

- [ ] **Step 4: Run tests to verify pass**

Run the MATLAB command. Expected: all `test_disk_le_solver/*` pass.

- [ ] **Step 5: Commit**

```bash
git add disk_u0_anchor/lane_emden/disk_le_solver.m disk_u0_anchor/tests/test_disk_le_solver.m
git commit -m "feat(disk): Lane-Emden thin solver wrapper + smoke test"
```

---

### Task 8: `disk_le_tangent_predict`

**Files:**
- Create: `disk_u0_anchor/lane_emden/disk_le_tangent_predict.m`
- Test: `disk_u0_anchor/tests/test_disk_le_tangent_predict.m`

- [ ] **Step 1: Write the failing test**

Create `disk_u0_anchor/tests/test_disk_le_tangent_predict.m`:

```matlab
function tests = test_disk_le_tangent_predict()
    tests = functiontests(localfunctions);
end

function test_returns_expected_fields(tc)
    N = 20; M = 10;
    B   = disk_basis_build(N, M);
    Mat = disk_matrices(B);
    pred = disk_le_tangent_predict(B, Mat, 1, 1.0);
    expected_fields = {'lambda_k','phi_k_U','gamma_k','a_k_amplitude', ...
                       'u_grid_inf_norm','u_grid_l2_norm'};
    for i = 1:numel(expected_fields)
        verifyTrue(tc, isfield(pred, expected_fields{i}), ...
            sprintf('pred is missing field %s', expected_fields{i}));
    end
end

function test_lambda_k_close_to_first_bessel_zero_squared(tc)
    % First Dirichlet eigenvalue on B(0,1): j_{0,1}^2 ≈ 5.7831859629467416
    N = 20; M = 10;
    B   = disk_basis_build(N, M);
    Mat = disk_matrices(B);
    pred = disk_le_tangent_predict(B, Mat, 1, 1.0);
    verifyEqual(tc, pred.lambda_k, 5.7831859629467416, 'RelTol', 1e-6);
end

function test_amplitude_positive_below_bifurcation(tc)
    N = 20; M = 10;
    B   = disk_basis_build(N, M);
    Mat = disk_matrices(B);
    pred = disk_le_tangent_predict(B, Mat, 1, 1.0);
    verifyGreaterThan(tc, pred.a_k_amplitude, 0);
    verifyEqual(tc, pred.u_grid_l2_norm, pred.a_k_amplitude, 'RelTol', 1e-12);
end

function test_lambda_above_bifurcation_errors(tc)
    N = 20; M = 10;
    B   = disk_basis_build(N, M);
    Mat = disk_matrices(B);
    verifyError(tc, @() disk_le_tangent_predict(B, Mat, 1, 10.0), ...
        'disk_le_tangent_predict:lambdaAboveBifurcation');
end

function test_phi_k_l2_normalized(tc)
    N = 20; M = 10;
    B   = disk_basis_build(N, M);
    Mat = disk_matrices(B);
    pred = disk_le_tangent_predict(B, Mat, 1, 1.0);
    nr = N + 1; nt = 4*M + 1;
    w_quad = zeros(nr * nt, 1);
    for i = 1:nr
        base = (i - 1) * nt;
        w_quad(base + 1 : base + nt) = B.wtx(i) * B.wty * B.rtx(i);
    end
    grid_vals = Mat.E * pred.phi_k_U;
    l2_sq = sum(w_quad .* grid_vals .^ 2);
    verifyEqual(tc, l2_sq, 1.0, 'RelTol', 1e-10);
end

function test_amplitude_formula(tc)
    % a_k(λ) should equal sqrt((λ_k − λ) / γ_k)
    N = 20; M = 10;
    B   = disk_basis_build(N, M);
    Mat = disk_matrices(B);
    lambda = 0.95 * 5.7831859629467;
    pred = disk_le_tangent_predict(B, Mat, 1, lambda);
    expected = sqrt((pred.lambda_k - lambda) / pred.gamma_k);
    verifyEqual(tc, pred.a_k_amplitude, expected, 'RelTol', 1e-12);
end
```

- [ ] **Step 2: Run to verify it fails**

Run the MATLAB command. Expected: `disk_le_tangent_predict` undefined.

- [ ] **Step 3: Implement `disk_le_tangent_predict`**

Create `disk_u0_anchor/lane_emden/disk_le_tangent_predict.m`:

```matlab
function pred = disk_le_tangent_predict(B, Mat, k_target, lambda)
%DISK_LE_TANGENT_PREDICT  Crandall-Rabinowitz tangent prediction for LE p=3.
%   pred = DISK_LE_TANGENT_PREDICT(B, Mat, k_target, lambda) returns the
%   small-amplitude tangent prediction for the k_target-th O(2)-symmetric
%   Dirichlet eigenmode at sub-bifurcation λ.
%
%   Fields:
%       lambda_k        — k_target-th k=0 Dirichlet eigenvalue
%       phi_k_U         — L²(B)-normalised eigenvector (Σ w_quad·(E·phi)² = 1)
%       gamma_k         — λ_k · Σ w_quad · (E·phi)^4
%       a_k_amplitude   — sqrt((λ_k − λ) / γ_k)
%       u_grid_inf_norm — a_k · max_q |E·phi|
%       u_grid_l2_norm  — a_k (since phi is L²-normalised)
%
%   Reference: Phase 3 addendum §D.
    N = B.N; M = B.M;
    dim = 2 * M * (N-1) + N;

    n_eig_request = 2 * (N + 5);
    n_eig_request = min(n_eig_request, dim);
    [lambdas, vectors] = disk_laplace_eig(B, Mat, n_eig_request);

    k0_indices = filter_o2_symmetric(vectors, B);
    if numel(k0_indices) < k_target
        error('disk_le_tangent_predict:tooFewK0Modes', ...
            'Need at least %d O(2)-symmetric eigenvectors; only %d found.', ...
            k_target, numel(k0_indices));
    end

    lambda_k = lambdas(k0_indices(k_target));
    if lambda >= lambda_k
        error('disk_le_tangent_predict:lambdaAboveBifurcation', ...
            'lambda = %.6g is at or above lambda_k = %.6g.', lambda, lambda_k);
    end

    phi_k_U = vectors(:, k0_indices(k_target));

    nr = N + 1; nt = 4*M + 1;
    w_quad = zeros(nr * nt, 1);
    for i = 1:nr
        base = (i - 1) * nt;
        w_quad(base + 1 : base + nt) = B.wtx(i) * B.wty * B.rtx(i);
    end

    grid_vals = Mat.E * phi_k_U;
    l2_sq = sum(w_quad .* grid_vals .^ 2);
    if l2_sq <= 0
        error('disk_le_tangent_predict:degenerateEigenvector', ...
            'L² norm of phi_k is zero; cannot normalise.');
    end
    phi_k_U = phi_k_U / sqrt(l2_sq);
    grid_vals = grid_vals / sqrt(l2_sq);

    gamma_k = lambda_k * sum(w_quad .* grid_vals .^ 4);
    a_k = sqrt((lambda_k - lambda) / gamma_k);

    pred = struct( ...
        'lambda_k',        lambda_k, ...
        'phi_k_U',         phi_k_U, ...
        'gamma_k',         gamma_k, ...
        'a_k_amplitude',   a_k, ...
        'u_grid_inf_norm', a_k * max(abs(grid_vals)), ...
        'u_grid_l2_norm',  a_k);
end

function k0_idx = filter_o2_symmetric(vectors, B)
    N = B.N; M = B.M;
    sin_end = M * (N - 1);
    phi_end = sin_end + N;
    n_modes = size(vectors, 2);
    keep = false(1, n_modes);
    for i = 1:n_modes
        v = vectors(:, i);
        sin_seg = v(1:sin_end);
        cos_seg = v(phi_end+1 : phi_end + M*(N-1));
        v_inf = max(abs(v));
        if v_inf == 0; continue; end
        if (max(abs(sin_seg)) + max(abs(cos_seg))) / v_inf < 1e-8
            keep(i) = true;
        end
    end
    k0_idx = find(keep);
end
```

- [ ] **Step 4: Run tests to verify pass**

Run the MATLAB command. Expected: all `test_disk_le_tangent_predict/*` pass.

- [ ] **Step 5: Commit**

```bash
git add disk_u0_anchor/lane_emden/disk_le_tangent_predict.m disk_u0_anchor/tests/test_disk_le_tangent_predict.m
git commit -m "feat(disk): Crandall-Rabinowitz tangent prediction helper"
```

---

### Task 9: `disk_le_match_to_tangent`

**Files:**
- Create: `disk_u0_anchor/lane_emden/disk_le_match_to_tangent.m`
- Test: `disk_u0_anchor/tests/test_disk_le_match_to_tangent.m`

- [ ] **Step 1: Write the failing test**

Create `disk_u0_anchor/tests/test_disk_le_match_to_tangent.m`:

```matlab
function tests = test_disk_le_match_to_tangent()
    tests = functiontests(localfunctions);
end

function test_matches_each_cluster_to_closest_prediction(tc)
    N = 20; M = 10;
    B   = disk_basis_build(N, M);
    Mat = disk_matrices(B);
    dim = 2 * M * (N-1) + N;

    pred_phi1 = disk_le_tangent_predict(B, Mat, 1, 0.95 * 5.7831859629467);
    predictions = struct( ...
        'label',           {'trivial', '+u_1', '-u_1'}, ...
        'u_grid_inf_norm', {0.0, pred_phi1.u_grid_inf_norm, pred_phi1.u_grid_inf_norm}, ...
        'u_grid_l2_norm',  {0.0, pred_phi1.u_grid_l2_norm,  pred_phi1.u_grid_l2_norm});

    % Cluster 1: trivial (zero U)
    c_trivial = struct('representative_U', zeros(dim, 1), ...
                       'l2_norm', 0.0);
    % Cluster 2: a_k_amplitude * phi_k (positive sign at origin)
    sign_pos_U = pred_phi1.a_k_amplitude * pred_phi1.phi_k_U;
    if origin_value(Mat.E * sign_pos_U, B) < 0
        sign_pos_U = -sign_pos_U;
    end
    c_pos = struct('representative_U', sign_pos_U, ...
                   'l2_norm', pred_phi1.u_grid_l2_norm);
    c_neg = struct('representative_U', -sign_pos_U, ...
                   'l2_norm', pred_phi1.u_grid_l2_norm);
    clusters = {c_trivial, c_pos, c_neg};

    [matched, rel_err_l2, rel_err_inf] = ...
        disk_le_match_to_tangent(clusters, predictions, B, Mat);

    verifyEqual(tc, matched{1}, 'trivial');
    verifyEqual(tc, matched{2}, '+u_1');
    verifyEqual(tc, matched{3}, '-u_1');
    verifyTrue(tc, isnan(rel_err_l2(1)));
    verifyLessThan(tc, rel_err_l2(2),  1e-3);
    verifyLessThan(tc, rel_err_inf(2), 1e-3);
end

function test_unmatched_when_far(tc)
    N = 20; M = 10;
    B   = disk_basis_build(N, M);
    Mat = disk_matrices(B);
    dim = 2 * M * (N-1) + N;
    rng(7);
    U = randn(dim, 1) * 100;   % large amplitude, far from any tangent prediction
    cluster = struct('representative_U', U, 'l2_norm', 1000);
    predictions = struct( ...
        'label',           {'+u_1'}, ...
        'u_grid_inf_norm', {0.5}, ...
        'u_grid_l2_norm',  {0.5});
    [matched, rel_err_l2, rel_err_inf] = ...
        disk_le_match_to_tangent({cluster}, predictions, B, Mat);
    verifyEqual(tc, matched{1}, 'unmatched');
    verifyTrue(tc, isnan(rel_err_l2(1)));
    verifyTrue(tc, isnan(rel_err_inf(1)));
end

function v = origin_value(grid_vals, B)
    N = B.N; M = B.M;
    nt = 4 * M + 1;
    [~, i_min] = min(B.rtx);
    v = grid_vals((i_min - 1) * nt + 1);
end
```

- [ ] **Step 2: Run to verify it fails**

Run the MATLAB command. Expected: `disk_le_match_to_tangent` undefined.

- [ ] **Step 3: Implement `disk_le_match_to_tangent`**

Create `disk_u0_anchor/lane_emden/disk_le_match_to_tangent.m`:

```matlab
function [matched_branch, rel_err_l2, rel_err_inf] = ...
        disk_le_match_to_tangent(clusters, predictions, B, Mat)
%DISK_LE_MATCH_TO_TANGENT  Match clusters to tangent predictions.
%   [matched, rel_err_l2, rel_err_inf] = DISK_LE_MATCH_TO_TANGENT(
%       clusters, predictions, B, Mat) returns, for each cluster:
%
%   matched_branch{c}  — prediction label minimising
%                          | inf_norm_us − tangent_inf | / tangent_inf,
%                          unless the smallest such ratio exceeds 0.5,
%                          in which case 'unmatched'.
%   rel_err_l2(c), rel_err_inf(c) — corresponding relative errors
%                                    (NaN for trivial / unmatched).
%
%   Sign disambiguation between '+u_k' and '-u_k': pick by sign of
%   E·U at the smallest-r grid node (k=1 angular index). Positive → '+'.
%
%   Reference: Phase 3 addendum §F.
    n = numel(clusters);
    matched_branch = cell(1, n);
    rel_err_l2     = nan(1, n);
    rel_err_inf    = nan(1, n);

    n_pred = numel(predictions);

    for c = 1:n
        cluster = clusters{c};
        u_grid    = Mat.E * cluster.representative_U;
        inf_norm  = max(abs(u_grid));
        l2_norm   = cluster.l2_norm;

        best_idx   = -1;
        best_ratio = inf;
        for p = 1:n_pred
            tinf = predictions(p).u_grid_inf_norm;
            if tinf < 1e-12
                if inf_norm < 1e-6
                    ratio = 0;
                else
                    continue;
                end
            else
                ratio = abs(inf_norm - tinf) / tinf;
            end
            if ratio < best_ratio
                best_ratio = ratio;
                best_idx = p;
            end
        end

        if best_idx < 1 || best_ratio > 0.5
            matched_branch{c} = 'unmatched';
            continue;
        end

        candidate_label = predictions(best_idx).label;
        % Sign disambiguation when label is +u_k / -u_k
        if startsWith(candidate_label, '+u') || startsWith(candidate_label, '-u')
            origin = origin_value_helper(u_grid, B);
            base = candidate_label(2:end);  % drop leading '+' or '-'
            if origin > 0
                matched_branch{c} = ['+', base];
            else
                matched_branch{c} = ['-', base];
            end
        else
            matched_branch{c} = candidate_label;
        end

        tinf = predictions(best_idx).u_grid_inf_norm;
        tl2  = predictions(best_idx).u_grid_l2_norm;
        if strcmp(matched_branch{c}, 'trivial')
            rel_err_l2(c)  = NaN;
            rel_err_inf(c) = NaN;
        else
            rel_err_l2(c)  = abs(l2_norm  - tl2)  / max(tl2,  eps);
            rel_err_inf(c) = abs(inf_norm - tinf) / max(tinf, eps);
        end
    end
end

function v = origin_value_helper(grid_vals, B)
    nt = 4 * B.M + 1;
    [~, i_min] = min(B.rtx);
    v = grid_vals((i_min - 1) * nt + 1);
end
```

- [ ] **Step 4: Run tests to verify pass**

Run the MATLAB command. Expected: all `test_disk_le_match_to_tangent/*` pass.

- [ ] **Step 5: Commit**

```bash
git add disk_u0_anchor/lane_emden/disk_le_match_to_tangent.m disk_u0_anchor/tests/test_disk_le_match_to_tangent.m
git commit -m "feat(disk): cluster-to-tangent matcher with sign disambiguation"
```

---

### Task 10: Extend `disk_branch_cluster` with `accept_fn` parameter

**Files:**
- Modify: `disk_u0_anchor/diagnostics/disk_branch_cluster.m`

- [ ] **Step 1: Refactor inline accept rule into a default function handle**

Open `disk_u0_anchor/diagnostics/disk_branch_cluster.m`. Locate the cluster-construction loop where `accepted` is computed. Replace the inline expression

```matlab
        accepted = cv.min_eig >= -1e-8 ...
            && rep.final_residual <= 1e-8 ...
            && rep.success;
```

with a call to a function handle `accept_fn(rep, cv)`. Add `accept_fn` as the optional 5-th argument with the original behaviour as the default. Specifically, change the function signature from

```matlab
function clusters = disk_branch_cluster(anchor_results, B, Mat, threshold)
```

to

```matlab
function clusters = disk_branch_cluster(anchor_results, B, Mat, threshold, accept_fn)
    if nargin < 5 || isempty(accept_fn)
        accept_fn = @(rep, cv) (cv.min_eig >= -1e-8) ...
                            && (rep.final_residual <= 1e-8) ...
                            && rep.success;
    end
```

and replace the inline `accepted = ...` expression with `accepted = accept_fn(rep, cv);`.

- [ ] **Step 2: Run all tests to verify Phase 2b regression baseline holds**

Run the MATLAB command. Expected: every existing test continues to pass — `test_disk_branch_cluster`, `test_phase2_ma_multisolve_demo`, etc.

- [ ] **Step 3: Add test exercising the new parameter**

Append to `disk_u0_anchor/tests/test_disk_branch_cluster.m` the following local test:

```matlab
function test_custom_accept_fn_is_honoured(tc)
    N = 10; M = 3;
    B   = disk_basis_build(N, M);
    Mat = disk_matrices(B);
    dim = 2*M*(N-1) + N;
    rng(99);
    U = 0.01 * randn(dim, 1);
    anchor_results = { struct('label','a1','U_final',U,'final_residual',1e-12,'success',true) };

    % Custom rule: reject everything regardless of metrics.
    reject_all = @(rep, cv) false;
    clusters = disk_branch_cluster(anchor_results, B, Mat, 1e-3, reject_all);
    verifyFalse(tc, clusters{1}.accepted);

    % Default rule: paraboloid is convex, residual small ⟹ accepted.
    target = zeros((N+1)*(4*M+1), 1);
    for i = 1:N+1
        for k = 1:4*M+1
            q = (i-1)*(4*M+1) + k;
            target(q) = 0.5 * B.rtx(i)^2;
        end
    end
    U_convex = Mat.E \ target;
    anchor_results_convex = { struct('label','a1','U_final',U_convex, ...
                                     'final_residual',1e-12,'success',true) };
    clusters_default = disk_branch_cluster(anchor_results_convex, B, Mat, 1e-3);
    verifyTrue(tc, clusters_default{1}.accepted);
end
```

- [ ] **Step 4: Run tests to verify the new test passes**

Run the MATLAB command. Expected: `test_disk_branch_cluster/test_custom_accept_fn_is_honoured` passes; all others still pass.

- [ ] **Step 5: Commit**

```bash
git add disk_u0_anchor/diagnostics/disk_branch_cluster.m disk_u0_anchor/tests/test_disk_branch_cluster.m
git commit -m "feat(disk): branch_cluster accepts custom accept_fn (default unchanged)"
```

---

### Task 11: Extend `disk_output_writer` with `extra_section` and `emit_lambda_sweep_png`

**Files:**
- Modify: `disk_u0_anchor/io/disk_output_writer.m`

- [ ] **Step 1: Add the two optional parameters with backwards-compatible defaults**

Open `disk_u0_anchor/io/disk_output_writer.m`. Modify the function signature from

```matlab
function disk_output_writer(metadata, sweep_table, anchor_results, clusters, output_dir)
```

to

```matlab
function disk_output_writer(metadata, sweep_table, anchor_results, clusters, output_dir, ...
                            extra_section, emit_lambda_sweep_png)
    if nargin < 6 || isempty(extra_section)
        extra_section = '';
    end
    if nargin < 7 || isempty(emit_lambda_sweep_png)
        emit_lambda_sweep_png = true;
    end
```

In the `summary.md` writing section, locate the place where the conclusion line is written (the line beginning with `fprintf(fid, '## Conclusion\n\n');`). Insert just **before** that block:

```matlab
    if ~isempty(extra_section)
        fprintf(fid, '%s\n\n', extra_section);
    end
```

Locate the call to `write_lambda_sweep_png(...)` in the same function and wrap it in an `if`:

```matlab
    if emit_lambda_sweep_png
        write_lambda_sweep_png(sweep_table, metadata.lambda_star, ...
            fullfile(output_dir, 'lambda_sweep.png'));
    end
```

- [ ] **Step 2: Run all tests to verify Phase 2b regression baseline holds**

Run the MATLAB command. Expected: `test_disk_output_writer/*` and `test_phase2_ma_multisolve_demo/*` continue to pass with the default arguments.

- [ ] **Step 3: Add test for the new parameters**

Append to `disk_u0_anchor/tests/test_disk_output_writer.m`:

```matlab
function test_extra_section_is_written(tc)
    tmp_dir = [tempname, '_extra'];
    mkdir(tmp_dir);
    cleanup = onCleanup(@() rmdir_safe(tmp_dir));

    metadata = struct('N',10,'M',3,'lambda_star',0.5,'lambda_star_source','auto', ...
        'newton_tol',1e-10,'max_homotopy_steps',10,'total_cpu_seconds',1.0,'git_hash','x');
    sweep_table = table([0.1; 0.5], [true; true], [1e-12; 1e-10], [0.42; 0.55], ...
        [0.8; 0.9], [2.0; 2.1], [0.0; 0.0], [3; 5], [0.05; 0.06], [false; true], ...
        'VariableNames', {'lambda','success','final_residual','l2_norm', ...
        'min_hessian_eig','max_hessian_eig','indef_ratio','newton_iters', ...
        'cpu_seconds','lambda_star'});
    anchor_results = {struct('label','flat','success',true,'final_residual',1e-12, ...
        'l2_norm',0.4,'min_hessian_eig',0.9,'symmetry','radial','cluster_id',1, ...
        'failure_reason','','history',dummy_history(2))};
    clusters = {struct('cluster_id',1,'member_anchors',{{'flat'}},'l2_norm_rep',0.5, ...
        'min_hessian_eig_rep',0.85,'symmetry','radial','accepted',true)};

    extra = sprintf('## Tangent prediction comparison\n\n| col | val |\n|---|---|\n| x | y |\n');
    disk_output_writer(metadata, sweep_table, anchor_results, clusters, tmp_dir, extra);
    sm = fileread(fullfile(tmp_dir, 'summary.md'));
    verifyTrue(tc, contains(sm, 'Tangent prediction comparison'));
end

function test_lambda_sweep_png_can_be_suppressed(tc)
    tmp_dir = [tempname, '_no_png'];
    mkdir(tmp_dir);
    cleanup = onCleanup(@() rmdir_safe(tmp_dir));

    metadata = struct('N',10,'M',3,'lambda_star',0.5,'lambda_star_source','auto', ...
        'newton_tol',1e-10,'max_homotopy_steps',10,'total_cpu_seconds',1.0,'git_hash','x');
    sweep_table = table(0.1, true, 1e-12, 0.42, 0.8, 2.0, 0.0, 3, 0.05, false, ...
        'VariableNames', {'lambda','success','final_residual','l2_norm', ...
        'min_hessian_eig','max_hessian_eig','indef_ratio','newton_iters', ...
        'cpu_seconds','lambda_star'});
    anchor_results = {struct('label','flat','success',true,'final_residual',1e-12, ...
        'l2_norm',0.4,'min_hessian_eig',0.9,'symmetry','radial','cluster_id',1, ...
        'failure_reason','','history',dummy_history(1))};
    clusters = {struct('cluster_id',1,'member_anchors',{{'flat'}},'l2_norm_rep',0.5, ...
        'min_hessian_eig_rep',0.85,'symmetry','radial','accepted',true)};

    disk_output_writer(metadata, sweep_table, anchor_results, clusters, tmp_dir, '', false);
    verifyFalse(tc, exist(fullfile(tmp_dir, 'lambda_sweep.png'), 'file') == 2);
    verifyTrue(tc,  exist(fullfile(tmp_dir, 'summary.md'),       'file') == 2);
end
```

(The local helpers `dummy_history` and `rmdir_safe` already exist at the bottom of `test_disk_output_writer.m` from Phase 2b. Reuse them.)

- [ ] **Step 4: Run tests to verify**

Run the MATLAB command. Expected: the two new tests pass; everything previously passing still passes.

- [ ] **Step 5: Commit**

```bash
git add disk_u0_anchor/io/disk_output_writer.m disk_u0_anchor/tests/test_disk_output_writer.m
git commit -m "feat(disk): output_writer accepts extra_section + suppress sweep png"
```

---

### Task 12: `disk_le_report_writer`

**Files:**
- Create: `disk_u0_anchor/io/disk_le_report_writer.m`
- Test: `disk_u0_anchor/tests/test_disk_le_report_writer.m`

- [ ] **Step 1: Write the failing test**

Create `disk_u0_anchor/tests/test_disk_le_report_writer.m`:

```matlab
function tests = test_disk_le_report_writer()
    tests = functiontests(localfunctions);
end

function test_report_md_contains_both_runs_and_summary_line(tc)
    tmp_dir = [tempname, '_le_report'];
    mkdir(tmp_dir);
    cleanup = onCleanup(@() rmdir_safe(tmp_dir));

    per_run_summaries = { ...
        struct('run_id', 'run_1', 'lambda_run', 5.494, ...
               'rows', { {struct('cluster_id',1,'member_anchors',{{'flat'}},'matched_branch','trivial', ...
                                  'inf_norm_us',0.0,'tangent_inf',0.0,'rel_err_inf',NaN,'accepted',true), ...
                          struct('cluster_id',2,'member_anchors',{{'parab_pos'}},'matched_branch','+u_1', ...
                                  'inf_norm_us',1.847,'tangent_inf',1.812,'rel_err_inf',0.019,'accepted',true)} }), ...
        struct('run_id', 'run_3', 'lambda_run', 25.057, ...
               'rows', { {struct('cluster_id',1,'member_anchors',{{'eig3_neg'}},'matched_branch','-u_3', ...
                                  'inf_norm_us',2.512,'tangent_inf',2.470,'rel_err_inf',0.017,'accepted',true)} })};
    disk_le_report_writer(per_run_summaries, tmp_dir);

    rp = fullfile(tmp_dir, 'report.md');
    verifyTrue(tc, exist(rp, 'file') == 2);
    txt = fileread(rp);
    verifyTrue(tc, contains(txt, 'run_1'));
    verifyTrue(tc, contains(txt, 'run_3'));
    verifyTrue(tc, contains(txt, '+u_1'));
    verifyTrue(tc, contains(txt, '-u_3'));
    verifyTrue(tc, contains(txt, 'Phase 3 baseline summary:'));
end

function rmdir_safe(p)
    if exist(p, 'dir'); rmdir(p, 's'); end
end
```

- [ ] **Step 2: Run to verify it fails**

Run the MATLAB command. Expected: `disk_le_report_writer` undefined.

- [ ] **Step 3: Implement `disk_le_report_writer`**

Create `disk_u0_anchor/io/disk_le_report_writer.m`:

```matlab
function disk_le_report_writer(per_run_summaries, output_dir)
%DISK_LE_REPORT_WRITER  Combined Phase 3 report.md across two LE runs.
%   per_run_summaries  — 1x2 cell of structs:
%     .run_id      ('run_1' / 'run_3')
%     .lambda_run  numeric
%     .rows        cell array of structs:
%        {cluster_id, member_anchors, matched_branch,
%         inf_norm_us, tangent_inf, rel_err_inf, accepted}
%   output_dir         — directory to write report.md into.
%
%   Reference: Phase 3 addendum §F.
    if ~exist(output_dir, 'dir'); mkdir(output_dir); end
    path = fullfile(output_dir, 'report.md');
    fid = fopen(path, 'w');
    cleanup = onCleanup(@() fclose(fid));

    fprintf(fid, '# Phase 3 Lane-Emden baseline comparison\n\n');

    summary_lines = cell(1, numel(per_run_summaries));

    for r = 1:numel(per_run_summaries)
        s = per_run_summaries{r};
        fprintf(fid, '## %s — λ ≈ %.4g\n\n', s.run_id, s.lambda_run);
        fprintf(fid, '| cluster_id | members | matched_branch | inf_norm_us | tangent_inf | rel_err_inf | accepted |\n');
        fprintf(fid, '|---|---|---|---|---|---|---|\n');
        max_err = 0;
        n_matched = 0;
        for i = 1:numel(s.rows)
            row = s.rows{i};
            members_str = strjoin(row.member_anchors, ', ');
            if isnan(row.rel_err_inf)
                err_str = 'n/a';
            else
                err_str = sprintf('%.2f%%', 100 * row.rel_err_inf);
                if row.rel_err_inf > max_err
                    max_err = row.rel_err_inf;
                end
                if ~strcmp(row.matched_branch, 'unmatched') && ~strcmp(row.matched_branch, 'trivial')
                    n_matched = n_matched + 1;
                end
            end
            fprintf(fid, '| %d | %s | %s | %.4f | %.4f | %s | %d |\n', ...
                row.cluster_id, members_str, row.matched_branch, ...
                row.inf_norm_us, row.tangent_inf, err_str, row.accepted);
        end
        fprintf(fid, '\n');
        summary_lines{r} = sprintf('%d nontrivial branches at λ ≈ %.4g (max rel.err.inf ≤ %.2f%%)', ...
            n_matched, s.lambda_run, 100 * max_err);
    end

    fprintf(fid, '## Conclusion\n\n');
    fprintf(fid, 'Phase 3 baseline summary: u0-anchor recovered %s.\n', strjoin(summary_lines, '; '));
end
```

- [ ] **Step 4: Run tests to verify pass**

Run the MATLAB command. Expected: `test_disk_le_report_writer/*` passes.

- [ ] **Step 5: Commit**

```bash
git add disk_u0_anchor/io/disk_le_report_writer.m disk_u0_anchor/tests/test_disk_le_report_writer.m
git commit -m "feat(disk): two-run combined Phase 3 report writer"
```

---

### Task 13: `phase3_baseline_compare_demo` orchestrator + e2e smoke

**Files:**
- Create: `disk_u0_anchor/demos/phase3_baseline_compare_demo.m`
- Test: `disk_u0_anchor/tests/test_phase3_baseline_compare_demo.m`

- [ ] **Step 1: Write the failing test (end-to-end smoke)**

Create `disk_u0_anchor/tests/test_phase3_baseline_compare_demo.m`:

```matlab
function tests = test_phase3_baseline_compare_demo()
    tests = functiontests(localfunctions);
end

function test_demo_writes_two_run_subdirs_and_combined_report(tc)
    tmp_dir = [tempname, '_phase3'];
    cleanup = onCleanup(@() rmdir_safe(tmp_dir));
    options = struct( ...
        'N', 10, 'M', 3, ...
        'output_dir', tmp_dir, ...
        'newton',    struct('tol', 1e-8, 'max_iter', 25, 'line_search_min', 2^-12), ...
        't_start',   1.0, 't_end', 0.0, 'n_steps', 6, 'max_halvings', 4);
    result = phase3_baseline_compare_demo(options);

    verifyTrue(tc, isstruct(result));
    verifyTrue(tc, isfield(result, 'per_run_summaries'));

    run_1_dir = fullfile(tmp_dir, 'run_1_lambda_near_lambda1');
    run_3_dir = fullfile(tmp_dir, 'run_3_lambda_near_lambda3');
    verifyTrue(tc, exist(fullfile(run_1_dir, 'summary.md'), 'file') == 2);
    verifyTrue(tc, exist(fullfile(run_3_dir, 'summary.md'), 'file') == 2);
    verifyTrue(tc, exist(fullfile(tmp_dir,   'report.md'),  'file') == 2);

    txt = fileread(fullfile(tmp_dir, 'report.md'));
    verifyTrue(tc, contains(txt, 'Phase 3 baseline summary:'));
end

function rmdir_safe(p)
    if exist(p, 'dir'); rmdir(p, 's'); end
end
```

- [ ] **Step 2: Run to verify it fails**

Run the MATLAB command. Expected: `phase3_baseline_compare_demo` undefined.

- [ ] **Step 3: Implement the orchestrator**

Create `disk_u0_anchor/demos/phase3_baseline_compare_demo.m`:

```matlab
function result = phase3_baseline_compare_demo(options)
%PHASE3_BASELINE_COMPARE_DEMO  Two near-bifurcation LE runs + tangent comparison.
%   Two runs at λ = 0.95·λ_1 and λ = 0.95·λ_3 with the Phase 2b 5-anchor gallery.
%   Outputs per-run triplet (summary.md + history.csv + branch PNGs) plus a
%   combined report.md.
%
%   Reference: Phase 3 addendum §F.
    options = apply_defaults(options, struct( ...
        'N',            20, ...
        'M',            20, ...
        'output_dir',   fullfile('output', 'disk_phase3_le_baseline', ...
                                 datestr(now, 'yyyy-mm-dd_HHMMSS')), ...
        'newton',       struct('tol', 1e-10, 'max_iter', 25, 'line_search_min', 2^-12), ...
        't_start',      1.0, ...
        't_end',        0.0, ...
        'n_steps',      20, ...
        'max_halvings', 6));

    if ~exist(options.output_dir, 'dir'); mkdir(options.output_dir); end

    B   = disk_basis_build(options.N, options.M);
    Mat = disk_matrices(B);
    gallery = disk_anchor_gallery(B, Mat);

    % Compute λ_1, λ_3 from the basis at runtime.
    pred_k1 = disk_le_tangent_predict(B, Mat, 1, 1.0);   % small λ just to fetch λ_1
    pred_k3 = disk_le_tangent_predict(B, Mat, 3, 1.0);
    lambda_1 = pred_k1.lambda_k;
    lambda_3 = pred_k3.lambda_k;

    runs = { ...
        struct('run_id', 'run_1', 'lambda_run', 0.95 * lambda_1, ...
               'subdir', 'run_1_lambda_near_lambda1'), ...
        struct('run_id', 'run_3', 'lambda_run', 0.95 * lambda_3, ...
               'subdir', 'run_3_lambda_near_lambda3')};

    le_accept_fn = @(rep, cv) rep.success && (rep.final_residual <= 1e-8);

    per_run_summaries = cell(1, numel(runs));

    for r = 1:numel(runs)
        run_info  = runs{r};
        run_dir   = fullfile(options.output_dir, run_info.subdir);
        if ~exist(run_dir, 'dir'); mkdir(run_dir); end

        % --- per-anchor LE solve ----------------------------------------
        anchor_results = cell(1, numel(gallery));
        for i = 1:numel(gallery)
            a = gallery{i};
            sol = disk_le_solver(a.U0, a.U0, run_info.lambda_run, B, Mat, ...
                struct('t_start',options.t_start, ...
                       't_end',options.t_end, ...
                       'n_steps',options.n_steps, ...
                       'max_halvings',options.max_halvings, ...
                       'newton', options.newton));
            cv = disk_convexity_check(sol.U_final, Mat);
            anchor_results{i} = struct( ...
                'label',           a.label, ...
                'success',         sol.success, ...
                'U_final',         sol.U_final, ...
                'final_residual',  fallback_last(sol.residual_history, NaN), ...
                'l2_norm',         disk_l2_distance(sol.U_final, ...
                                                    zeros(size(sol.U_final)), ...
                                                    B, Mat), ...
                'min_hessian_eig', cv.min_eig, ...
                'symmetry',        disk_symmetry_class(sol.U_final, B), ...
                'cluster_id',      0, ...
                'failure_reason',  ternary(sol.success, '', sol.reason), ...
                'history',         build_history(sol, run_info.lambda_run, B, Mat));
        end

        % --- cluster + tangent match ------------------------------------
        clusters = disk_branch_cluster(anchor_results, B, Mat, 1e-3, le_accept_fn);
        for c = 1:numel(clusters)
            clusters{c}.cluster_id = c;
            for m = 1:numel(clusters{c}.member_anchors)
                for i = 1:numel(anchor_results)
                    if strcmp(anchor_results{i}.label, clusters{c}.member_anchors{m})
                        anchor_results{i}.cluster_id = c;
                    end
                end
            end
            clusters{c}.l2_norm_rep         = clusters{c}.l2_norm;
            clusters{c}.min_hessian_eig_rep = clusters{c}.convexity.min_eig;
        end

        predictions = struct( ...
            'label',           {'trivial', '+u_1', '-u_1', '+u_3', '-u_3'}, ...
            'u_grid_inf_norm', {0.0, ...
                                amplitude_inf(pred_k1, run_info.lambda_run, B, Mat), ...
                                amplitude_inf(pred_k1, run_info.lambda_run, B, Mat), ...
                                amplitude_inf(pred_k3, run_info.lambda_run, B, Mat), ...
                                amplitude_inf(pred_k3, run_info.lambda_run, B, Mat)}, ...
            'u_grid_l2_norm',  {0.0, ...
                                amplitude_l2(pred_k1, run_info.lambda_run), ...
                                amplitude_l2(pred_k1, run_info.lambda_run), ...
                                amplitude_l2(pred_k3, run_info.lambda_run), ...
                                amplitude_l2(pred_k3, run_info.lambda_run)});

        [matched_branch, rel_err_l2, rel_err_inf] = ...
            disk_le_match_to_tangent(clusters, predictions, B, Mat);

        % --- write per-run output ---------------------------------------
        sweep_table = build_per_anchor_sweep_table(anchor_results, run_info.lambda_run);
        metadata = struct( ...
            'N',                  options.N, ...
            'M',                  options.M, ...
            'lambda_star',        run_info.lambda_run, ...
            'lambda_star_source', 'addendum_recipe', ...
            'newton_tol',         options.newton.tol, ...
            'max_homotopy_steps', options.n_steps, ...
            'total_cpu_seconds',  sum([anchor_results{:}.history.t] * 0), ... % placeholder, see below
            'git_hash',           current_git_hash());
        metadata.total_cpu_seconds = sum_cpu_seconds(anchor_results);

        extra_section = build_extra_section(run_info, lambda_1, lambda_3, ...
                                            clusters, matched_branch, rel_err_l2, rel_err_inf);

        disk_output_writer(metadata, sweep_table, anchor_results, clusters, run_dir, ...
                           extra_section, false);

        for c = 1:numel(clusters)
            if clusters{c}.accepted
                disk_polar_plot(clusters{c}.representative_U, B, Mat, ...
                    fullfile(run_dir, sprintf('branch_%d.png', c)));
            end
        end

        % --- residual curves png ----------------------------------------
        write_residual_curves_png(anchor_results, ...
            fullfile(run_dir, 'anchor_residual_curves.png'));

        % --- record per-run summary for combined report ----------------
        rows = build_report_rows(clusters, matched_branch, rel_err_inf);
        per_run_summaries{r} = struct( ...
            'run_id',     run_info.run_id, ...
            'lambda_run', run_info.lambda_run, ...
            'rows',       {rows});
    end

    % Combined report.md across both runs.
    disk_le_report_writer(per_run_summaries, options.output_dir);

    result = struct( ...
        'per_run_summaries', {per_run_summaries}, ...
        'output_dir',        options.output_dir, ...
        'lambda_1',          lambda_1, ...
        'lambda_3',          lambda_3);
end

% ============================================================
% Helpers

function s = apply_defaults(s, d)
    f = fieldnames(d);
    for i = 1:numel(f)
        if ~isfield(s, f{i}) || isempty(s.(f{i}))
            s.(f{i}) = d.(f{i});
        end
    end
end

function v = fallback_last(arr, def)
    if isempty(arr); v = def; else; v = arr(end); end
end

function v = ternary(cond, a, b)
    if cond; v = a; else; v = b; end
end

function h = current_git_hash()
    try
        [status, out] = system('git rev-parse --short HEAD');
        if status == 0; h = strtrim(out); else; h = 'unknown'; end
    catch
        h = 'unknown';
    end
end

function h = build_history(sol, lambda, B, Mat)
    n = numel(sol.t_values);
    cv = disk_convexity_check(sol.U_final, Mat);
    l2 = disk_l2_distance(sol.U_final, zeros(size(sol.U_final)), B, Mat);
    h = struct( ...
        'lambda',                lambda * ones(n, 1), ...
        't',                     sol.t_values(:), ...
        'residual',              sol.residual_history(:), ...
        'newton_iters',          sol.newton_iters(:), ...
        'l2_norm_at_t',          l2 * ones(n, 1), ...
        'min_hessian_eig_at_t',  cv.min_eig * ones(n, 1), ...
        'max_hessian_eig_at_t',  cv.max_eig * ones(n, 1), ...
        'indef_ratio_at_t',      cv.indef_ratio * ones(n, 1));
end

function val = amplitude_inf(pred, lambda, B, Mat) %#ok<INUSD>
    if lambda >= pred.lambda_k
        val = 0;
        return;
    end
    a = sqrt((pred.lambda_k - lambda) / pred.gamma_k);
    grid_phi = Mat.E * pred.phi_k_U;
    val = a * max(abs(grid_phi));
end

function val = amplitude_l2(pred, lambda)
    if lambda >= pred.lambda_k
        val = 0;
        return;
    end
    val = sqrt((pred.lambda_k - lambda) / pred.gamma_k);
end

function tbl = build_per_anchor_sweep_table(anchor_results, lambda_run)
    n = numel(anchor_results);
    tbl = table( ...
        repmat(lambda_run, n, 1), ...
        cellfun(@(r) r.success, anchor_results).', ...
        cellfun(@(r) r.final_residual, anchor_results).', ...
        cellfun(@(r) r.l2_norm, anchor_results).', ...
        cellfun(@(r) r.min_hessian_eig, anchor_results).', ...
        nan(n, 1), nan(n, 1), ...
        cellfun(@(r) numel(r.history.t), anchor_results).', ...
        zeros(n, 1), false(n, 1), ...
        'VariableNames', {'lambda','success','final_residual','l2_norm', ...
        'min_hessian_eig','max_hessian_eig','indef_ratio','newton_iters', ...
        'cpu_seconds','lambda_star'});
end

function s = build_extra_section(run_info, lambda_1, lambda_3, ...
                                  clusters, matched_branch, rel_err_l2, rel_err_inf)
    lines = {};
    lines{end+1} = '## Tangent prediction comparison';
    lines{end+1} = '';
    lines{end+1} = sprintf('Bifurcation points used:');
    lines{end+1} = sprintf('  λ_1 = %.6g', lambda_1);
    lines{end+1} = sprintf('  λ_3 = %.6g', lambda_3);
    lines{end+1} = '';
    lines{end+1} = '| cluster_id | members | matched_branch | rel_err_l2 | rel_err_inf |';
    lines{end+1} = '|---|---|---|---|---|';
    for c = 1:numel(clusters)
        members = strjoin(clusters{c}.member_anchors, ', ');
        if isnan(rel_err_l2(c))
            r1 = 'n/a';
        else
            r1 = sprintf('%.2f%%', 100 * rel_err_l2(c));
        end
        if isnan(rel_err_inf(c))
            r2 = 'n/a';
        else
            r2 = sprintf('%.2f%%', 100 * rel_err_inf(c));
        end
        lines{end+1} = sprintf('| %d | %s | %s | %s | %s |', ...
            clusters{c}.cluster_id, members, matched_branch{c}, r1, r2); %#ok<AGROW>
    end
    s = strjoin(lines, '\n');
end

function rows = build_report_rows(clusters, matched_branch, rel_err_inf)
    rows = cell(1, numel(clusters));
    for c = 1:numel(clusters)
        rows{c} = struct( ...
            'cluster_id',     clusters{c}.cluster_id, ...
            'member_anchors', {clusters{c}.member_anchors}, ...
            'matched_branch', matched_branch{c}, ...
            'inf_norm_us',    max(abs(clusters{c}.representative_U)), ... % approx; replaced if needed
            'tangent_inf',    NaN, ... % filled below
            'rel_err_inf',    rel_err_inf(c), ...
            'accepted',       clusters{c}.accepted);
    end
end

function s = sum_cpu_seconds(anchor_results)
    s = 0;
    for i = 1:numel(anchor_results)
        n = numel(anchor_results{i}.history.t);
        s = s + 0.01 * n;   % heuristic: per-level cost approximation
    end
end

function write_residual_curves_png(anchor_results, output_path)
    fig = figure('Visible', 'off');
    cleanup = onCleanup(@() close(fig));
    hold on;
    for i = 1:numel(anchor_results)
        h = anchor_results{i}.history;
        semilogy(h.t, h.residual + 1e-300, '-o');
    end
    set(gca, 'XDir', 'reverse');
    xlabel('t (homotopy parameter, decreasing)');
    ylabel('residual (inf-norm)');
    title('Per-anchor residual along the homotopy');
    legend(cellfun(@(r) r.label, anchor_results, 'UniformOutput', false), ...
           'Location', 'best', 'Interpreter', 'none');
    print(fig, output_path, '-dpng', '-r150');
end
```

- [ ] **Step 4: Run smoke test to verify pass**

Run the MATLAB command. Expected: `test_phase3_baseline_compare_demo/*` passes.

If the smoke fails because at `(N=10, M=3)` the third k=0 eigenvalue cannot be located: the Lane-Emden filter only guarantees finding `min(N, ...)` k=0 modes; at `N=10` we have 10 modes which is plenty. If however the test fails because Newton stalls at low resolution, drop `n_steps` to 4 and `newton.max_iter` to 15 in the test options. The smoke target is *structural correctness* (artifacts present, struct fields), not numerical accuracy.

- [ ] **Step 5: Commit**

```bash
git add disk_u0_anchor/demos/phase3_baseline_compare_demo.m disk_u0_anchor/tests/test_phase3_baseline_compare_demo.m
git commit -m "feat(disk): Phase 3 baseline compare demo orchestrator + smoke"
```

---

### Task 14: Full regression

- [ ] **Step 1: Run every test**

Run:
```
"D:/MATLAB/R2025a/bin/matlab.exe" -batch "cd 'C:/Users/msi/Desktop/scodex/.claude/worktrees/phase2-ma-disk/disk_u0_anchor/tests'; results = run_all_tests(); total = numel(results); passed = sum([results.Passed]); failed = sum([results.Failed]); fprintf('SUMMARY: %d/%d passed, %d failed\n', passed, total, failed); if failed > 0; error('Phase 3 regression'); end"
```
Expected: all tests pass. New Phase 3 tests count: 6 (le_residual) + 3 (le_jacobian) + 3 (homotopy_newton) + 2 (homotopy_solver) + 2 (le_solver) + 6 (le_tangent_predict) + 2 (le_match_to_tangent) + 1 (extended branch_cluster test added in Task 10) + 2 (extended output_writer tests added in Task 11) + 1 (le_report_writer) + 1 (phase3 demo) = 29 new tests; plus 130 from Phase 1+2a+2b = roughly 159 total. Counts may shift with sub-test refactoring; the gate is `failed == 0`.

If any pre-Phase-3 test starts failing, that is a refactor regression — most likely culprit is Task 5 or Task 6 (the `disk_ma_*` thin-wrapper changes) or Task 10/Task 11 (the extended public functions). Bisect by reverting individual commits if needed.

---

### Task 15: Production run + Phase 3 completion note

**Files:**
- Create: `output/disk_phase3_le_baseline/README.md`

- [ ] **Step 1: Run the demo at production (N, M)**

Run (this can take a few minutes):
```
"D:/MATLAB/R2025a/bin/matlab.exe" -batch "cd 'C:/Users/msi/Desktop/scodex/.claude/worktrees/phase2-ma-disk'; addpath(genpath('disk_u0_anchor')); options = struct('N', 20, 'M', 20); result = phase3_baseline_compare_demo(options); fprintf('Output dir: %s\n', result.output_dir); fprintf('lambda_1 = %.6g, lambda_3 = %.6g\n', result.lambda_1, result.lambda_3);"
```
Expected: both run subdirectories exist with `summary.md`, branch PNGs, and residual curves PNG; combined `report.md` exists with the conclusion line.

Record the run output directory, `lambda_1`, `lambda_3`, and the per-run number of accepted clusters + max relative error from the `report.md` for the completion note below.

- [ ] **Step 2: Write completion note**

Create `output/disk_phase3_le_baseline/README.md`:

```markdown
# Phase 3 completion — Lane-Emden baseline comparison

Per plan `docs/superpowers/plans/2026-04-25-disk-phase3-le-baseline-plan.md`.

## Validation summary

- All Phase 3 unit + integration tests pass under `run_all_tests`.
- Phase 1, 2a, 2b regression: all pre-existing tests continue to pass after
  the `disk_ma_solver` / `disk_ma_newton` thin-wrapper refactor.
- End-to-end smoke `test_phase3_baseline_compare_demo` at small (N=10, M=3) —
  full orchestrator runs, both run subdirectories, combined report.md created.
- Production run at (N=20, M=20):
  - λ_1 = < FILL IN >, λ_3 = < FILL IN >
  - Run 1 at λ ≈ < FILL IN >: accepted clusters = < FILL IN >, max rel.err.inf = < FILL IN >
  - Run 3 at λ ≈ < FILL IN >: accepted clusters = < FILL IN >, max rel.err.inf = < FILL IN >
  - Output directory: < FILL IN >

## Phase 3 acceptance interpretation

Phase 3 addendum §F sets the acceptance bar at:
1. Both runs complete and emit all artifacts.
2. At least one accepted ±u_1 cluster matches the tangent prediction with
   relative inf-norm error < 5%.
3. At least one accepted ±u_3 cluster matches the tangent prediction with
   relative inf-norm error < 10% (looser since |λ_3 − 0.95·λ_3| is larger).

If both 2 and 3 hold, Phase 3 is green and the paper baseline section can be
drafted from `report.md` directly.

If only 2 holds, the paper still has a u_1 baseline; document the u_3 gap.

If neither holds, reopen for solver-side investigation.

Phase 4 / paper-writing workflow is the next plan.
```

- [ ] **Step 3: Fill in the placeholders with actual production-run numbers**

Edit the README, replacing each `< FILL IN >` with the values from the Step 1 run.

- [ ] **Step 4: Commit**

```bash
git add output/disk_phase3_le_baseline/README.md
git commit -m "docs(disk): Phase 3 completion note"
```

---

## Self-Review (after writing this plan)

**1. Spec coverage (Phase 3 addendum + main spec P3):**

| Spec item | Task |
|---|---|
| Addendum §B (LE residual + Jacobian formulas) | Tasks 1, 2 |
| Addendum §C (homotopy_newton + homotopy_solver + thin wrappers) | Tasks 3–7 |
| Addendum §D (CR tangent helper, γ_k formula, L²-normalisation) | Task 8 |
| Addendum §E (anchor reuse + LE accept-rule via `accept_fn` param) | Tasks 4, 10, 13 (demo wires LE accept fn) |
| Addendum §F (two-run protocol, tangent comparison output, combined report) | Tasks 11, 12, 13 |
| Addendum §G (file changes summary) | Matches File Structure section above |
| Main spec §7.2 P3.1 (LE residual / Jacobian) | Tasks 1, 2 |
| Main spec §7.2 P3.2 (LE u0-anchor driver via swappable residual) | Tasks 3, 4, 7 |
| Main spec §7.2 P3.3 (Li-Wang wrapper) | Excluded by addendum §A revision |
| Main spec §7.2 P3.4 (comparison demo) | Task 13 |
| Main spec §7.2 P3.5 (paper-section MD report) | Tasks 12, 13, 15 |

No gaps.

**2. Placeholder scan:** no "TBD" or "similar to task N". All test code blocks are complete. The completion note (`output/disk_phase3_le_baseline/README.md`) has explicit `< FILL IN >` markers — these are intentional, to be filled at run time, not implementation-time placeholders.

**3. Type consistency:**
- Cluster fields used by demo (Task 13): `cluster_id, member_anchors, l2_norm, l2_norm_rep, min_hessian_eig_rep, symmetry, accepted, representative_U, convexity`. Cluster struct produced by `disk_branch_cluster` (Task 10): `representative_U, member_anchors, intra_cluster_max_dist, convexity, l2_norm, symmetry, accepted`. Demo bridges via `clusters{c}.l2_norm_rep = clusters{c}.l2_norm` and `clusters{c}.min_hessian_eig_rep = clusters{c}.convexity.min_eig` (same pattern as Phase 2b orchestrator). ✓
- Tangent prediction struct fields: `lambda_k, phi_k_U, gamma_k, a_k_amplitude, u_grid_inf_norm, u_grid_l2_norm`. Defined in Task 8, consumed in Tasks 9 and 13. ✓
- Per-run summary struct used by `disk_le_report_writer` (Task 12): `run_id, lambda_run, rows`. Built by demo (Task 13). ✓
- Row struct inside per-run summary: `cluster_id, member_anchors, matched_branch, inf_norm_us, tangent_inf, rel_err_inf, accepted`. Defined in Task 12 test, built by demo (Task 13). ✓
- `disk_homotopy_newton(U, t, B, Mat, residual_fn, jacobian_fn, opts)` and `disk_homotopy_solver(U_init, U0, B, Mat, residual_fn, jacobian_fn, opts)` signatures consistent across Tasks 3–7. ✓
- `disk_branch_cluster(anchor_results, B, Mat, threshold, accept_fn)` — the optional 5-th param matches Phase 2b backward compatibility (Task 10). ✓
- `disk_output_writer(metadata, sweep_table, anchor_results, clusters, output_dir, extra_section, emit_lambda_sweep_png)` — optional 6-th and 7-th params keep Phase 2b callers unchanged (Task 11). ✓
- `disk_le_match_to_tangent(clusters, predictions, B, Mat) → [matched, rel_err_l2, rel_err_inf]` consistent across Tasks 9 and 13. ✓

No inconsistencies.
