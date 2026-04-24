# Disk Phase 1 — Fourier-Legendre Basis & Laplacian Eigenvalues

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Stand up a vectorized, function-based MATLAB implementation of the Fourier-Legendre disk spectral basis (Shen 1997 III / Li-Wang 2013 §3.2), build the Laplacian radial matrices `A, A1, B, C, C1` matching the paper's formulas, and reproduce Li-Wang's first 10 -Δ eigenvalues on the unit disk to relative error < 1e-6.

**Architecture:** New code tree under `disk_u0_anchor/`. Basis helpers (`gauss_legendre_01`, `legendre_at_nodes`, `disk_basis_phi`, `disk_basis_psi`) compose into a top-level `disk_basis_build(N, M)` returning a struct `B`. Matrix builders (`matrix_A`, `matrix_A1`, `matrix_B`, `matrix_C`, `matrix_C1`) compose into `disk_matrices(B)` returning a struct `M`. The Phase 1 driver `disk_laplace_eig(B, M, k_requested)` assembles the block-diagonal Laplacian operator per Li-Wang `amd.m` lines 77–125 (verbatim port, vectorized), calls `eig`, returns the smallest eigenvalues. A demo script produces a comparison table against paper values; a live-run validation task compares against `amd.m` output directly.

**Tech Stack:** MATLAB (R2023b+ acceptable; no special toolboxes required beyond base). Tests use MATLAB `matlab.unittest` function-based form (`functiontests(localfunctions)`) so `runtests('test_…')` works from the command window.

**Spec reference:** `docs/superpowers/specs/2026-04-14-u0-anchor-disk-design.md` §5–§7.1 (Phase 1 deliverables P1.1–P1.6).

**Note on scope:** This plan covers Phase 1 only. Phase 2 (Monge-Ampère + u0-anchor) and Phase 3 (Li-Wang bifurcation baseline) will each get their own plan after Phase 1 lands and its results are reviewed.

**Note on execution environment:** MATLAB R2025a is installed at `D:\MATLAB\R2025a\bin\matlab.exe`. All tests and demos in this plan are driven from bash via `matlab -batch "..."` (see the "MATLAB execution" section below). Any agent or human executor with shell access to this worktree can run them end-to-end; no MATLAB command window is required.

---

## File structure

```
research_u0_multisolve/liwang_reference/         # NEW — read-only Li-Wang code
├── amd.m                                         # (copied verbatim)
├── amd_gj.m
├── amd_gj2.m
├── amd_gjf.m
├── gauss.m
├── r_jacobi.m
├── ht.m
└── README.md                                     # explains provenance + do-not-edit

disk_u0_anchor/                                   # NEW
├── README.md                                     # module orientation
├── basis/
│   ├── disk_basis_build.m                        # public: struct B builder
│   ├── disk_matrices.m                           # public: struct M builder (Phase 1 = Laplacian only)
│   └── helpers/
│       ├── gauss_legendre_01.m                   # GL nodes/weights on [0,1]
│       ├── legendre_at_nodes.m                   # shifted Legendre L_j at given x's
│       ├── disk_basis_phi.m                      # φ_j(r) = L_j − L_{j+1}  (k = 0)
│       ├── disk_basis_psi.m                      # ψ_j(r) = L_j − L_{j+2}  (k ≥ 1)
│       ├── matrix_A.m                            # tridiag, ψ stiffness (paper 3.4)
│       ├── matrix_A1.m                           # diag, φ stiffness
│       ├── matrix_B.m                            # tridiag, ψ angular coeff (paper 3.5)
│       ├── matrix_C.m                            # 7-diag, ψ mass (paper 3.6)
│       └── matrix_C1.m                           # φ mass
├── laplacian/
│   └── disk_laplace_eig.m                        # assemble + eig
├── demos/
│   └── phase1_laplace_eig_demo.m                 # the P1 deliverable script
└── tests/
    ├── run_all_tests.m                           # calls runtests over the whole tests dir
    ├── test_gauss_legendre_01.m
    ├── test_legendre_at_nodes.m
    ├── test_disk_basis_phi.m
    ├── test_disk_basis_psi.m
    ├── test_disk_basis_build.m
    ├── test_matrix_A.m
    ├── test_matrix_A1.m
    ├── test_matrix_B.m
    ├── test_matrix_C.m
    ├── test_matrix_C1.m
    ├── test_disk_matrices.m
    └── test_disk_laplace_eig.m
```

Each file has a single responsibility. Helpers under `basis/helpers/` can be changed without breaking the public `disk_basis_build.m` / `disk_matrices.m` APIs. Tests map 1-to-1 onto source files.

---

## Conventions

* **Shifted Legendre on [0,1]** (paper §3.2):
  - L_0(x) = 1
  - L_1(x) = 2x − 1
  - L_{j+1}(x) = ((2j+1)(2x−1) L_j(x) − j L_{j-1}(x)) / (j+1)
  - Orthogonality: ∫_0^1 L_m L_n dx = δ_{mn} / (2n+1)
* **Basis naming** matches paper §3.2:
  - φ_j(r) = L_j(r) − L_{j+1}(r), j = 0..N−1 — used for k = 0 angular mode
  - ψ_j(r) = L_j(r) − L_{j+2}(r), j = 0..N−2 — used for k ≥ 1 angular modes
  - Li-Wang `amd.m` names these `psi1` and `psi` respectively; cross-reference when needed.
* **MATLAB indexing**: 1-based. Formulas use paper's 0-based j, so in code j = i - 1 where i is the MATLAB row index.
* **Every function file starts with a header comment** stating purpose, inputs, outputs, and the paper/amd.m reference location. Keep it to ≤ 15 lines.

### MATLAB execution (bash driver pattern)

All MATLAB invocations in this plan use `-batch` from bash. Treat the following as the canonical form — do not open a MATLAB GUI or call `runtests` interactively:

```bash
"D:/MATLAB/R2025a/bin/matlab.exe" -batch "<matlab-code>"
```

**Conventions for `<matlab-code>`:**

1. Always `addpath(genpath('disk_u0_anchor'))` first so helpers, basis, matrix, and test files are all discoverable from the worktree root.
2. For a single test file, use `results = runtests('test_<name>'); assertSuccess(results);`. `assertSuccess` throws if any assertion failed, which makes MATLAB exit with a non-zero code and surfaces the failure to bash's `&&` chain.
3. For the full suite, use `results = runtests('disk_u0_anchor/tests'); assertSuccess(results);`.
4. For demos, call the demo function directly (e.g., `phase1_laplace_eig_demo;`). The demo is responsible for `error()`-ing on mismatch.
5. No `exit` is needed — `-batch` exits automatically when the code block finishes, and a runtime error (including `assertSuccess` failing) propagates as a non-zero exit code.

**Startup cost:** each `matlab -batch` invocation takes ~20–30s to launch. When running several related tests, batch them in a single `-batch` call rather than one-per-file.

**Quoting on Windows bash:** always wrap the matlab path in double quotes (`"D:/MATLAB/..."`) and use forward slashes in the path. The code inside `-batch "..."` uses single quotes for strings (`addpath('...')`).

Canonical snippet for copy-paste into task steps:

```bash
"D:/MATLAB/R2025a/bin/matlab.exe" -batch "addpath(genpath('disk_u0_anchor')); addpath(genpath('research_u0_multisolve/liwang_reference')); results = runtests('test_NAME'); assertSuccess(results);"
```

**Translation rule (read before executing any later task).** The test-run steps in Tasks 3–16 are written in the shorthand

```matlab
>> runtests('test_X')
```

for readability. The executor must translate each such line into the canonical bash form above (substituting `test_X` for `test_NAME`) and run it from the worktree root. Do **not** interpret the shorthand literally as a command-window session. The very first `addpath(genpath('disk_u0_anchor'))` / `cd` snippet at the start of Task 3 is similarly shorthand — the bash form is self-contained and includes both `addpath` calls, so no prior setup is needed and nothing persists between invocations.

For steps that run a **demo** (Task 15 P1 demo, Task 16 Li-Wang cross-check), the executor uses the same bash wrapper with the demo function invocation in place of `runtests`:

```bash
"D:/MATLAB/R2025a/bin/matlab.exe" -batch "addpath(genpath('disk_u0_anchor')); addpath(genpath('research_u0_multisolve/liwang_reference')); phase1_laplace_eig_demo;"
```

---

## Task 1: Stage Li-Wang reference code and module skeleton

**Files:**
- Create: `research_u0_multisolve/liwang_reference/` (copies of 7 Li-Wang files + README)
- Create: `disk_u0_anchor/` skeleton with empty subdirectories and a `README.md`

- [ ] **Step 1.1: Copy Li-Wang files**

Run from the worktree root (bash):
```bash
mkdir -p research_u0_multisolve/liwang_reference
cp C:/Users/msi/Desktop/scodex/liwang/*.m research_u0_multisolve/liwang_reference/
```

- [ ] **Step 1.2: Create the Li-Wang reference README**

Create `research_u0_multisolve/liwang_reference/README.md`:

```markdown
# Li-Wang 2013 reference code

Verbatim copy of the MATLAB source accompanying

> Z.-x. Li, Z.-q. Wang, *Pseudospectral methods for computing the
> multiple solutions of the Lane-Emden equation*, JCP 255 (2013) 407–421.

**Do not edit these files.** They are preserved exactly as received so
that our disk solver can be cross-checked against the original
implementation, and so the Phase 3 bifurcation baseline can invoke them
through thin wrappers without touching internals.

Files:
- `r_jacobi.m`, `gauss.m` — Gauss-Legendre quadrature generators
- `amd.m`                  — Lane-Emden on the DISK, p=3 (n=10, m=12)
- `amd_gj.m`, `amd_gj2.m`  — higher-resolution disk variants
- `amd_gjf.m`              — Lane-Emden on the SQUARE (not used here)
- `ht.m`                   — polar plot helper
```

- [ ] **Step 1.3: Create the disk module skeleton**

```bash
mkdir -p disk_u0_anchor/basis/helpers
mkdir -p disk_u0_anchor/laplacian
mkdir -p disk_u0_anchor/demos
mkdir -p disk_u0_anchor/tests
```

Create `disk_u0_anchor/README.md`:

```markdown
# disk_u0_anchor

Disk-domain implementation of the u0-anchor homotopy method for
Monge-Ampère. Independent of the existing square-domain solver.

Phases:
- Phase 1 (this plan): Fourier-Legendre basis + Laplacian eigenvalues,
  validated against Li-Wang 2013.
- Phase 2: Monge-Ampère operator + u0-anchor homotopy (separate plan).
- Phase 3: Li-Wang bifurcation baseline comparison (separate plan).

Layout:
- `basis/`     — public `disk_basis_build`, `disk_matrices`, plus helpers
- `laplacian/` — Phase 1 driver
- `demos/`     — runnable Phase 1 script
- `tests/`     — MATLAB function-based tests; `runtests('tests')` runs them all
```

- [ ] **Step 1.4: Commit**

```bash
git add research_u0_multisolve/liwang_reference disk_u0_anchor
git commit -m "feat(disk): stage Li-Wang reference and scaffold disk_u0_anchor"
```

---

## Task 2: Test runner

**Files:**
- Create: `disk_u0_anchor/tests/run_all_tests.m`

- [ ] **Step 2.1: Write the runner**

```matlab
function results = run_all_tests()
% RUN_ALL_TESTS Execute every MATLAB function test under disk_u0_anchor/tests.
%   results = RUN_ALL_TESTS() calls matlab.unittest.TestRunner on all
%   test_*.m files in this directory. Returns the TestResult array.
%
%   Usage (from MATLAB):
%       >> cd <worktree>/disk_u0_anchor/tests
%       >> run_all_tests
    here  = fileparts(mfilename('fullpath'));
    suite = matlab.unittest.TestSuite.fromFolder(here);
    runner = matlab.unittest.TestRunner.withTextOutput('OutputDetail', 3);
    results = runner.run(suite);
    disp(table(results));
end
```

- [ ] **Step 2.2: Commit**

```bash
git add disk_u0_anchor/tests/run_all_tests.m
git commit -m "test(disk): add top-level MATLAB test runner"
```

---

## Task 3: Gauss-Legendre quadrature on [0,1]

**Files:**
- Create: `disk_u0_anchor/basis/helpers/gauss_legendre_01.m`
- Test: `disk_u0_anchor/tests/test_gauss_legendre_01.m`

- [ ] **Step 3.1: Write the failing test**

Create `disk_u0_anchor/tests/test_gauss_legendre_01.m`:

```matlab
function tests = test_gauss_legendre_01
    tests = functiontests(localfunctions);
end

function test_num_nodes_and_weights(tc)
    N = 10;
    [x, w] = gauss_legendre_01(N);
    verifyEqual(tc, numel(x), N);
    verifyEqual(tc, numel(w), N);
    verifyEqual(tc, size(x), [N 1]);
end

function test_nodes_in_open_interval(tc)
    [x, ~] = gauss_legendre_01(12);
    verifyTrue(tc, all(x > 0) && all(x < 1));
end

function test_nodes_strictly_increasing(tc)
    [x, ~] = gauss_legendre_01(12);
    verifyTrue(tc, all(diff(x) > 0));
end

function test_weights_sum_to_one(tc)
    [~, w] = gauss_legendre_01(16);
    verifyEqual(tc, sum(w), 1.0, 'AbsTol', 1e-14);
end

function test_integrates_monomials_exactly(tc)
    % N-point Gauss-Legendre is exact for polynomials up to degree 2N-1.
    N = 8;
    [x, w] = gauss_legendre_01(N);
    for k = 0:2*N-1
        I_exact = 1/(k+1);
        I_quad  = sum(w .* x.^k);
        verifyEqual(tc, I_quad, I_exact, 'AbsTol', 1e-12, ...
            sprintf('monomial x^%d', k));
    end
end
```

- [ ] **Step 3.2: Run test to verify failure**

From MATLAB:

```matlab
>> addpath(genpath('disk_u0_anchor'));
>> addpath(genpath('research_u0_multisolve/liwang_reference'));
>> cd disk_u0_anchor/tests
>> runtests('test_gauss_legendre_01')
```

Expected: FAIL with `Undefined function 'gauss_legendre_01'`.

- [ ] **Step 3.3: Implement**

Create `disk_u0_anchor/basis/helpers/gauss_legendre_01.m`:

```matlab
function [x, w] = gauss_legendre_01(N)
%GAUSS_LEGENDRE_01 N-point Gauss-Legendre quadrature shifted to [0,1].
%   [x, w] = GAUSS_LEGENDRE_01(N) returns column vectors of N nodes x
%   in (0,1) and N weights w such that
%
%       int_0^1 f(t) dt  ≈  sum(w .* f(x))
%
%   is exact for polynomials of degree ≤ 2N-1.
%
%   Internally delegates to Li-Wang's r_jacobi + gauss routines and then
%   maps [-1,1] → [0,1] via the affine change of variable t = (ξ+1)/2.
%
%   See also:  research_u0_multisolve/liwang_reference/{r_jacobi,gauss}.m
    if N < 1 || N ~= round(N)
        error('gauss_legendre_01:badN', 'N must be a positive integer.');
    end
    ab = r_jacobi(N, 0, 0);      % Legendre recurrence on [-1,1]
    xw = gauss(N, ab);
    xi = xw(:, 1);
    wi = xw(:, 2);
    x = 0.5 * (xi + 1);          % shift nodes to [0,1]
    w = 0.5 * wi;                % jacobian of the 1/2 stretch
end
```

- [ ] **Step 3.4: Run test to verify pass**

```matlab
>> runtests('test_gauss_legendre_01')
```

Expected: 5/5 PASS.

- [ ] **Step 3.5: Commit**

```bash
git add disk_u0_anchor/basis/helpers/gauss_legendre_01.m disk_u0_anchor/tests/test_gauss_legendre_01.m
git commit -m "feat(disk): gauss_legendre_01 quadrature on [0,1]"
```

---

## Task 4: Shifted Legendre polynomial tableau

**Files:**
- Create: `disk_u0_anchor/basis/helpers/legendre_at_nodes.m`
- Test: `disk_u0_anchor/tests/test_legendre_at_nodes.m`

- [ ] **Step 4.1: Write the failing test**

Create `disk_u0_anchor/tests/test_legendre_at_nodes.m`:

```matlab
function tests = test_legendre_at_nodes
    tests = functiontests(localfunctions);
end

function test_output_shape(tc)
    nmax = 6;
    x = [0.0; 0.25; 0.5; 0.75; 1.0];
    L = legendre_at_nodes(nmax, x);
    verifyEqual(tc, size(L), [nmax+1, numel(x)]);
end

function test_L0_is_ones(tc)
    x = linspace(0, 1, 11)';
    L = legendre_at_nodes(5, x);
    verifyEqual(tc, L(1, :), ones(1, numel(x)), 'AbsTol', 0);
end

function test_L1_is_2x_minus_1(tc)
    x = linspace(0, 1, 11)';
    L = legendre_at_nodes(5, x);
    verifyEqual(tc, L(2, :), (2*x - 1).', 'AbsTol', 1e-14);
end

function test_L_at_one_is_one(tc)
    nmax = 10;
    L = legendre_at_nodes(nmax, 1);
    verifyEqual(tc, L(:), ones(nmax+1, 1), 'AbsTol', 1e-14);
end

function test_L_at_zero_alternates(tc)
    % On [0,1], L_j(0) = (-1)^j (from standard shift).
    nmax = 8;
    L = legendre_at_nodes(nmax, 0);
    expected = ((-1).^(0:nmax)).';
    verifyEqual(tc, L(:), expected, 'AbsTol', 1e-14);
end

function test_orthogonality(tc)
    % int_0^1 L_m L_n dx = delta_{mn} / (2n+1)
    N = 12;
    nmax = 8;
    [x, w] = gauss_legendre_01(N);
    L = legendre_at_nodes(nmax, x);
    G = L * diag(w) * L.';              % (nmax+1) x (nmax+1)
    expected = diag(1 ./ (2*(0:nmax)+1));
    verifyEqual(tc, G, expected, 'AbsTol', 1e-12);
end
```

- [ ] **Step 4.2: Run test to verify failure**

```matlab
>> runtests('test_legendre_at_nodes')
```

Expected: FAIL (undefined function).

- [ ] **Step 4.3: Implement**

Create `disk_u0_anchor/basis/helpers/legendre_at_nodes.m`:

```matlab
function L = legendre_at_nodes(nmax, x)
%LEGENDRE_AT_NODES Shifted Legendre polynomials on [0,1] at given nodes.
%   L = LEGENDRE_AT_NODES(nmax, x) returns an (nmax+1) x numel(x) matrix
%   whose (j+1)-th row is L_j(x(:)), where
%
%       L_0(x)  = 1
%       L_1(x)  = 2x - 1
%       L_{j+1} = ((2j+1)(2x-1) L_j - j L_{j-1}) / (j+1)
%
%   These are Li-Wang / paper §3.2 "shifted Legendre". Orthogonal on
%   [0,1] with weight 1 and norm 1/(2n+1).
    if nmax < 0 || nmax ~= round(nmax)
        error('legendre_at_nodes:badNmax', 'nmax must be a non-negative integer.');
    end
    xr = x(:).';                         % row vector
    L  = zeros(nmax+1, numel(xr));
    L(1, :) = 1;
    if nmax >= 1
        L(2, :) = 2*xr - 1;
    end
    for j = 1:nmax-1
        L(j+2, :) = ((2*j+1) * (2*xr-1) .* L(j+1, :) - j * L(j, :)) / (j+1);
    end
end
```

- [ ] **Step 4.4: Run test to verify pass**

```matlab
>> runtests('test_legendre_at_nodes')
```

Expected: 6/6 PASS.

- [ ] **Step 4.5: Commit**

```bash
git add disk_u0_anchor/basis/helpers/legendre_at_nodes.m disk_u0_anchor/tests/test_legendre_at_nodes.m
git commit -m "feat(disk): shifted Legendre tableau on [0,1]"
```

---

## Task 5: Radial basis φ_j  (k = 0 mode)

**Files:**
- Create: `disk_u0_anchor/basis/helpers/disk_basis_phi.m`
- Test: `disk_u0_anchor/tests/test_disk_basis_phi.m`

- [ ] **Step 5.1: Write the failing test**

Create `disk_u0_anchor/tests/test_disk_basis_phi.m`:

```matlab
function tests = test_disk_basis_phi
    tests = functiontests(localfunctions);
end

function test_output_shape(tc)
    N = 10;
    x = linspace(0, 1, 5)';
    Phi = disk_basis_phi(N, x);
    verifyEqual(tc, size(Phi), [N, numel(x)]);
end

function test_vanishes_at_one(tc)
    N = 8;
    Phi = disk_basis_phi(N, 1);
    verifyEqual(tc, Phi(:), zeros(N,1), 'AbsTol', 1e-14);
end

function test_matches_manual_L_difference(tc)
    % phi_j = L_j - L_{j+1} by definition
    N = 5;
    x = (0.1:0.2:0.9)';
    L = legendre_at_nodes(N, x);        % (N+1) x numel(x)
    expected = L(1:N, :) - L(2:N+1, :); % rows j=0..N-1  minus  j+1=1..N
    Phi = disk_basis_phi(N, x);
    verifyEqual(tc, Phi, expected, 'AbsTol', 1e-14);
end
```

- [ ] **Step 5.2: Run test to verify failure**

```matlab
>> runtests('test_disk_basis_phi')
```

Expected: FAIL (undefined function).

- [ ] **Step 5.3: Implement**

Create `disk_u0_anchor/basis/helpers/disk_basis_phi.m`:

```matlab
function Phi = disk_basis_phi(N, x)
%DISK_BASIS_PHI Radial basis for k = 0 angular mode.
%   Phi = DISK_BASIS_PHI(N, x) returns an N x numel(x) matrix whose
%   j-th row (1-based, so physical index jp = j - 1) evaluates
%
%       phi_{jp}(x) = L_{jp}(x) - L_{jp+1}(x)
%
%   at the column nodes x. These span the k = 0 (purely radial) angular
%   mode of the Fourier-Legendre disk basis (Li-Wang 2013 paper §3.2).
%   Each phi_{jp} vanishes at x = 1 (Dirichlet on the disk boundary).
%
%   Li-Wang MATLAB code calls this `psi1`.
    L = legendre_at_nodes(N, x);         % (N+1) x numel(x)
    Phi = L(1:N, :) - L(2:N+1, :);
end
```

- [ ] **Step 5.4: Run test to verify pass**

```matlab
>> runtests('test_disk_basis_phi')
```

Expected: 3/3 PASS.

- [ ] **Step 5.5: Commit**

```bash
git add disk_u0_anchor/basis/helpers/disk_basis_phi.m disk_u0_anchor/tests/test_disk_basis_phi.m
git commit -m "feat(disk): radial basis phi_j for k=0 mode"
```

---

## Task 6: Radial basis ψ_j  (k ≥ 1 modes)

**Files:**
- Create: `disk_u0_anchor/basis/helpers/disk_basis_psi.m`
- Test: `disk_u0_anchor/tests/test_disk_basis_psi.m`

- [ ] **Step 6.1: Write the failing test**

Create `disk_u0_anchor/tests/test_disk_basis_psi.m`:

```matlab
function tests = test_disk_basis_psi
    tests = functiontests(localfunctions);
end

function test_output_shape(tc)
    N = 10;
    x = linspace(0, 1, 5)';
    Psi = disk_basis_psi(N, x);
    verifyEqual(tc, size(Psi), [N-1, numel(x)]);
end

function test_vanishes_at_zero(tc)
    N = 8;
    Psi = disk_basis_psi(N, 0);
    verifyEqual(tc, Psi(:), zeros(N-1, 1), 'AbsTol', 1e-14);
end

function test_vanishes_at_one(tc)
    N = 8;
    Psi = disk_basis_psi(N, 1);
    verifyEqual(tc, Psi(:), zeros(N-1, 1), 'AbsTol', 1e-14);
end

function test_matches_manual_L_difference(tc)
    N = 6;
    x = (0.1:0.2:0.9)';
    L = legendre_at_nodes(N, x);
    expected = L(1:N-1, :) - L(3:N+1, :);   % L_j − L_{j+2}, j=0..N-2
    Psi = disk_basis_psi(N, x);
    verifyEqual(tc, Psi, expected, 'AbsTol', 1e-14);
end
```

- [ ] **Step 6.2: Run test to verify failure**

```matlab
>> runtests('test_disk_basis_psi')
```

Expected: FAIL (undefined function).

- [ ] **Step 6.3: Implement**

Create `disk_u0_anchor/basis/helpers/disk_basis_psi.m`:

```matlab
function Psi = disk_basis_psi(N, x)
%DISK_BASIS_PSI Radial basis for k >= 1 angular modes.
%   Psi = DISK_BASIS_PSI(N, x) returns an (N-1) x numel(x) matrix whose
%   j-th row (1-based, physical index jp = j - 1) evaluates
%
%       psi_{jp}(x) = L_{jp}(x) - L_{jp+2}(x)
%
%   at the column nodes x. Used with sin(k theta) / cos(k theta) for
%   k >= 1. Vanishes at both x = 0 (implicit pole condition) and x = 1
%   (Dirichlet on disk boundary). Paper §3.2.
%
%   Li-Wang MATLAB code calls this `psi`.
    L = legendre_at_nodes(N, x);         % (N+1) x numel(x)
    Psi = L(1:N-1, :) - L(3:N+1, :);
end
```

- [ ] **Step 6.4: Run test to verify pass**

```matlab
>> runtests('test_disk_basis_psi')
```

Expected: 4/4 PASS.

- [ ] **Step 6.5: Commit**

```bash
git add disk_u0_anchor/basis/helpers/disk_basis_psi.m disk_u0_anchor/tests/test_disk_basis_psi.m
git commit -m "feat(disk): radial basis psi_j for k>=1 modes"
```

---

## Task 7: Top-level basis struct builder

**Files:**
- Create: `disk_u0_anchor/basis/disk_basis_build.m`
- Test: `disk_u0_anchor/tests/test_disk_basis_build.m`

- [ ] **Step 7.1: Write the failing test**

Create `disk_u0_anchor/tests/test_disk_basis_build.m`:

```matlab
function tests = test_disk_basis_build
    tests = functiontests(localfunctions);
end

function test_fields_present(tc)
    B = disk_basis_build(10, 5);
    expected = {'N','M','r_nodes','r_weights','theta_nodes','theta_weight', ...
                'legendre_at_r','phi_at_r','psi_at_r'};
    for k = 1:numel(expected)
        verifyTrue(tc, isfield(B, expected{k}), ...
            sprintf('missing field: %s', expected{k}));
    end
end

function test_dimensions(tc)
    N = 12; M = 7;
    B = disk_basis_build(N, M);
    verifyEqual(tc, numel(B.r_nodes),      N+1);
    verifyEqual(tc, numel(B.r_weights),    N+1);
    verifyEqual(tc, numel(B.theta_nodes),  4*M+1);
    verifyEqual(tc, size(B.legendre_at_r), [N+1, N+1]);
    verifyEqual(tc, size(B.phi_at_r),      [N,   N+1]);
    verifyEqual(tc, size(B.psi_at_r),      [N-1, N+1]);
end

function test_theta_nodes_cover_circle(tc)
    B = disk_basis_build(4, 3);
    % theta_k = 2*pi*k / (4M+1), k = 0..4M
    M = 3;
    expected = (2*pi/(4*M+1)) * (0:4*M).';
    verifyEqual(tc, B.theta_nodes(:), expected, 'AbsTol', 1e-14);
    verifyEqual(tc, B.theta_weight, 2*pi/(4*M+1), 'AbsTol', 1e-14);
end

function test_boundary_values_vanish(tc)
    B = disk_basis_build(8, 4);
    % phi(r=1) should be 0; r=1 is not a node in general, but the
    % LAST Legendre node is the closest-to-1. Just check the boundary
    % algebraically by re-evaluating at 1.
    phi_at_one = disk_basis_phi(B.N, 1);
    psi_at_one = disk_basis_psi(B.N, 1);
    verifyEqual(tc, phi_at_one(:), zeros(B.N,  1), 'AbsTol', 1e-14);
    verifyEqual(tc, psi_at_one(:), zeros(B.N-1,1), 'AbsTol', 1e-14);
end
```

- [ ] **Step 7.2: Run test to verify failure**

```matlab
>> runtests('test_disk_basis_build')
```

Expected: FAIL (undefined function).

- [ ] **Step 7.3: Implement**

Create `disk_u0_anchor/basis/disk_basis_build.m`:

```matlab
function B = disk_basis_build(N, M)
%DISK_BASIS_BUILD Assemble the Fourier-Legendre disk basis struct.
%   B = DISK_BASIS_BUILD(N, M) constructs all quadrature nodes, Legendre
%   tables, and radial basis evaluations needed downstream by
%   disk_matrices and the Phase 1 eigenvalue driver.
%
%   Inputs:
%       N — radial truncation (per Li-Wang, paper §3.2)
%       M — angular half-truncation; total angular basis size = 2M+1
%
%   Output struct fields:
%       B.N, B.M
%       B.r_nodes(1:N+1), B.r_weights(1:N+1)        — GL on [0,1]
%       B.theta_nodes(1:4M+1), B.theta_weight       — equispaced, 4M+1 nodes
%       B.legendre_at_r (N+1 x N+1)                 — L_j(r_q)
%       B.phi_at_r      (N   x N+1)                 — phi_j(r_q), k=0
%       B.psi_at_r      (N-1 x N+1)                 — psi_j(r_q), k>=1
%
%   Reference: Li-Wang 2013 §3.2; amd.m lines 5–45 (with radial nodes
%   shifted to [0,1] per amd_gjf.m convention).
    if N < 3
        error('disk_basis_build:N', 'N must be >= 3.');
    end
    if M < 1
        error('disk_basis_build:M', 'M must be >= 1.');
    end
    [B.r_nodes, B.r_weights] = gauss_legendre_01(N+1);
    B.N = N;
    B.M = M;
    B.theta_nodes   = (2*pi/(4*M+1)) * (0:4*M).';
    B.theta_weight  = 2*pi/(4*M+1);
    B.legendre_at_r = legendre_at_nodes(N,   B.r_nodes);
    B.phi_at_r      = disk_basis_phi   (N,   B.r_nodes);
    B.psi_at_r      = disk_basis_psi   (N,   B.r_nodes);
end
```

- [ ] **Step 7.4: Run test to verify pass**

```matlab
>> runtests('test_disk_basis_build')
```

Expected: 4/4 PASS.

- [ ] **Step 7.5: Commit**

```bash
git add disk_u0_anchor/basis/disk_basis_build.m disk_u0_anchor/tests/test_disk_basis_build.m
git commit -m "feat(disk): disk_basis_build top-level struct"
```

---

## Task 8: Matrix A  (tridiagonal, for ψ)

Li-Wang `amd.m` lines 47–54 — paper eq (3.4). This is `(N-1)×(N-1)`.

**Files:**
- Create: `disk_u0_anchor/basis/helpers/matrix_A.m`
- Test: `disk_u0_anchor/tests/test_matrix_A.m`

- [ ] **Step 8.1: Write the failing test**

Create `disk_u0_anchor/tests/test_matrix_A.m`:

```matlab
function tests = test_matrix_A
    tests = functiontests(localfunctions);
end

function test_shape_and_sparsity(tc)
    N = 12;
    A = matrix_A(N);
    verifyEqual(tc, size(A), [N-1, N-1]);
    verifyTrue(tc, issparse(A));
    % Tridiagonal
    B = full(A);
    verifyTrue(tc, all(all(abs(B - tril(triu(B,-1),1)) < 1e-14)));
end

function test_symmetric(tc)
    A = full(matrix_A(8));
    verifyEqual(tc, A, A.', 'AbsTol', 1e-14);
end

function test_diagonal_formula(tc)
    N = 10;
    A = full(matrix_A(N));
    for i = 1:N-1
        verifyEqual(tc, A(i,i), 4*(i-1)+6, 'AbsTol', 1e-14);
    end
end

function test_superdiagonal_formula(tc)
    N = 10;
    A = full(matrix_A(N));
    for i = 1:N-2
        verifyEqual(tc, A(i,i+1), 2*(i-1)+4, 'AbsTol', 1e-14);
    end
end

function test_matches_liwang_amd(tc)
    % Replicate the exact construction of `A` in amd.m lines 47-54.
    n = 10;
    A_ref = zeros(n-1);
    for i = 1:n-1
        A_ref(i,i) = 4*(i-1) + 6;
        if i < n-1
            A_ref(i,i+1) = 2*(i-1) + 4;
            A_ref(i+1,i) = A_ref(i,i+1);
        end
    end
    A = full(matrix_A(n));
    verifyEqual(tc, A, A_ref, 'AbsTol', 1e-14);
end
```

- [ ] **Step 8.2: Run test to verify failure**

```matlab
>> runtests('test_matrix_A')
```

Expected: FAIL (undefined function).

- [ ] **Step 8.3: Implement**

Create `disk_u0_anchor/basis/helpers/matrix_A.m`:

```matlab
function A = matrix_A(N)
%MATRIX_A Li-Wang 2013 paper eq (3.4) radial matrix for psi basis.
%   A = MATRIX_A(N) returns a sparse symmetric tridiagonal (N-1)x(N-1)
%   matrix with
%       diag(j,j)    = 4j + 6      (j = 0..N-2)
%       super(j,j+1) = 2j + 4      (j = 0..N-3)
%   Paper §3.2, eq (3.4); Li-Wang amd.m lines 47–54.
    n = N - 1;
    j = (0:n-1).';
    d_main  = 4*j + 6;
    d_super = 2*j(1:end-1) + 4;
    A = spdiags([[d_super; 0], d_main, [0; d_super]], -1:1, n, n);
end
```

- [ ] **Step 8.4: Run test to verify pass**

```matlab
>> runtests('test_matrix_A')
```

Expected: 5/5 PASS.

- [ ] **Step 8.5: Commit**

```bash
git add disk_u0_anchor/basis/helpers/matrix_A.m disk_u0_anchor/tests/test_matrix_A.m
git commit -m "feat(disk): matrix A (paper eq 3.4)"
```

---

## Task 9: Matrix A1  (diagonal, for φ, k = 0 mode)

Li-Wang `amd.m` lines 26–29. This is `N×N`.

**Files:**
- Create: `disk_u0_anchor/basis/helpers/matrix_A1.m`
- Test: `disk_u0_anchor/tests/test_matrix_A1.m`

- [ ] **Step 9.1: Write the failing test**

Create `disk_u0_anchor/tests/test_matrix_A1.m`:

```matlab
function tests = test_matrix_A1
    tests = functiontests(localfunctions);
end

function test_shape(tc)
    N = 10;
    A1 = matrix_A1(N);
    verifyEqual(tc, size(A1), [N, N]);
    verifyTrue(tc, issparse(A1));
end

function test_is_diagonal(tc)
    A1 = matrix_A1(8);
    verifyEqual(tc, nnz(A1 - diag(diag(A1))), 0);
end

function test_diagonal_formula(tc)
    N = 10;
    A1 = full(matrix_A1(N));
    for i = 1:N
        verifyEqual(tc, A1(i,i), 2*(i-1)+2, 'AbsTol', 1e-14);
    end
end

function test_matches_liwang_amd(tc)
    % amd.m A1 is (n-1)x(n-1) because there it uses n-1 phi functions.
    % Our convention: phi_j uses N functions (j = 0..N-1), so our A1 is
    % N x N. Numerical values on the diagonal are 2j+2 either way.
    n = 10;
    A1_ref = diag(2*(1:n-1) - 2 + 2);    % reproduces Li-Wang diagonal
    A1 = full(matrix_A1(n-1));
    verifyEqual(tc, A1, A1_ref, 'AbsTol', 1e-14);
end
```

- [ ] **Step 9.2: Run test to verify failure**

```matlab
>> runtests('test_matrix_A1')
```

Expected: FAIL (undefined function).

- [ ] **Step 9.3: Implement**

Create `disk_u0_anchor/basis/helpers/matrix_A1.m`:

```matlab
function A1 = matrix_A1(N)
%MATRIX_A1 Li-Wang radial matrix for phi basis, k = 0 angular mode.
%   A1 = MATRIX_A1(N) returns a sparse diagonal NxN matrix with
%       diag(j,j) = 2j + 2,     j = 0..N-1
%   Li-Wang amd.m lines 26–29.
    d = 2*(0:N-1).' + 2;
    A1 = spdiags(d, 0, N, N);
end
```

- [ ] **Step 9.4: Run test to verify pass**

```matlab
>> runtests('test_matrix_A1')
```

Expected: 4/4 PASS.

- [ ] **Step 9.5: Commit**

```bash
git add disk_u0_anchor/basis/helpers/matrix_A1.m disk_u0_anchor/tests/test_matrix_A1.m
git commit -m "feat(disk): matrix A1 (k=0 radial, diagonal)"
```

---

## Task 10: Matrix B  (tridiagonal, for ψ, angular coefficient)

Li-Wang `amd.m` lines 55–61 — paper eq (3.5). `(N-1)×(N-1)`.

**Files:**
- Create: `disk_u0_anchor/basis/helpers/matrix_B.m`
- Test: `disk_u0_anchor/tests/test_matrix_B.m`

- [ ] **Step 10.1: Write the failing test**

Create `disk_u0_anchor/tests/test_matrix_B.m`:

```matlab
function tests = test_matrix_B
    tests = functiontests(localfunctions);
end

function test_shape(tc)
    N = 10;
    B = matrix_B(N);
    verifyEqual(tc, size(B), [N-1, N-1]);
    verifyTrue(tc, issparse(B));
end

function test_symmetric_tridiagonal(tc)
    B = full(matrix_B(8));
    verifyEqual(tc, B, B.', 'AbsTol', 1e-14);
    verifyTrue(tc, all(all(abs(B - tril(triu(B,-1),1)) < 1e-14)));
end

function test_matches_liwang_amd(tc)
    n = 10;
    B_ref = zeros(n-1);
    for i = 1:n-1
        B_ref(i,i) = 2*(2*(i-1)+3) / (i*(i+1));
        if i < n-1
            B_ref(i,i+1) = -2/(i+1);
            B_ref(i+1,i) = B_ref(i,i+1);
        end
    end
    B = full(matrix_B(n));
    verifyEqual(tc, B, B_ref, 'AbsTol', 1e-14);
end
```

- [ ] **Step 10.2: Run test to verify failure**

```matlab
>> runtests('test_matrix_B')
```

Expected: FAIL.

- [ ] **Step 10.3: Implement**

Create `disk_u0_anchor/basis/helpers/matrix_B.m`:

```matlab
function B = matrix_B(N)
%MATRIX_B Li-Wang 2013 paper eq (3.5) radial matrix for psi basis.
%   B = MATRIX_B(N) returns a sparse symmetric tridiagonal (N-1)x(N-1)
%   matrix with
%       diag(j,j)    = 2(2j+3) / ((j+1)(j+2))   (paper row index j=0..N-2,
%                       matlab row i = j+1)
%       super(j,j+1) = -2 / (j+2)
%   Li-Wang amd.m lines 55–61.
    n = N - 1;
    j = (0:n-1).';
    d_main  = 2*(2*j + 3) ./ ((j+1) .* (j+2));
    d_super = -2 ./ (j(1:end-1) + 2);
    B = spdiags([[d_super; 0], d_main, [0; d_super]], -1:1, n, n);
end
```

- [ ] **Step 10.4: Run test to verify pass**

```matlab
>> runtests('test_matrix_B')
```

Expected: 3/3 PASS.

- [ ] **Step 10.5: Commit**

```bash
git add disk_u0_anchor/basis/helpers/matrix_B.m disk_u0_anchor/tests/test_matrix_B.m
git commit -m "feat(disk): matrix B (paper eq 3.5)"
```

---

## Task 11: Matrix C  (seven-diagonal, for ψ, mass)

Li-Wang `amd.m` lines 62–76 — paper eq (3.6). `(N-1)×(N-1)`.

**Files:**
- Create: `disk_u0_anchor/basis/helpers/matrix_C.m`
- Test: `disk_u0_anchor/tests/test_matrix_C.m`

- [ ] **Step 11.1: Write the failing test**

Create `disk_u0_anchor/tests/test_matrix_C.m`:

```matlab
function tests = test_matrix_C
    tests = functiontests(localfunctions);
end

function test_shape(tc)
    N = 10;
    C = matrix_C(N);
    verifyEqual(tc, size(C), [N-1, N-1]);
    verifyTrue(tc, issparse(C));
end

function test_symmetric(tc)
    C = full(matrix_C(10));
    verifyEqual(tc, C, C.', 'AbsTol', 1e-14);
end

function test_matches_liwang_amd(tc)
    n = 10;
    C_ref = zeros(n-1);
    for i = 1:n-1
        C_ref(i,i) = 2/(2*(i-1)+1) + 2/(2*(i-1)+5);
        if i < n-1
            C_ref(i,i+1) = 2/((2*(i-1)+1)*(2*(i-1)+5)) ...
                         + 2*(i+2)/((2*(i-1)+5)*(2*(i-1)+7));
            C_ref(i+1,i) = C_ref(i,i+1);
        end
        if i < n-2
            C_ref(i,i+2) = -2/(2*(i-1)+5);
            C_ref(i+2,i) = C_ref(i,i+2);
        end
        if i < n-3
            C_ref(i,i+3) = -2*(i+2) / ((2*(i-1)+5)*(2*(i-1)+7));
            C_ref(i+3,i) = C_ref(i,i+3);
        end
    end
    C = full(matrix_C(n));
    verifyEqual(tc, C, C_ref, 'AbsTol', 1e-14);
end
```

- [ ] **Step 11.2: Run test to verify failure**

```matlab
>> runtests('test_matrix_C')
```

Expected: FAIL.

- [ ] **Step 11.3: Implement**

Create `disk_u0_anchor/basis/helpers/matrix_C.m`:

```matlab
function C = matrix_C(N)
%MATRIX_C Li-Wang 2013 paper eq (3.6) radial matrix for psi basis.
%   C = MATRIX_C(N) returns a sparse symmetric seven-diagonal
%   (N-1)x(N-1) matrix matching the construction in amd.m lines 62–76.
%
%   Entries (matlab row i, paper index j = i-1):
%       diag  : 2/(2j+1) + 2/(2j+5)
%       off+1 : 2/((2j+1)(2j+5)) + 2(j+3)/((2j+5)(2j+7))
%       off+2 : -2/(2j+5)
%       off+3 : -2(j+3) / ((2j+5)(2j+7))
%   (all symmetric)
    n = N - 1;
    C = sparse(n, n);
    for i = 1:n
        j = i - 1;
        C(i, i) = 2/(2*j + 1) + 2/(2*j + 5);
        if i < n
            C(i, i+1) = 2/((2*j+1)*(2*j+5)) + 2*(j+3)/((2*j+5)*(2*j+7));
            C(i+1, i) = C(i, i+1);
        end
        if i < n - 1
            C(i, i+2) = -2/(2*j + 5);
            C(i+2, i) = C(i, i+2);
        end
        if i < n - 2
            C(i, i+3) = -2*(j+3) / ((2*j+5)*(2*j+7));
            C(i+3, i) = C(i, i+3);
        end
    end
end
```

- [ ] **Step 11.4: Run test to verify pass**

```matlab
>> runtests('test_matrix_C')
```

Expected: 3/3 PASS.

- [ ] **Step 11.5: Commit**

```bash
git add disk_u0_anchor/basis/helpers/matrix_C.m disk_u0_anchor/tests/test_matrix_C.m
git commit -m "feat(disk): matrix C (paper eq 3.6)"
```

---

## Task 12: Matrix C1  (for φ, k = 0 mass)

Li-Wang `amd.m` lines 30–40. NxN.

**Files:**
- Create: `disk_u0_anchor/basis/helpers/matrix_C1.m`
- Test: `disk_u0_anchor/tests/test_matrix_C1.m`

- [ ] **Step 12.1: Write the failing test**

Create `disk_u0_anchor/tests/test_matrix_C1.m`:

```matlab
function tests = test_matrix_C1
    tests = functiontests(localfunctions);
end

function test_shape(tc)
    N = 10;
    C1 = matrix_C1(N);
    verifyEqual(tc, size(C1), [N, N]);
    verifyTrue(tc, issparse(C1));
end

function test_symmetric(tc)
    C1 = full(matrix_C1(10));
    verifyEqual(tc, C1, C1.', 'AbsTol', 1e-14);
end

function test_matches_liwang_amd(tc)
    % amd.m uses a (n-1)x(n-1) C1; our N maps to their n-1.
    n_liwang = 10;
    C1_ref = zeros(n_liwang-1);
    for i = 1:n_liwang-1
        C1_ref(i,i) = 4*i / ((2*(i-1)+1) * (2*(i-1)+3));
        if i < n_liwang-1
            C1_ref(i,i+1) = 4 / ((2*(i-1)+1)*(2*(i-1)+3)*(2*(i-1)+5));
            C1_ref(i+1,i) = C1_ref(i,i+1);
        end
        if i < n_liwang-2
            C1_ref(i,i+2) = -2*(i+1) / ((2*(i-1)+3)*(2*(i-1)+5));
            C1_ref(i+2,i) = C1_ref(i,i+2);
        end
    end
    C1 = full(matrix_C1(n_liwang-1));
    verifyEqual(tc, C1, C1_ref, 'AbsTol', 1e-14);
end
```

- [ ] **Step 12.2: Run test to verify failure**

```matlab
>> runtests('test_matrix_C1')
```

Expected: FAIL.

- [ ] **Step 12.3: Implement**

Create `disk_u0_anchor/basis/helpers/matrix_C1.m`:

```matlab
function C1 = matrix_C1(N)
%MATRIX_C1 Li-Wang radial matrix for phi basis, k = 0 mass contribution.
%   C1 = MATRIX_C1(N) returns a sparse symmetric NxN matrix matching
%   amd.m lines 30–40 (the block invoked as matrix C for the k=0 slot).
    C1 = sparse(N, N);
    for i = 1:N
        j = i - 1;
        C1(i, i) = 4*i / ((2*j + 1) * (2*j + 3));
        if i < N
            C1(i, i+1) = 4 / ((2*j + 1) * (2*j + 3) * (2*j + 5));
            C1(i+1, i) = C1(i, i+1);
        end
        if i < N - 1
            C1(i, i+2) = -2*(i+1) / ((2*j + 3) * (2*j + 5));
            C1(i+2, i) = C1(i, i+2);
        end
    end
end
```

- [ ] **Step 12.4: Run test to verify pass**

```matlab
>> runtests('test_matrix_C1')
```

Expected: 3/3 PASS.

- [ ] **Step 12.5: Commit**

```bash
git add disk_u0_anchor/basis/helpers/matrix_C1.m disk_u0_anchor/tests/test_matrix_C1.m
git commit -m "feat(disk): matrix C1 (k=0 mass contribution)"
```

---

## Task 13: disk_matrices  (top-level Laplacian struct)

**Files:**
- Create: `disk_u0_anchor/basis/disk_matrices.m`
- Test: `disk_u0_anchor/tests/test_disk_matrices.m`

- [ ] **Step 13.1: Write the failing test**

Create `disk_u0_anchor/tests/test_disk_matrices.m`:

```matlab
function tests = test_disk_matrices
    tests = functiontests(localfunctions);
end

function test_fields_present(tc)
    B = disk_basis_build(10, 5);
    M = disk_matrices(B);
    expected = {'A','A1','B','C','C1'};
    for k = 1:numel(expected)
        verifyTrue(tc, isfield(M, expected{k}), ...
            sprintf('missing field: %s', expected{k}));
    end
end

function test_shapes(tc)
    N = 14;
    B = disk_basis_build(N, 3);
    M = disk_matrices(B);
    verifyEqual(tc, size(M.A),  [N-1, N-1]);
    verifyEqual(tc, size(M.A1), [N,   N]);
    verifyEqual(tc, size(M.B),  [N-1, N-1]);
    verifyEqual(tc, size(M.C),  [N-1, N-1]);
    verifyEqual(tc, size(M.C1), [N,   N]);
end

function test_delegates_to_helpers(tc)
    % Belt-and-suspenders: disk_matrices output must equal per-matrix builders.
    N = 8;
    B = disk_basis_build(N, 2);
    M = disk_matrices(B);
    verifyEqual(tc, M.A,  matrix_A(N));
    verifyEqual(tc, M.A1, matrix_A1(N));
    verifyEqual(tc, M.B,  matrix_B(N));
    verifyEqual(tc, M.C,  matrix_C(N));
    verifyEqual(tc, M.C1, matrix_C1(N));
end
```

- [ ] **Step 13.2: Run test to verify failure**

```matlab
>> runtests('test_disk_matrices')
```

Expected: FAIL (undefined function).

- [ ] **Step 13.3: Implement**

Create `disk_u0_anchor/basis/disk_matrices.m`:

```matlab
function M = disk_matrices(B)
%DISK_MATRICES Bundle of Li-Wang radial matrices for the disk basis.
%   M = DISK_MATRICES(B) assembles the five sparse matrices from paper
%   §3.2 (A, B, C) and their k=0 counterparts (A1, C1). Returned struct:
%       M.A  (N-1 x N-1)   stiffness for psi basis (paper eq 3.4)
%       M.A1 (N   x N  )   stiffness for phi basis (k=0)
%       M.B  (N-1 x N-1)   angular coeff for psi  (paper eq 3.5)
%       M.C  (N-1 x N-1)   mass for psi           (paper eq 3.6)
%       M.C1 (N   x N  )   mass for phi (k=0)
%   Phase 1 only uses the fields above; Phase 2 will extend this struct
%   with Hessian-related matrices.
    N = B.N;
    M.A  = matrix_A (N);
    M.A1 = matrix_A1(N);
    M.B  = matrix_B (N);
    M.C  = matrix_C (N);
    M.C1 = matrix_C1(N);
end
```

- [ ] **Step 13.4: Run test to verify pass**

```matlab
>> runtests('test_disk_matrices')
```

Expected: 3/3 PASS.

- [ ] **Step 13.5: Commit**

```bash
git add disk_u0_anchor/basis/disk_matrices.m disk_u0_anchor/tests/test_disk_matrices.m
git commit -m "feat(disk): disk_matrices top-level Laplacian struct"
```

---

## Task 14: Laplacian eigenvalue driver

Solve the Dirichlet -Δ eigenvalue problem on the unit disk via the block-diagonal **generalized** eigenvalue problem `K v = (λ/4) · Mass · v` assembled from Li-Wang's radial matrices. The `/4` factor comes from the radial affine map `r = (ξ+1)/2` used by the Legendre basis, matching amd.m's residual scaling on line 385: `(mu+lemda0)/4 * fj3 * x` (where `fj3` is the mass matrix `Mass`).

**Plan correction note** (2026-04-21): the earlier draft computed `eig(K)` directly (stiffness only, no mass matrix, no /4 scaling). That formulation is algebraically incompatible with the paper's Bessel-zero-squared eigenvalues — even amd.m itself uses the mass matrix (fj3) and /4 scaling in its residual. The Step 14.1 test asserts paper values, so the driver must use the generalized eigenvalue problem.

**Files:**
- Create: `disk_u0_anchor/laplacian/disk_laplace_eig.m`
- Test: `disk_u0_anchor/tests/test_disk_laplace_eig.m`

- [ ] **Step 14.1: Write the failing test**

Create `disk_u0_anchor/tests/test_disk_laplace_eig.m`:

```matlab
function tests = test_disk_laplace_eig
    tests = functiontests(localfunctions);
end

function test_output_shape(tc)
    B   = disk_basis_build(10, 5);
    Mat = disk_matrices(B);
    [lambdas, ~] = disk_laplace_eig(B, Mat, 8);
    verifyEqual(tc, numel(lambdas), 8);
end

function test_first_eigenvalue_matches_paper(tc)
    % Paper caption to Fig. 3.1: lambda_0 = 5.7831859629 (O(2) symmetry).
    % This is the unit-disk first Dirichlet -Delta eigenvalue (j_{0,1}^2,
    % with j_{0,1} ≈ 2.4048). Expect relative error < 1e-6 at (N=20, M=30).
    B   = disk_basis_build(20, 30);
    Mat = disk_matrices(B);
    [lambdas, ~] = disk_laplace_eig(B, Mat, 1);
    verifyEqual(tc, lambdas(1), 5.7831859629, 'RelTol', 1e-6);
end

function test_first_five_unique_eigenvalues_match_paper(tc)
    % Figs. 3.1-3.2 captions list symmetry-class representatives:
    %   5.7831859629    O(2)        (non-degenerate, k=0, first radial)
    %   14.6819706421   Gamma_1     (2-fold, k=1)
    %   26.3746164272   Gamma_d     (2-fold, k=2)
    %   30.4712623437   O(2)        (non-degenerate, k=0, second radial)
    %   40.7064658182   D_3         (2-fold, k=3)
    % The algebraic spectrum has 2-fold degeneracy for k>=1 (sin/cos pair),
    % so we dedupe before comparing against the paper's unique list.
    expected = [5.7831859629; 14.6819706421; 26.3746164272; ...
                30.4712623437; 40.7064658182];
    B   = disk_basis_build(20, 30);
    Mat = disk_matrices(B);
    [lambdas, ~] = disk_laplace_eig(B, Mat, 16);
    % Tolerance choice: degenerate sin/cos pairs come out within O(1e-12)
    % from eig(); adjacent distinct eigenvalues differ by >= 8.9 (the gap
    % between 5.78 and 14.68). 1e-6 safely merges the pairs without
    % merging any distinct pair.
    unique_vals = uniquetol(lambdas, 1e-6);
    verifyEqual(tc, unique_vals(1:5), expected, 'RelTol', 1e-6);
end
```

- [ ] **Step 14.2: Run test to verify failure**

```matlab
>> runtests('test_disk_laplace_eig')
```

Expected: FAIL (undefined function).

- [ ] **Step 14.3: Implement**

Create `disk_u0_anchor/laplacian/disk_laplace_eig.m`:

```matlab
function [lambdas, vectors] = disk_laplace_eig(B, Mat, k_requested)
%DISK_LAPLACE_EIG Smallest Dirichlet -Delta eigenvalues on the unit disk.
%   [lambdas, vectors] = DISK_LAPLACE_EIG(B, Mat, k_requested) solves the
%   block-diagonal generalized eigenvalue problem
%
%       K v = (lambda/4) * Mass * v
%
%   assembled from Li-Wang's radial matrices. Returns the k_requested
%   smallest eigenvalues (with multiplicity) in ascending order and, if
%   requested, their coefficient eigenvectors as columns of `vectors`.
%
%   Stiffness block at angular mode |m|:
%       A  + m^2 * B       for m >= 1
%       A1                 for m  = 0
%   Mass block at angular mode |m|:
%       C                  for m >= 1
%       C1                 for m  = 0
%
%   The 1/4 factor is the radial Jacobian from the affine map
%   r = (xi+1)/2 (Legendre on [-1,1] mapped to the disk's [0,1]): the
%   Laplacian in the xi coordinate picks up a factor of 4 relative to
%   the r coordinate, so the Dirichlet -Delta eigenvalues on the unit
%   disk are 4 x the eigenvalues of the assembled (xi-space) pencil.
%   See amd.m lines 77-106 (stiffness fja) and 165-178 (mass fj3) for
%   the block assembly; line 385 ((mu+lemda0)/4 * fj3 * x) confirms the
%   same 1/4 scaling appears in amd.m's Newton residual.
    M = B.M;
    K_blocks    = cell(1, 2*M + 1);
    Mass_blocks = cell(1, 2*M + 1);
    % sin(m theta), m = 1..M
    for m = 1:M
        K_blocks{m}    = Mat.A + (m^2) * Mat.B;
        Mass_blocks{m} = Mat.C;
    end
    % cos(0 theta)
    K_blocks{M+1}    = Mat.A1;
    Mass_blocks{M+1} = Mat.C1;
    % cos(m theta), m = 1..M
    for m = 1:M
        K_blocks{M+1+m}    = Mat.A + (m^2) * Mat.B;
        Mass_blocks{M+1+m} = Mat.C;
    end
    K    = blkdiag(K_blocks{:});
    Mass = blkdiag(Mass_blocks{:});

    if nargout <= 1
        d = eig(full(K), full(Mass));
        sorted = sort(real(d));
        lambdas = 4 * sorted(1:k_requested);
    else
        [V, D] = eig(full(K), full(Mass));
        [sorted, idx] = sort(real(diag(D)));
        lambdas = 4 * sorted(1:k_requested);
        vectors = V(:, idx(1:k_requested));
    end
end
```

- [ ] **Step 14.4: Run test to verify pass**

```matlab
>> runtests('test_disk_laplace_eig')
```

Expected: 3/3 PASS. Runtime: ~60-90s because N=20, M=30 builds a ~1159-dim dense generalized eigenproblem.

**If the eigenvalues do not match** (relative error > 1e-6), recovery path:

1. Load `research_u0_multisolve/liwang_reference/amd.m` into MATLAB.
2. Run amd.m with `n = 20`, `m = 30` (top of file) and stop after line 178 (`fj3` assembly).
3. Compare our `K` and `Mass` against amd.m's `fja` and `fj3`: `max(max(abs(our_K - their_fja)))` and likewise for mass. The first nonzero row pinpoints the assembly bug.
4. Verify the /4 scaling: `4 * eig(fja, fj3)` should give the paper values.

- [ ] **Step 14.5: Commit**

```bash
git add disk_u0_anchor/laplacian/disk_laplace_eig.m disk_u0_anchor/tests/test_disk_laplace_eig.m
git commit -m "feat(disk): disk_laplace_eig driver + paper-value validation"
```

---

## Task 15: Phase 1 demo script

**Plan correction note** (2026-04-21): updated consistent with Task 14's correction. The demo requests 30 algebraic eigenvalues and dedupes with `uniquetol` before comparing against the paper's list of 10 symmetry-class representatives (k≥1 modes come out as 2-fold degenerate sin/cos pairs).

**Files:**
- Create: `disk_u0_anchor/demos/phase1_laplace_eig_demo.m`

- [ ] **Step 15.1: Implement**

Create `disk_u0_anchor/demos/phase1_laplace_eig_demo.m`:

```matlab
function phase1_laplace_eig_demo()
%PHASE1_LAPLACE_EIG_DEMO Reproduce Li-Wang 2013 disk eigenvalues.
%   Runs disk_laplace_eig at (N=20, M=30) and tabulates the first 10
%   UNIQUE Dirichlet -Delta eigenvalues on the unit disk alongside the
%   paper's published values (symmetry-class representatives). Because
%   k>=1 modes are 2-fold degenerate (sin/cos pair), we pull 30
%   algebraic eigenvalues and dedupe via uniquetol to match the paper's
%   unique list.
    addpath(genpath(fullfile(fileparts(mfilename('fullpath')), '..')));
    addpath(genpath(fullfile(fileparts(mfilename('fullpath')), '..', '..', ...
        'research_u0_multisolve', 'liwang_reference')));

    paper_values = [ ...
        5.7831859629;  14.6819706421; 26.3746164272; 30.4712623437; ...
        40.7064658182; 49.2184563217; 57.5829409033; 70.8499989191; ...
        74.8870067907; 76.9389283336];
    paper_symmetries = { ...
        'O(2)', 'Gamma_1', 'Gamma_d', 'O(2)', 'D_3', ...
        'Gamma_1', 'D_4', 'Gamma_d', 'O(2)', 'D_5'};

    N = 20; M = 30;
    fprintf('Assembling disk basis (N=%d, M=%d) ...\n', N, M);
    B = disk_basis_build(N, M);
    Mat = disk_matrices(B);
    fprintf('Computing 30 smallest algebraic eigenvalues ...\n');
    tic;
    lambdas_alg = disk_laplace_eig(B, Mat, 30);
    elapsed = toc;
    fprintf('Done in %.2f seconds.\n', elapsed);

    % Dedupe degenerate sin/cos pairs (see test_disk_laplace_eig comments
    % for the tolerance rationale).
    unique_lambdas = uniquetol(lambdas_alg, 1e-6);
    lambdas = unique_lambdas(1:10);

    rel_err = abs(lambdas(:) - paper_values) ./ paper_values;
    T = table((1:10)', lambdas(:), paper_values, rel_err, paper_symmetries.', ...
        'VariableNames', {'k', 'ours', 'Li_Wang_paper', 'RelErr', 'Symmetry'});
    disp(T);

    out_dir = fullfile('output', 'disk_phase1_laplace_eig');
    if ~exist(out_dir, 'dir'); mkdir(out_dir); end
    writetable(T, fullfile(out_dir, 'eigenvalues.csv'));
    fprintf('\nWrote %s\n', fullfile(out_dir, 'eigenvalues.csv'));

    if max(rel_err) >= 1e-6
        error('phase1_laplace_eig_demo:mismatch', ...
            'Max relative error %.2e exceeds 1e-6 tolerance.', max(rel_err));
    end
    fprintf('\nAll eigenvalues match paper values within RelTol 1e-6.\n');
end
```

- [ ] **Step 15.2: Run the demo**

```matlab
>> phase1_laplace_eig_demo
```

Expected:
- All 10 rows in the printed table with `RelErr` < 1e-6.
- Final message: *"All eigenvalues match paper values within RelTol 1e-6."*
- CSV written under `output/disk_phase1_laplace_eig/eigenvalues.csv`.

- [ ] **Step 15.3: Commit**

```bash
git add disk_u0_anchor/demos/phase1_laplace_eig_demo.m
git add output/disk_phase1_laplace_eig/eigenvalues.csv
git commit -m "feat(disk): phase1 eigenvalue demo reproducing Li-Wang values"
```

---

## Task 16: Live cross-check against Li-Wang `amd.m`

This is the **P1.6 validation gate** from the spec — the final independent sign-off that our implementation is equivalent to the paper's reference code (not just matching printed paper values, which could both be wrong in the same way).

**Plan correction note** (2026-04-21): the earlier draft had `amd_eig_only` stop after amd.m line 124 (`lemda0 = d(p)`) and compared `eig(fja)` (stiffness-only, no mass) against our driver output. That comparison is inconsistent with Task 14's corrected generalized-eigenvalue formulation. The correct equivalence is our `4 * eig(K, Mass)` against amd.m's `4 * eig(fja, fj3)` — both sides solve the same Dirichlet -Δ problem. `amd_eig_only` is rewritten below to build both `fja` and `fj3` using amd.m's own code lines 22-106 + 165-178 and return `4 * eig(fja, fj3)`.

**Files:**
- Create: `tmp/amd_eig_only.m` (extracted from amd.m; not committed into `liwang_reference/`)
- Create: `disk_u0_anchor/tests/test_against_liwang_live.m`

- [ ] **Step 16.1: Prepare a runnable variant of `amd.m` that computes 4 * eig(fja, fj3)**

Create `tmp/amd_eig_only.m` by copying amd.m's matrix-assembly blocks verbatim (lines 5-106 and 165-178) and wrapping them in a function that returns the corrected eigenvalues:

```bash
mkdir -p tmp
```

Create `tmp/amd_eig_only.m`:

```matlab
function lambdas = amd_eig_only()
%AMD_EIG_ONLY Extract from amd.m (Li-Wang 2013 ref) for cross-checking.
%   Returns the 10 smallest Dirichlet -Delta eigenvalues on the unit disk
%   computed via amd.m's OWN matrix assembly (lines 22-106 and 165-178 of
%   research_u0_multisolve/liwang_reference/amd.m), using the generalized
%   eigenvalue problem 4 * eig(fja, fj3). The intermediate homotopy-setup
%   code (amd.m lines 107-164) is intentionally omitted because it does
%   not contribute to the eigenvalue computation.
    format long
    n = 20;
    m = 30;
    % --- amd.m lines 8-21: quadrature + Legendre tableau -------------
    ab = r_jacobi(n+1, 0, 0);
    zd = gauss(n+1, ab);
    rtx = zd(:, 1);
    wtx = zd(:, 2); %#ok<NASGU>
    le = [];
    le(1, :) = ones(n+1, 1);
    le(2, :) = rtx;
    for j = 3:n+1
        le(j, :) = ((2*(j-1)-1)*le(2,:).*le(j-1,:) - (j-2)*le(j-2,:)) / (j-1);
    end
    % --- amd.m lines 22-40: m=0 block (A1, C1) -----------------------
    for j = 1:n-1
        psi1(j, :) = le(j, :) - le(j+1, :); %#ok<AGROW>
    end
    A1 = zeros(n-1); C1 = zeros(n-1);
    for i = 1:n-1
        A1(i, i) = 2*(i-1) + 2;
    end
    for i = 1:n-1
        C1(i, i) = 4*i / ((2*(i-1)+1) * (2*(i-1)+3));
        if i < n-1
            C1(i, i+1) = 4 / ((2*(i-1)+1)*(2*(i-1)+3)*(2*(i-1)+5));
            C1(i+1, i) = C1(i, i+1);
        end
        if i < n-2
            C1(i, i+2) = -2*(i+1) / ((2*(i-1)+3)*(2*(i-1)+5));
            C1(i+2, i) = C1(i, i+2);
        end
    end
    % --- amd.m lines 42-76: m>=1 block (A, B, C) ---------------------
    for j = 1:n-1
        psi(j, :) = le(j, :) - le(j+2, :); %#ok<AGROW>
    end
    A = zeros(n-1); B = zeros(n-1); C = zeros(n-1);
    for i = 1:n-1
        A(i, i) = 4*(i-1) + 6;
        if i < n-1
            A(i, i+1) = 2*(i-1) + 4;
            A(i+1, i) = A(i, i+1);
        end
    end
    for i = 1:n-1
        B(i, i) = 2*(2*(i-1)+3) / (i*(i+1));
        if i < n-1
            B(i, i+1) = -2 / (i+1);
            B(i+1, i) = B(i, i+1);
        end
    end
    for i = 1:n-1
        C(i, i) = 2/(2*(i-1)+1) + 2/(2*(i-1)+5);
        if i < n-1
            C(i, i+1) = 2/((2*(i-1)+1)*(2*(i-1)+5)) ...
                      + 2*(i+2)/((2*(i-1)+5)*(2*(i-1)+7));
            C(i+1, i) = C(i, i+1);
        end
        if i < n-2
            C(i, i+2) = -2/(2*(i-1)+5);
            C(i+2, i) = C(i, i+2);
        end
        if i < n-3
            C(i, i+3) = -2*(i+2) / ((2*(i-1)+5)*(2*(i-1)+7));
            C(i+3, i) = C(i, i+3);
        end
    end
    % --- amd.m lines 77-106: stiffness assembly fja ------------------
    AA = zeros(n-1, (2*m+1)*(n-1), 2*m+1);
    for i = 1:m
        AA(:, :, i) = [zeros(n-1, (i-1)*(n-1)) A zeros(n-1, (2*m+1-i)*(n-1))];
    end
    AA(:, :, m+1) = [zeros(n-1, m*(n-1)) A1 zeros(n-1, m*(n-1))];
    for i = m+2:2*m+1
        AA(:, :, i) = [zeros(n-1, (i-1)*(n-1)) A zeros(n-1, (2*m+1-i)*(n-1))];
    end
    fj1 = [];
    for i = 1:2*m+1
        fj1 = [fj1; AA(:, :, i)]; %#ok<AGROW>
    end
    BB = zeros(n-1, (2*m+1)*(n-1), 2*m+1);
    for i = 1:m
        BB(:, :, i) = [zeros(n-1, (i-1)*(n-1)) i^2*B zeros(n-1, (2*m+1-i)*(n-1))];
    end
    for i = m+2:2*m+1
        BB(:, :, i) = [zeros(n-1, (i-1)*(n-1)) (i-m-1)^2*B zeros(n-1, (2*m+1-i)*(n-1))];
    end
    fj2 = [];
    for i = 1:2*m+1
        fj2 = [fj2; BB(:, :, i)]; %#ok<AGROW>
    end
    fja = fj1 + fj2;
    % --- amd.m lines 165-178: mass assembly fj3 ----------------------
    CC = zeros(n-1, (2*m+1)*(n-1), 2*m+1);
    for i = 1:m
        CC(:, :, i) = [zeros(n-1, (i-1)*(n-1)) C zeros(n-1, (2*m+1-i)*(n-1))];
    end
    CC(:, :, m+1) = [zeros(n-1, m*(n-1)) C1 zeros(n-1, m*(n-1))];
    for i = m+2:2*m+1
        CC(:, :, i) = [zeros(n-1, (i-1)*(n-1)) C zeros(n-1, (2*m+1-i)*(n-1))];
    end
    fj3 = [];
    for i = 1:2*m+1
        fj3 = [fj3; CC(:, :, i)]; %#ok<AGROW>
    end
    % --- generalized eigenvalue problem + 1/4 radial Jacobian --------
    d = eig(fja, fj3);
    d_sorted = sort(real(d));
    lambdas = 4 * d_sorted(1:10);
end
```

Note: amd.m has Chinese (GB2312) comments — they are omitted from the extracted function. The numerical code is verbatim.

- [ ] **Step 16.2: Write the failing test**

Create `disk_u0_anchor/tests/test_against_liwang_live.m`:

```matlab
function tests = test_against_liwang_live
    tests = functiontests(localfunctions);
end

function test_our_matches_amd_live(tc)
    here = fileparts(mfilename('fullpath'));
    addpath(fullfile(here, '..', '..', 'tmp'));
    addpath(genpath(fullfile(here, '..', '..', ...
        'research_u0_multisolve', 'liwang_reference')));

    ours_B   = disk_basis_build(20, 30);
    ours_Mat = disk_matrices(ours_B);
    ours     = disk_laplace_eig(ours_B, ours_Mat, 10);

    theirs = amd_eig_only();

    % Both sides are sorted ascending; paper Bessel-zero-squared values
    % are the reference. Dedupe ours (k>=1 modes are 2-fold degenerate)
    % so each side is one-per-symmetry-class before comparing.
    ours_unique   = uniquetol(ours,   1e-6);
    theirs_unique = uniquetol(theirs, 1e-6);
    n_compare = min(numel(ours_unique), numel(theirs_unique));

    rel_err = abs(ours_unique(1:n_compare) - theirs_unique(1:n_compare)) ...
              ./ theirs_unique(1:n_compare);
    fprintf('Max relative error vs amd.m live: %.3e\n', max(rel_err));
    verifyLessThan(tc, max(rel_err), 1e-10);
end
```

- [ ] **Step 16.3: Run the test**

Use the canonical bash invocation (with both addpaths):

```bash
"D:/MATLAB/R2025a/bin/matlab.exe" -batch "addpath(genpath('disk_u0_anchor')); addpath(genpath('research_u0_multisolve/liwang_reference')); addpath('tmp'); results = runtests('test_against_liwang_live'); assertSuccess(results);"
```

Runtime: ~1-2 minutes (dense generalized eigenproblem at ~1159 dim, run twice).

Expected: 1/1 PASS with max relative error < 1e-10.

- [ ] **Step 16.4: Commit**

```bash
git add tmp/amd_eig_only.m disk_u0_anchor/tests/test_against_liwang_live.m
git commit -m "test(disk): live-run cross-check against Li-Wang amd.m"
```

---

## Task 17: Run the full Phase 1 test suite and declare completion

- [ ] **Step 17.1: Run all tests from scratch**

From MATLAB:

```matlab
>> cd <worktree>
>> addpath(genpath('disk_u0_anchor'));
>> addpath(genpath('research_u0_multisolve/liwang_reference'));
>> cd disk_u0_anchor/tests
>> results = run_all_tests;
>> assert(all([results.Passed]), 'one or more Phase 1 tests failed');
```

Expected: 12 test files, all passing.

- [ ] **Step 17.2: Run the phase 1 demo end-to-end**

```matlab
>> phase1_laplace_eig_demo
```

Expected: prints 10-row table with all relative errors < 1e-6; writes `output/disk_phase1_laplace_eig/eigenvalues.csv`; exits without error.

- [ ] **Step 17.3: Write a short Phase 1 completion note**

Create `output/disk_phase1_laplace_eig/README.md`:

```markdown
# Phase 1 completion — Fourier-Legendre disk basis & Laplacian eigenvalues

Per plan `docs/superpowers/plans/2026-04-14-disk-phase1-laplacian-plan.md`.

## Validation summary

- Unit tests (12 files, >30 assertions): all pass.
- Paper values (Li-Wang 2013 Figs 3.1–3.3): reproduced to RelTol 1e-6.
- Live cross-check against `amd.m` at (n=20, m=30): RelErr < 1e-10.

See `eigenvalues.csv` for the eigenvalue table.

Phase 2 (MA operator + u0-anchor) is the next plan.
```

- [ ] **Step 17.4: Commit**

```bash
git add output/disk_phase1_laplace_eig/README.md
git commit -m "chore(disk): Phase 1 completion note"
```

---

## Spec coverage check (for this plan)

| Spec P1 item | Task |
|--|--|
| P1.1 `disk_basis_build.m` — nodes, weights, φ, ψ | Tasks 3, 4, 5, 6, 7 |
| P1.2 `disk_matrices.m` — Laplacian matrices A, A1, B, C, C1 | Tasks 8, 9, 10, 11, 12, 13 |
| P1.3 `disk_laplace_eig.m` — block assembly + eig | Task 14 |
| P1.4 `phase1_laplace_eig_demo.m` at (N=20, M=30) with 10 eigenvalues | Task 15 |
| P1.5 Unit tests (orthogonality, cross-check, Dirichlet) | Tasks 3–13 |
| P1.6 Cross-check against live `amd.m`, RelErr < 1e-6 | Task 16 (tighter, < 1e-10) |

Spec items for Phase 2 and Phase 3 are out of scope for this plan and will be planned separately.
