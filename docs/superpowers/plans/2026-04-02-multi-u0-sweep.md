# Multi-u0 Sweep Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Build a single MATLAB script that runs 8 homotopy experiments (1 baseline + 7 custom u0) on `paper_example_5_1`, collects terminal states, and produces a summary table, pairwise distance matrix, distance heatmap, and difference surface plots.

**Architecture:** One main script `run_multi_u0_sweep.m` replaces the existing skeleton in `research_u0_multisolve/scripts/`. It defines all u0 candidates as function handles, loops over them calling the existing `u0_anchor_monge_ampere_multiple_level_demo`, extracts final-level results, and runs post-processing. The existing solver is treated as a black box — no modifications needed.

**Tech Stack:** MATLAB (solver already exists), `griddedInterpolant` for interpolation, `imagesc`/`surf` for plots.

**Spec:** `docs/superpowers/specs/2026-04-02-multi-u0-sweep-design.md`

---

### Task 1: Write the main script skeleton with path setup and configuration

**Files:**
- Modify: `research_u0_multisolve/scripts/research_run_many_u0_scan.m`

This task replaces the placeholder skeleton with a real executable script. We keep it as a function so it can be called from the command line.

- [ ] **Step 1: Replace the skeleton with the real script structure**

```matlab
function run_multi_u0_sweep()
%RUN_MULTI_U0_SWEEP Phase 2 multi-u0 sweep for paper_example_5_1.
%
%   Runs 8 homotopy experiments (1 baseline + 7 custom u0) with the
%   multiple-level framework, collects terminal states, and produces:
%     - sweep_summary.csv
%     - pairwise_distance.csv
%     - distance_heatmap.png
%     - diff_surface_*.png (for pairs with delta_inf > 1e-4)

    %% Path setup
    repo_root = fileparts(fileparts(fileparts(mfilename('fullpath'))));
    solver_dir = fullfile(repo_root, 'solve_u0_anchor_monge_ampere_homotopy');
    assert(isfolder(solver_dir), 'Solver directory not found: %s', solver_dir);
    addpath(solver_dir);

    %% Configuration
    case_name = 'paper_example_5_1';
    g = @(x, y) exp((x.^2 + y.^2) / 2);
    f = @(x, y) (1 + x.^2 + y.^2) .* exp(x.^2 + y.^2);

    results_root = fullfile(repo_root, 'research_u0_multisolve', ...
        'results', 'multi_u0_sweep_paper_example_5_1');
    summary_dir = fullfile(results_root, 'summary');

    ml_opts = struct( ...
        'N_values', [4, 8, 12, 16, 20], ...
        'p_values', [3, 5, 7, 9, 11], ...
        'show_figures', false);

    %% Build u0 family
    % (Task 2 fills this in)
    [labels, u0_funs] = build_u0_family(g, f, [], []);

    %% Run all experiments
    % (Task 3 fills this in)
    all_results = run_all_experiments(case_name, labels, u0_funs, ml_opts, results_root);

    %% Post-processing
    % (Task 4 fills this in)
    run_postprocessing(all_results, labels, summary_dir);

    fprintf('\n=== Multi-u0 sweep complete ===\n');
    fprintf('Results in: %s\n', results_root);
end
```

- [ ] **Step 2: Verify the script parses without error**

Run in MATLAB or confirm syntax:
```
cd research_u0_multisolve/scripts
```
The script won't run yet (subfunctions not implemented), but it should parse.

- [ ] **Step 3: Commit**

```bash
git add research_u0_multisolve/scripts/research_run_many_u0_scan.m
git commit -m "feat: replace skeleton with real multi-u0 sweep structure"
```

---

### Task 2: Implement the u0 family builder

**Files:**
- Modify: `research_u0_multisolve/scripts/research_run_many_u0_scan.m` (add `build_u0_family` subfunction)

This function defines all 8 u0 candidates. The baseline has `u0_fun = []` (solver uses default Poisson anchor). P4, S1 depend on baseline's `u0_eval`, so they receive placeholder `[]` handles here and get filled in after baseline runs (Task 3 handles this).

- [ ] **Step 1: Add the build_u0_family function**

Append to the end of `research_run_many_u0_scan.m`:

```matlab
function [labels, u0_funs] = build_u0_family(g, f, baseline_u0_eval, eval_grid)
%BUILD_U0_FAMILY Define all u0 candidates for the sweep.
%   baseline_u0_eval and eval_grid are [] on first call.
%   After baseline runs, call again with actual data to fill P4/S1.

    bubble = @(x, y) x .* (1 - x) .* y .* (1 - y);

    labels = { ...
        'baseline', ...
        'P1_eps0.5', ...
        'P1_eps1.0', ...
        'P3_center', ...
        'P4_flip', ...
        'S1_alpha0.5', ...
        'S1_alpha2.0', ...
        'S3_separable'};

    u0_funs = cell(size(labels));

    % 1. baseline: empty => solver uses default Poisson anchor
    u0_funs{1} = [];

    % 2. P1_eps0.5: symmetric polynomial perturbation
    u0_funs{2} = @(x, y) g(x, y) + 0.5 * bubble(x, y) .* (x.^2 + y.^2);

    % 3. P1_eps1.0: same, larger amplitude
    u0_funs{3} = @(x, y) g(x, y) + 1.0 * bubble(x, y) .* (x.^2 + y.^2);

    % 4. P3_center: localized Gaussian bump
    u0_funs{4} = @(x, y) g(x, y) + 0.2 * bubble(x, y) .* ...
        exp(-20 * ((x - 0.5).^2 + (y - 0.5).^2));

    % 5. P4_flip: sign flip (needs baseline u0_eval)
    if ~isempty(baseline_u0_eval)
        u0_flip_vals = -baseline_u0_eval + 2 * g(eval_grid.x, eval_grid.y);
        u0_funs{5} = griddedInterpolant( ...
            {eval_grid.x1d, eval_grid.y1d}, u0_flip_vals, 'spline');
    else
        u0_funs{5} = [];  % placeholder, filled after baseline
    end

    % 6-7. S1: scaled Poisson (needs baseline u0_eval)
    if ~isempty(baseline_u0_eval)
        g_eval = g(eval_grid.x, eval_grid.y);
        interior_part = baseline_u0_eval - g_eval;

        s1_05_vals = g_eval + 0.5 * interior_part;
        u0_funs{6} = griddedInterpolant( ...
            {eval_grid.x1d, eval_grid.y1d}, s1_05_vals, 'spline');

        s1_20_vals = g_eval + 2.0 * interior_part;
        u0_funs{7} = griddedInterpolant( ...
            {eval_grid.x1d, eval_grid.y1d}, s1_20_vals, 'spline');
    else
        u0_funs{6} = [];
        u0_funs{7} = [];
    end

    % 8. S3_separable: phi(x) + psi(y) with boundary correction
    u0_funs{8} = build_s3_separable(g, f);
end
```

- [ ] **Step 2: Add the S3 separable builder**

Append to the end of the file:

```matlab
function u0_fun = build_s3_separable(g, f)
%BUILD_S3_SEPARABLE Construct separable anchor phi(x) + psi(y).

    n = 1000;
    h = 1 / (n + 1);
    x_int = (1:n)' * h;

    % Solve phi''(x) = sqrt(f(x, 0.5))
    f_phi = sqrt(max(f(x_int, 0.5 * ones(n, 1)), 0));
    phi_bc = [g(0, 0.5); g(1, 0.5)];
    phi_int = solve_1d_bvp(f_phi, phi_bc, h, n);
    phi_all = [phi_bc(1); phi_int; phi_bc(2)];
    x_all = [0; x_int; 1];
    phi_interp = griddedInterpolant(x_all, phi_all, 'spline');

    phi_mid = phi_interp(0.5);

    % Solve psi''(y) = sqrt(f(0.5, y))
    y_int = x_int;
    f_psi = sqrt(max(f(0.5 * ones(n, 1), y_int), 0));
    psi_bc = [g(0.5, 0) - phi_mid; g(0.5, 1) - phi_mid];
    psi_int = solve_1d_bvp(f_psi, psi_bc, h, n);
    psi_all = [psi_bc(1); psi_int; psi_bc(2)];
    psi_interp = griddedInterpolant(x_all, psi_all, 'spline');

    % Boundary correction via bilinear blending
    % raw(x,y) = phi(x) + psi(y) does NOT match g on edges.
    % correction = g - raw on edges, blended into interior.
    u0_fun = @(x, y) s3_eval(x, y, phi_interp, psi_interp, g);
end

function vals = s3_eval(x, y, phi_interp, psi_interp, g)
    raw = phi_interp(x) + psi_interp(y);
    % Bilinear boundary correction
    r0y = g(zeros(size(y)), y) - (phi_interp(zeros(size(y))) + psi_interp(y));
    r1y = g(ones(size(y)), y) - (phi_interp(ones(size(y))) + psi_interp(y));
    rx0 = g(x, zeros(size(x))) - (phi_interp(x) + psi_interp(zeros(size(x))));
    rx1 = g(x, ones(size(x))) - (phi_interp(x) + psi_interp(ones(size(x))));
    r00 = g(0, 0) - (phi_interp(0) + psi_interp(0));
    r10 = g(1, 0) - (phi_interp(1) + psi_interp(0));
    r01 = g(0, 1) - (phi_interp(0) + psi_interp(1));
    r11 = g(1, 1) - (phi_interp(1) + psi_interp(1));
    correction = (1 - x) .* r0y + x .* r1y ...
        + (1 - y) .* (rx0 - (1 - x) * r00 - x * r10) ...
        + y .* (rx1 - (1 - x) * r01 - x * r11);
    vals = raw + correction;
end

function u_int = solve_1d_bvp(rhs, bc, h, n)
%SOLVE_1D_BVP Solve u''=rhs on (0,1) with Dirichlet BCs via finite differences.
    e = ones(n, 1);
    A = spdiags([e, -2*e, e], [-1, 0, 1], n, n) / h^2;
    b = rhs;
    b(1) = b(1) - bc(1) / h^2;
    b(n) = b(n) - bc(2) / h^2;
    u_int = A \ b;
end
```

- [ ] **Step 3: Commit**

```bash
git add research_u0_multisolve/scripts/research_run_many_u0_scan.m
git commit -m "feat: implement u0 family builder with all 8 candidates"
```

---

### Task 3: Implement the experiment runner loop

**Files:**
- Modify: `research_u0_multisolve/scripts/research_run_many_u0_scan.m` (add `run_all_experiments` and update main function)

- [ ] **Step 1: Add the experiment runner function**

Append to the file:

```matlab
function all_results = run_all_experiments(case_name, labels, u0_funs, ml_opts, results_root)
%RUN_ALL_EXPERIMENTS Run all u0 candidates with skip and failure handling.

    n_candidates = numel(labels);
    all_results = cell(n_candidates, 1);

    % Phase A: run baseline first
    fprintf('\n===== [1/%d] Running: %s =====\n', n_candidates, labels{1});
    all_results{1} = run_one_experiment( ...
        case_name, labels{1}, u0_funs{1}, ml_opts, results_root);

    % After baseline, rebuild u0 family with baseline data for P4/S1
    if all_results{1}.converged
        final_result = all_results{1}.level_results{end};
        eval_grid = struct();
        eval_grid.x = final_result.x_eval;
        eval_grid.y = final_result.y_eval;
        % Extract 1D vectors from the 2D grid (first column / first row)
        eval_grid.x1d = eval_grid.x(:, 1);
        eval_grid.y1d = eval_grid.y(1, :)';
        baseline_u0_eval = final_result.u0_eval;

        g = @(x, y) exp((x.^2 + y.^2) / 2);
        f = @(x, y) (1 + x.^2 + y.^2) .* exp(x.^2 + y.^2);
        [~, u0_funs] = build_u0_family(g, f, baseline_u0_eval, eval_grid);
    else
        warning('Baseline did not converge. P4/S1 candidates will be skipped.');
    end

    % Phase B: run remaining candidates
    for k = 2:n_candidates
        fprintf('\n===== [%d/%d] Running: %s =====\n', k, n_candidates, labels{k});

        if isempty(u0_funs{k})
            fprintf('  SKIP: %s (depends on baseline which did not converge)\n', labels{k});
            all_results{k} = make_skip_result(labels{k}, 'baseline_not_converged');
            continue;
        end

        all_results{k} = run_one_experiment( ...
            case_name, labels{k}, u0_funs{k}, ml_opts, results_root);
    end
end

function result_info = run_one_experiment(case_name, label, u0_fun, ml_opts, results_root)
%RUN_ONE_EXPERIMENT Run a single u0 candidate with skip and try-catch.

    run_dir = fullfile(results_root, label);
    history_file = fullfile(run_dir, 'u0_anchor_history.csv');

    % Skip logic
    if isfile(history_file)
        fprintf('  SKIP: %s (results already exist)\n', label);
        result_info = load_existing_result(run_dir, label);
        return;
    end

    % Build options
    opts = ml_opts;
    opts.run_tag = label;
    opts.output_base_dir = results_root;
    if ~isempty(u0_fun)
        if isa(u0_fun, 'griddedInterpolant')
            opts.u0_fun = @(x, y) u0_fun(x, y);
        else
            opts.u0_fun = u0_fun;
        end
        opts.anchor_label = label;
    end

    % Run with failure handling
    try
        output = u0_anchor_monge_ampere_multiple_level_demo(case_name, opts);
        final_level = output.level_results{end};

        result_info = struct();
        result_info.label = label;
        result_info.converged = final_level.success;
        result_info.final_t = final_level.t_values(end);
        result_info.final_residual = final_level.residual_history(end);
        result_info.psd_ratio = final_level.hessian_psd_ratio(end);
        result_info.lambda_min = final_level.hessian_lambda_min(end);
        result_info.cond_J = final_level.jacobian_cond(end);
        result_info.failure_type = '';
        result_info.u_num_eval = final_level.u_num_eval;
        result_info.x_eval = final_level.x_eval;
        result_info.y_eval = final_level.y_eval;
        result_info.level_results = output.level_results;

        if final_level.has_exact
            result_info.cont_l2_error = final_level.cont_l2_error(end);
        else
            result_info.cont_l2_error = NaN;
        end

        if ~final_level.success
            result_info.failure_type = char(final_level.failure_reason);
        end

        fprintf('  DONE: %s (converged=%d, residual=%.2e)\n', ...
            label, result_info.converged, result_info.final_residual);

    catch ME
        warning('Run %s failed: %s', label, ME.message);
        result_info = make_failure_result(label, ME.message);

        % Write failure log
        log_file = fullfile(results_root, 'failure_log.txt');
        fid = fopen(log_file, 'a');
        fprintf(fid, '[%s] %s: %s\n', datestr(now), label, ME.message);
        fclose(fid);
    end
end

function result_info = make_failure_result(label, msg)
    result_info = struct();
    result_info.label = label;
    result_info.converged = false;
    result_info.final_t = NaN;
    result_info.final_residual = NaN;
    result_info.psd_ratio = NaN;
    result_info.lambda_min = NaN;
    result_info.cond_J = NaN;
    result_info.cont_l2_error = NaN;
    result_info.failure_type = msg;
    result_info.u_num_eval = [];
    result_info.x_eval = [];
    result_info.y_eval = [];
    result_info.level_results = {};
end

function result_info = make_skip_result(label, reason)
    result_info = make_failure_result(label, reason);
end

function result_info = load_existing_result(run_dir, label)
%LOAD_EXISTING_RESULT Reconstruct result_info from saved CSV when skipping.
%   This loads the last row of the history CSV for diagnostics.
%   Terminal solution data (u_num_eval) is NOT available from CSV alone,
%   so downstream pairwise comparison will skip this entry unless the
%   solver is re-run.

    result_info = make_failure_result(label, '');
    history_file = fullfile(run_dir, 'u0_anchor_history.csv');
    if ~isfile(history_file)
        result_info.failure_type = 'no_history_file';
        return;
    end

    T = readtable(history_file);
    if isempty(T)
        result_info.failure_type = 'empty_history';
        return;
    end

    last = T(end, :);
    result_info.converged = true;  % assume converged if history exists
    result_info.final_residual = last.ResidualInf;
    result_info.psd_ratio = last.HessianPSDRatio;
    result_info.lambda_min = last.HessianLambdaMin;
    result_info.cond_J = last.JacobianCond;
    result_info.failure_type = '';

    if ismember('ContL2Error', T.Properties.VariableNames)
        result_info.cont_l2_error = last.ContL2Error;
    end
end
```

- [ ] **Step 2: Update the main function to pass `output_base_dir`**

In the main function body, the solver needs to know where to write output. Check how the solver uses `run_tag` and `output_base_dir`. The solver's `single_run_output_dir` builds the path as `output/<folder_name>_<run_tag>`. To place output under our results directory, we set `opts.output_base_dir`.

First check if the solver supports `output_base_dir`:

```bash
grep -n 'output_base_dir' solve_u0_anchor_monge_ampere_homotopy/u0_anchor_monge_ampere_multiple_level_demo.m
```

If not supported, we need an alternative approach — the solver writes to its own `output/` directory using `run_tag`. We'll use `run_tag` to create unique folder names and then symlink or just note the actual output location.

**Fallback approach:** Set `opts.run_tag` to include the label, and after each run, the output will be in `solve_u0_anchor_monge_ampere_homotopy/output/u0_anchor_monge_ampere_homotopy_paper_example_5_1_<run_tag>/`. The post-processing step will read from there.

Update `run_one_experiment` accordingly:

```matlab
function result_info = run_one_experiment(case_name, label, u0_fun, ml_opts, results_root)
    % Determine where the solver will write output
    run_tag = ['multi_u0_sweep_' label];
    solver_output_dir = fullfile(fileparts(fileparts(results_root)), ...
        'solve_u0_anchor_monge_ampere_homotopy', 'output', ...
        ['u0_anchor_monge_ampere_homotopy_' case_name '_' run_tag]);

    % Check for existing results using solver output path
    % Look for the multiple-level summary CSV
    summary_pattern = fullfile(solver_output_dir, 'u0_anchor_multiple_level_summary.csv');
    if isfile(summary_pattern)
        fprintf('  SKIP: %s (results already exist at %s)\n', label, solver_output_dir);
        result_info = make_failure_result(label, 'skipped_existing');
        result_info.output_dir = solver_output_dir;
        return;
    end

    opts = ml_opts;
    opts.run_tag = run_tag;
    if ~isempty(u0_fun)
        if isa(u0_fun, 'griddedInterpolant')
            opts.u0_fun = @(x, y) u0_fun(x, y);
        else
            opts.u0_fun = u0_fun;
        end
        opts.anchor_label = label;
    end

    try
        output = u0_anchor_monge_ampere_multiple_level_demo(case_name, opts);
        % ... (rest same as above, plus:)
        result_info.output_dir = output.output_dir;
    catch ME
        % ... (same as above)
    end
end
```

- [ ] **Step 3: Commit**

```bash
git add research_u0_multisolve/scripts/research_run_many_u0_scan.m
git commit -m "feat: implement experiment runner with skip and failure handling"
```

---

### Task 4: Implement post-processing (summary table + distance matrix + plots)

**Files:**
- Modify: `research_u0_multisolve/scripts/research_run_many_u0_scan.m` (add `run_postprocessing` and plotting functions)

- [ ] **Step 1: Add the post-processing function**

Append to the file:

```matlab
function run_postprocessing(all_results, labels, summary_dir)
%RUN_POSTPROCESSING Generate summary table, distance matrix, and plots.

    if ~isfolder(summary_dir)
        mkdir(summary_dir);
    end

    n = numel(labels);

    %% 1. Summary table
    summary = write_summary_table(all_results, labels, summary_dir);
    fprintf('\nSummary table written to: %s\n', ...
        fullfile(summary_dir, 'sweep_summary.csv'));

    %% 2. Pairwise distance matrix
    [dist_matrix, converged_idx] = compute_pairwise_distances(all_results);
    write_distance_csv(dist_matrix, labels, converged_idx, summary_dir);
    fprintf('Pairwise distances written to: %s\n', ...
        fullfile(summary_dir, 'pairwise_distance.csv'));

    %% 3. Distance heatmap
    plot_distance_heatmap(dist_matrix, labels, converged_idx, summary_dir);
    fprintf('Distance heatmap written to: %s\n', ...
        fullfile(summary_dir, 'distance_heatmap.png'));

    %% 4. Difference surface plots for candidate pairs
    plot_diff_surfaces(all_results, labels, dist_matrix, converged_idx, summary_dir);
end
```

- [ ] **Step 2: Add summary table writer**

```matlab
function summary = write_summary_table(all_results, labels, summary_dir)
    n = numel(labels);
    u0_label = labels(:);
    converged = false(n, 1);
    final_t = nan(n, 1);
    final_residual = nan(n, 1);
    cont_l2_error = nan(n, 1);
    psd_ratio = nan(n, 1);
    lambda_min = nan(n, 1);
    cond_J = nan(n, 1);
    failure_type = repmat({''}, n, 1);

    for k = 1:n
        r = all_results{k};
        if isempty(r), continue; end
        converged(k) = r.converged;
        final_t(k) = r.final_t;
        final_residual(k) = r.final_residual;
        cont_l2_error(k) = r.cont_l2_error;
        psd_ratio(k) = r.psd_ratio;
        lambda_min(k) = r.lambda_min;
        cond_J(k) = r.cond_J;
        failure_type{k} = r.failure_type;
    end

    summary = table(u0_label, converged, final_t, final_residual, ...
        cont_l2_error, psd_ratio, lambda_min, cond_J, failure_type);
    writetable(summary, fullfile(summary_dir, 'sweep_summary.csv'));
end
```

- [ ] **Step 3: Add pairwise distance computation**

```matlab
function [dist_matrix, converged_idx] = compute_pairwise_distances(all_results)
    n = numel(all_results);
    converged_idx = [];
    for k = 1:n
        if ~isempty(all_results{k}) && all_results{k}.converged ...
                && ~isempty(all_results{k}.u_num_eval)
            converged_idx(end+1) = k; %#ok<AGROW>
        end
    end

    nc = numel(converged_idx);
    dist_matrix = zeros(nc, nc);
    for i = 1:nc
        for j = (i+1):nc
            ui = all_results{converged_idx(i)}.u_num_eval;
            uj = all_results{converged_idx(j)}.u_num_eval;
            dist_matrix(i, j) = max(abs(ui(:) - uj(:)));
            dist_matrix(j, i) = dist_matrix(i, j);
        end
    end
end

function write_distance_csv(dist_matrix, labels, converged_idx, summary_dir)
    conv_labels = labels(converged_idx);
    T = array2table(dist_matrix, ...
        'VariableNames', conv_labels, ...
        'RowNames', conv_labels);
    writetable(T, fullfile(summary_dir, 'pairwise_distance.csv'), ...
        'WriteRowNames', true);
end
```

- [ ] **Step 4: Add distance heatmap plotter**

```matlab
function plot_distance_heatmap(dist_matrix, labels, converged_idx, summary_dir)
    conv_labels = labels(converged_idx);
    nc = numel(conv_labels);

    fig = figure('Visible', 'off', 'Position', [100, 100, 700, 600]);

    % Use log10 scale; put NaN on diagonal for better color range
    log_dist = log10(dist_matrix + eps);
    log_dist(1:nc+1:end) = NaN;

    imagesc(log_dist, 'AlphaData', ~isnan(log_dist));
    set(gca, 'Color', [0.9, 0.9, 0.9]);
    colorbar('Label', 'log_{10}(\delta_\infty)');
    colormap(parula);
    set(gca, 'XTick', 1:nc, 'XTickLabel', conv_labels, ...
        'YTick', 1:nc, 'YTickLabel', conv_labels, ...
        'XTickLabelRotation', 45);
    title('Pairwise L^\infty distance between terminal states');

    % Annotate cells with values
    for i = 1:nc
        for j = 1:nc
            if i ~= j
                text(j, i, sprintf('%.1e', dist_matrix(i, j)), ...
                    'HorizontalAlignment', 'center', 'FontSize', 7);
            end
        end
    end

    saveas(fig, fullfile(summary_dir, 'distance_heatmap.png'));
    close(fig);
end
```

- [ ] **Step 5: Add difference surface plotter**

```matlab
function plot_diff_surfaces(all_results, labels, dist_matrix, converged_idx, summary_dir)
    threshold = 1e-4;
    nc = numel(converged_idx);
    pair_count = 0;

    for i = 1:nc
        for j = (i+1):nc
            if dist_matrix(i, j) > threshold
                pair_count = pair_count + 1;
                ri = all_results{converged_idx(i)};
                rj = all_results{converged_idx(j)};
                diff_u = ri.u_num_eval - rj.u_num_eval;

                fig = figure('Visible', 'off', 'Position', [100, 100, 800, 600]);
                surf(ri.x_eval, ri.y_eval, diff_u, 'EdgeColor', 'none');
                colorbar;
                title(sprintf('%s - %s  (\\delta_\\infty = %.2e)', ...
                    labels{converged_idx(i)}, labels{converged_idx(j)}, ...
                    dist_matrix(i, j)));
                xlabel('x'); ylabel('y'); zlabel('u_i - u_j');
                view([-37.5, 30]);

                fname = sprintf('diff_surface_%s_vs_%s.png', ...
                    labels{converged_idx(i)}, labels{converged_idx(j)});
                saveas(fig, fullfile(summary_dir, fname));
                close(fig);
            end
        end
    end

    if pair_count == 0
        fprintf('No pairs with delta_inf > %.0e found.\n', threshold);
    else
        fprintf('%d difference surface plot(s) saved.\n', pair_count);
    end
end
```

- [ ] **Step 6: Commit**

```bash
git add research_u0_multisolve/scripts/research_run_many_u0_scan.m
git commit -m "feat: implement post-processing with summary table, distance matrix, and plots"
```

---

### Task 5: Handle solver output directory mapping

**Files:**
- Modify: `research_u0_multisolve/scripts/research_run_many_u0_scan.m`

The solver writes output to its own `output/` directory (e.g., `solve_u0_anchor_monge_ampere_homotopy/output/u0_anchor_monge_ampere_homotopy_paper_example_5_1_multi_u0_sweep_P1_eps0.5/`). We need to verify how the solver constructs output paths for multiple-level runs so our skip logic checks the right location.

- [ ] **Step 1: Read the solver's output directory logic**

Check `single_run_output_dir` and `run_multiple_level_framework` in the solver to find how `run_tag` maps to an output directory for the multiple-level case.

```bash
grep -n 'output_dir\|run_tag\|output_base' solve_u0_anchor_monge_ampere_homotopy/u0_anchor_monge_ampere_multiple_level_demo.m | head -30
```

- [ ] **Step 2: Update skip logic to match actual solver output paths**

Based on the solver's behavior, update `run_one_experiment` so the skip-check path matches reality. The key file to check for is the multiple-level summary CSV, which the solver writes as `u0_anchor_multiple_level_summary.csv` in the output directory.

If the solver uses `fullfile('output', [folder_name '_' run_tag])` relative to its own directory, then:

```matlab
function solver_out = get_solver_output_dir(case_name, run_tag, repo_root)
    folder = ['u0_anchor_monge_ampere_homotopy_' case_name '_' run_tag];
    solver_out = fullfile(repo_root, ...
        'solve_u0_anchor_monge_ampere_homotopy', 'output', folder);
end
```

Add this helper and use it in `run_one_experiment`.

- [ ] **Step 3: Commit**

```bash
git add research_u0_multisolve/scripts/research_run_many_u0_scan.m
git commit -m "fix: align skip logic with actual solver output directory structure"
```

---

### Task 6: Integration test — dry run with minimal config

**Files:**
- Modify: `research_u0_multisolve/scripts/research_run_many_u0_scan.m` (add a test mode)

- [ ] **Step 1: Add a dry-run / test mode to the main function**

Add an optional argument to run with minimal N/p for a quick smoke test:

```matlab
function run_multi_u0_sweep(mode)
%RUN_MULTI_U0_SWEEP Phase 2 multi-u0 sweep for paper_example_5_1.
%
%   run_multi_u0_sweep()        — full sweep (N up to 20, 5 levels)
%   run_multi_u0_sweep('test')  — quick smoke test (N up to 4, 2 levels)

    if nargin < 1, mode = 'full'; end

    % ... (path setup same as before) ...

    if strcmp(mode, 'test')
        ml_opts = struct( ...
            'N_values', [2, 4], ...
            'p_values', [3, 5], ...
            'show_figures', false);
        fprintf('=== TEST MODE: minimal N/p configuration ===\n');
    else
        ml_opts = struct( ...
            'N_values', [4, 8, 12, 16, 20], ...
            'p_values', [3, 5, 7, 9, 11], ...
            'show_figures', false);
    end

    % ... (rest unchanged) ...
end
```

- [ ] **Step 2: Run the smoke test**

In MATLAB:
```matlab
cd research_u0_multisolve/scripts
run_multi_u0_sweep('test')
```

Expected: all 8 candidates run (or fail gracefully), summary CSV and heatmap are generated. Total runtime should be under 5 minutes with N=[2,4].

- [ ] **Step 3: Verify outputs exist**

Check that these files were created:
```
research_u0_multisolve/results/multi_u0_sweep_paper_example_5_1/summary/sweep_summary.csv
research_u0_multisolve/results/multi_u0_sweep_paper_example_5_1/summary/pairwise_distance.csv
research_u0_multisolve/results/multi_u0_sweep_paper_example_5_1/summary/distance_heatmap.png
```

- [ ] **Step 4: Fix any issues found during smoke test**

Address errors, adjust paths, fix API mismatches.

- [ ] **Step 5: Commit**

```bash
git add research_u0_multisolve/scripts/research_run_many_u0_scan.m
git commit -m "feat: add test mode and verify integration"
```

---

### Task 7: Update the comparison skeleton script

**Files:**
- Modify: `research_u0_multisolve/scripts/research_compare_terminal_states.m`

Replace the placeholder with a script that reads the sweep results and re-runs the comparison (useful for re-generating plots without re-running experiments).

- [ ] **Step 1: Replace the skeleton**

```matlab
function research_compare_terminal_states(results_dir)
%RESEARCH_COMPARE_TERMINAL_STATES Re-run post-processing on existing sweep results.
%
%   research_compare_terminal_states()
%   research_compare_terminal_states('/path/to/multi_u0_sweep_paper_example_5_1')

    if nargin < 1
        repo_root = fileparts(fileparts(fileparts(mfilename('fullpath'))));
        results_dir = fullfile(repo_root, 'research_u0_multisolve', ...
            'results', 'multi_u0_sweep_paper_example_5_1');
    end

    summary_file = fullfile(results_dir, 'summary', 'sweep_summary.csv');
    assert(isfile(summary_file), 'Summary file not found: %s', summary_file);

    T = readtable(summary_file);
    fprintf('Loaded %d experiment results.\n', height(T));
    fprintf('Converged: %d / %d\n', sum(T.converged), height(T));

    % Display summary
    disp(T(:, {'u0_label', 'converged', 'final_residual', 'cont_l2_error', 'psd_ratio'}));

    % Display distance matrix
    dist_file = fullfile(results_dir, 'summary', 'pairwise_distance.csv');
    if isfile(dist_file)
        D = readtable(dist_file, 'ReadRowNames', true);
        fprintf('\nPairwise L-inf distance matrix:\n');
        disp(D);

        % Flag candidate different solutions
        dist_vals = table2array(D);
        [row, col] = find(triu(dist_vals > 1e-4, 1));
        if ~isempty(row)
            fprintf('\nCandidate different solutions (delta_inf > 1e-4):\n');
            for k = 1:numel(row)
                fprintf('  %s vs %s: %.2e\n', ...
                    D.Properties.RowNames{row(k)}, ...
                    D.Properties.VariableNames{col(k)}, ...
                    dist_vals(row(k), col(k)));
            end
        else
            fprintf('\nNo candidate pairs with delta_inf > 1e-4.\n');
        end
    end
end
```

- [ ] **Step 2: Commit**

```bash
git add research_u0_multisolve/scripts/research_compare_terminal_states.m
git commit -m "feat: replace comparison skeleton with functional analysis script"
```

---

### Task 8: Run full sweep

**Files:** No code changes — execution only.

- [ ] **Step 1: Clean any test-mode output**

If test-mode results exist, either delete them or use a different results directory for the full run. The skip logic will skip runs if their output already exists, so ensure the full-run directory is clean.

- [ ] **Step 2: Run the full sweep**

In MATLAB:
```matlab
cd research_u0_multisolve/scripts
run_multi_u0_sweep('full')
```

Expected runtime: depends on hardware. 5 levels per candidate, 8 candidates = 40 solver runs total. Monitor the console for progress and any failures.

- [ ] **Step 3: Review results**

```matlab
research_compare_terminal_states()
```

Check:
- How many candidates converged?
- Are there any pairs with $\delta_\infty > 10^{-4}$?
- Does the heatmap show distinct clusters?

- [ ] **Step 4: Commit results**

```bash
git add research_u0_multisolve/results/multi_u0_sweep_paper_example_5_1/summary/
git commit -m "results: Phase 2 multi-u0 sweep on paper_example_5_1"
```
