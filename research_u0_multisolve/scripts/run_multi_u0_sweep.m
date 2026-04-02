function run_multi_u0_sweep(mode)
%RUN_MULTI_U0_SWEEP  Batch multi-u0 anchor sweep for Monge-Ampere homotopy.
%
%   run_multi_u0_sweep()          % full sweep (default)
%   run_multi_u0_sweep('test')    % quick test with small grids
%   run_multi_u0_sweep('full')    % full sweep
%
% Runs the solver u0_anchor_monge_ampere_multiple_level_demo for 8
% different u0 anchor candidates on the paper_example_5_1 test case,
% collects diagnostics, and produces comparison outputs.

    if nargin < 1, mode = 'full'; end

    % ---- path setup ----
    script_dir = fileparts(mfilename('fullpath'));
    scripts_dir = fileparts(script_dir);          % research_u0_multisolve
    repo_root = fileparts(scripts_dir);           % scodex root

    solver_dir = fullfile(repo_root, 'solve_u0_anchor_monge_ampere_homotopy');
    assert(isfolder(solver_dir), 'Solver directory not found: %s', solver_dir);
    addpath(solver_dir);

    % ---- problem definition ----
    case_name = 'paper_example_5_1';
    g = @(x,y) exp((x.^2 + y.^2)/2);
    f = @(x,y) (1 + x.^2 + y.^2) .* exp(x.^2 + y.^2);

    % ---- mode-dependent parameters ----
    if strcmpi(mode, 'test')
        ml_opts.N_values = [2, 4];
        ml_opts.p_values = [3, 5];
        fprintf('=== TEST MODE ===\n');
    else
        ml_opts.N_values = [4, 8, 12, 16, 20];
        ml_opts.p_values = [3, 5, 7, 9, 11];
        fprintf('=== FULL MODE ===\n');
    end
    ml_opts.show_figures = false;

    % ---- results directory ----
    results_root = fullfile(repo_root, 'research_u0_multisolve', 'results', ...
        ['multi_u0_sweep_' case_name]);

    % ---- build initial u0 family (baseline data not yet available) ----
    [labels, u0_funs] = build_u0_family(g, f, [], []);

    fprintf('Candidates: %d\n', numel(labels));
    for k = 1:numel(labels)
        fprintf('  %d. %s\n', k, labels{k});
    end

    % ---- run all experiments ----
    all_results = run_all_experiments(case_name, labels, u0_funs, ...
        ml_opts, results_root, repo_root);

    % ---- post-processing ----
    summary_dir = fullfile(results_root, 'summary');
    run_postprocessing(all_results, labels, summary_dir);

    fprintf('\n=== Sweep complete. Summary written to %s ===\n', summary_dir);
end

% =========================================================================
%  BUILD U0 FAMILY
% =========================================================================
function [labels, u0_funs] = build_u0_family(g, f, baseline_u0_eval, eval_grid)
%BUILD_U0_FAMILY  Define 8 u0 anchor candidates.

    bubble = @(x,y) x.*(1-x) .* y.*(1-y);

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

    % 1. baseline — uses default Poisson anchor
    u0_funs{1} = [];

    % 2. P1_eps0.5
    u0_funs{2} = @(x,y) g(x,y) + 0.5 * bubble(x,y) .* (x.^2 + y.^2);

    % 3. P1_eps1.0
    u0_funs{3} = @(x,y) g(x,y) + 1.0 * bubble(x,y) .* (x.^2 + y.^2);

    % 4. P3_center
    u0_funs{4} = @(x,y) g(x,y) + 0.2 * bubble(x,y) .* ...
        exp(-20*((x-0.5).^2 + (y-0.5).^2));

    % 5. P4_flip  (needs baseline data)
    if isempty(baseline_u0_eval)
        u0_funs{5} = [];
    else
        flip_vals = -baseline_u0_eval + 2*g(eval_grid.x, eval_grid.y);
        u0_funs{5} = make_interpolant(eval_grid, flip_vals);
    end

    % 6. S1_alpha0.5  (needs baseline data)
    if isempty(baseline_u0_eval)
        u0_funs{6} = [];
    else
        g_eval = g(eval_grid.x, eval_grid.y);
        s1_05_vals = g_eval + 0.5*(baseline_u0_eval - g_eval);
        u0_funs{6} = make_interpolant(eval_grid, s1_05_vals);
    end

    % 7. S1_alpha2.0  (needs baseline data)
    if isempty(baseline_u0_eval)
        u0_funs{7} = [];
    else
        g_eval = g(eval_grid.x, eval_grid.y);
        s1_20_vals = g_eval + 2.0*(baseline_u0_eval - g_eval);
        u0_funs{7} = make_interpolant(eval_grid, s1_20_vals);
    end

    % 8. S3_separable
    u0_funs{8} = build_s3_separable(g, f);
end

% =========================================================================
%  BUILD S3 SEPARABLE ANCHOR
% =========================================================================
function u0_fun = build_s3_separable(g, f)
%BUILD_S3_SEPARABLE  1D-split anchor: phi(x) + psi(y) + boundary correction.

    n = 1000;
    h = 1 / (n + 1);
    x_int = linspace(h, 1 - h, n)';
    y_int = x_int;

    % phi''(x) = sqrt(f(x, 0.5)),  phi(0)=g(0,0.5), phi(1)=g(1,0.5)
    rhs_phi = sqrt(f(x_int, 0.5*ones(n,1)));
    bc_phi = [g(0, 0.5), g(1, 0.5)];
    phi_int = solve_1d_bvp(rhs_phi, bc_phi, h, n);
    phi_full = [bc_phi(1); phi_int; bc_phi(2)];
    x_full = [0; x_int; 1];
    phi_interp = griddedInterpolant(x_full, phi_full, 'spline');

    % evaluate phi at 0.5 for psi BCs
    phi_half = phi_interp(0.5);

    % psi''(y) = sqrt(f(0.5, y)),  psi(0)=g(0.5,0)-phi(0.5), psi(1)=g(0.5,1)-phi(0.5)
    rhs_psi = sqrt(f(0.5*ones(n,1), y_int));
    bc_psi = [g(0.5, 0) - phi_half, g(0.5, 1) - phi_half];
    psi_int = solve_1d_bvp(rhs_psi, bc_psi, h, n);
    psi_full = [bc_psi(1); psi_int; bc_psi(2)];
    y_full = [0; y_int; 1];
    psi_interp = griddedInterpolant(y_full, psi_full, 'spline');

    u0_fun = @(x,y) s3_eval(x, y, phi_interp, psi_interp, g);
end

% =========================================================================
%  S3 EVALUATION (with bilinear boundary correction)
% =========================================================================
function val = s3_eval(x, y, phi_interp, psi_interp, g)
%S3_EVAL  phi(x) + psi(y) + bilinear correction so BCs match g exactly.
    raw = phi_interp(x) + psi_interp(y);

    % boundary values of raw at the four corners and edges
    % correction = g(x,y) - raw(x,y) interpolated bilinearly from boundary
    % At edges: raw matches g along x=0.5 line and y=0.5 line by construction
    % but not at general boundary points. Use bilinear correction:
    %   c(x,y) = (1-x)*[g(0,y) - raw(0,y)] + x*[g(1,y) - raw(1,y)]
    %          + (1-y)*[g(x,0) - raw(x,0)] + y*[g(x,1) - raw(x,1)]
    %          - (1-x)*(1-y)*[g(0,0)-raw(0,0)] - (1-x)*y*[g(0,1)-raw(0,1)]
    %          - x*(1-y)*[g(1,0)-raw(1,0)] - x*y*[g(1,1)-raw(1,1)]
    raw_x0 = phi_interp(zeros(size(y))) + psi_interp(y);
    raw_x1 = phi_interp(ones(size(y)))  + psi_interp(y);
    raw_y0 = phi_interp(x) + psi_interp(zeros(size(x)));
    raw_y1 = phi_interp(x) + psi_interp(ones(size(x)));

    raw_00 = phi_interp(0) + psi_interp(0);
    raw_01 = phi_interp(0) + psi_interp(1);
    raw_10 = phi_interp(1) + psi_interp(0);
    raw_11 = phi_interp(1) + psi_interp(1);

    corr = (1-x).*(g(zeros(size(x)),y) - raw_x0) ...
         + x.*(g(ones(size(x)),y) - raw_x1) ...
         + (1-y).*(g(x,zeros(size(y))) - raw_y0) ...
         + y.*(g(x,ones(size(y))) - raw_y1) ...
         - (1-x).*(1-y).*(g(0,0) - raw_00) ...
         - (1-x).*y.*(g(0,1) - raw_01) ...
         - x.*(1-y).*(g(1,0) - raw_10) ...
         - x.*y.*(g(1,1) - raw_11);

    val = raw + corr;
end

% =========================================================================
%  SOLVE 1D BVP  u'' = rhs,  u(0) = bc(1),  u(1) = bc(2)
% =========================================================================
function u = solve_1d_bvp(rhs, bc, h, n)
    % Tridiagonal finite-difference matrix for u'' on n interior points
    e = ones(n, 1);
    A = spdiags([e, -2*e, e], [-1, 0, 1], n, n) / h^2;

    % right-hand side with boundary conditions
    b = rhs;
    b(1)   = b(1)   - bc(1) / h^2;
    b(end) = b(end) - bc(2) / h^2;

    u = A \ b;
end

% =========================================================================
%  RUN ALL EXPERIMENTS
% =========================================================================
function all_results = run_all_experiments(case_name, labels, u0_funs, ...
    ml_opts, results_root, repo_root)

    n_candidates = numel(labels);
    all_results = cell(n_candidates, 1);

    % ---- 1. Run baseline first ----
    fprintf('\n========== Running baseline (1/%d) ==========\n', n_candidates);
    all_results{1} = run_one_experiment(case_name, labels{1}, u0_funs{1}, ...
        ml_opts, repo_root, results_root);

    % ---- 2. Extract baseline u0 and rebuild family ----
    baseline_u0_eval = [];
    eval_grid = [];

    if all_results{1}.success && ~isempty(all_results{1}.u_num_eval)
        % u0_eval is the same across levels; take from level 1
        if isfield(all_results{1}, 'u0_eval') && ~isempty(all_results{1}.u0_eval)
            baseline_u0_eval = all_results{1}.u0_eval;
        end
        eval_grid.x = all_results{1}.x_eval;
        eval_grid.y = all_results{1}.y_eval;
    end

    if ~isempty(baseline_u0_eval)
        fprintf('Baseline u0 extracted. Rebuilding u0 family with baseline data.\n');
        g = @(x,y) exp((x.^2 + y.^2)/2);
        f = @(x,y) (1 + x.^2 + y.^2) .* exp(x.^2 + y.^2);
        [labels, u0_funs] = build_u0_family(g, f, baseline_u0_eval, eval_grid);
    else
        fprintf('WARNING: baseline u0 not available; P4/S1 candidates will be skipped.\n');
    end

    % ---- 3. Run remaining candidates ----
    for k = 2:n_candidates
        fprintf('\n========== Running %s (%d/%d) ==========\n', ...
            labels{k}, k, n_candidates);

        if isempty(u0_funs{k}) && any(strcmp(labels{k}, {'P4_flip','S1_alpha0.5','S1_alpha2.0'}))
            fprintf('  Skipping %s: requires baseline data not available.\n', labels{k});
            all_results{k} = make_skip_result(labels{k}, 'baseline_data_unavailable');
            continue;
        end

        all_results{k} = run_one_experiment(case_name, labels{k}, u0_funs{k}, ...
            ml_opts, repo_root, results_root);
    end
end

% =========================================================================
%  RUN ONE EXPERIMENT
% =========================================================================
function result_info = run_one_experiment(case_name, label, u0_fun, ...
    ml_opts, repo_root, results_root)

    solver_base = fullfile(repo_root, 'solve_u0_anchor_monge_ampere_homotopy');
    expected_dir = fullfile(solver_base, 'output', ...
        ['u0_anchor_monge_ampere_multiple_level_' case_name '_multi_u0_sweep_' label]);

    % ---- skip if already completed ----
    summary_file = fullfile(expected_dir, 'u0_anchor_multiple_level_summary.csv');
    mat_file = fullfile(expected_dir, 'sweep_result.mat');
    if isfile(summary_file)
        fprintf('  SKIP: %s already has results at\n    %s\n', label, expected_dir);
        if isfile(mat_file)
            d = load(mat_file);
            result_info = make_skip_result(label, '');
            result_info.success = d.success;
            result_info.u_num_eval = d.u_num_eval;
            result_info.u0_eval = d.u0_eval;
            result_info.x_eval = d.x_eval;
            result_info.y_eval = d.y_eval;
            result_info.output_dir = expected_dir;
        else
            result_info = make_skip_result(label, 'already_completed_no_mat');
        end
        return;
    end

    % ---- build solver options ----
    opts = struct();
    opts.N_values = ml_opts.N_values;
    opts.p_values = ml_opts.p_values;
    opts.show_figures = ml_opts.show_figures;
    opts.run_tag = ['multi_u0_sweep_' label];

    if ~isempty(u0_fun)
        % if it is a griddedInterpolant, wrap it
        if isa(u0_fun, 'griddedInterpolant')
            opts.u0_fun = @(x,y) u0_fun(x,y);
        else
            opts.u0_fun = u0_fun;
        end
        opts.anchor_label = label;
    end

    % ---- cd to solver directory so output lands there ----
    old_dir = pwd;
    cd(solver_base);

    try
        fprintf('  Calling solver for %s ...\n', label);
        output = u0_anchor_monge_ampere_multiple_level_demo(case_name, opts);
        cd(old_dir);
    catch ME
        cd(old_dir);
        msg = sprintf('%s: %s', ME.identifier, ME.message);
        fprintf('  ERROR running %s: %s\n', label, msg);

        % write to failure log
        if ~isfolder(results_root), mkdir(results_root); end
        fid = fopen(fullfile(results_root, 'failure_log.txt'), 'a');
        if fid > 0
            fprintf(fid, '%s | %s | %s\n', datestr(now), label, msg);
            fclose(fid);
        end

        result_info = make_failure_result(label, msg);
        return;
    end

    % ---- extract diagnostics from last level ----
    last = output.level_results{end};
    first = output.level_results{1};

    result_info = struct();
    result_info.label = label;
    result_info.success = last.success;
    result_info.failure_reason = '';
    if isfield(last, 'failure_reason') && ~isempty(last.failure_reason)
        result_info.failure_reason = last.failure_reason;
    end

    if last.success
        result_info.final_t = last.t_values(end);
        result_info.final_residual = last.residual_history(end);
        result_info.cont_l2_error = last.cont_l2_error(end);
        result_info.psd_ratio = last.hessian_psd_ratio(end);
        result_info.lambda_min = last.hessian_lambda_min(end);
        result_info.cond_J = last.jacobian_cond(end);
    else
        result_info.final_t = NaN;
        result_info.final_residual = NaN;
        result_info.cont_l2_error = NaN;
        result_info.psd_ratio = NaN;
        result_info.lambda_min = NaN;
        result_info.cond_J = NaN;
    end

    % solution and anchor arrays (from first level for u0, last level for u_num)
    result_info.u_num_eval = last.u_num_eval;
    result_info.x_eval = last.x_eval;
    result_info.y_eval = last.y_eval;

    if isfield(first, 'u0_eval')
        result_info.u0_eval = first.u0_eval;
    else
        result_info.u0_eval = [];
    end

    result_info.output_dir = output.output_dir;

    % Save key arrays to .mat for skip-path recovery
    mat_file = fullfile(expected_dir, 'sweep_result.mat');
    sweep_data = struct('u_num_eval', result_info.u_num_eval, ...
        'u0_eval', result_info.u0_eval, ...
        'x_eval', result_info.x_eval, 'y_eval', result_info.y_eval, ...
        'success', result_info.success);
    save(mat_file, '-struct', 'sweep_data');

    fprintf('  Done: %s | success=%d | L2=%.3e\n', label, last.success, ...
        result_info.cont_l2_error);
end

% =========================================================================
%  POST-PROCESSING
% =========================================================================
function run_postprocessing(all_results, labels, summary_dir)
    if ~isfolder(summary_dir), mkdir(summary_dir); end

    write_summary_table(all_results, labels, summary_dir);

    [D, conv_labels, conv_idx] = compute_pairwise_distances(all_results, labels);

    if ~isempty(D)
        write_distance_csv(D, conv_labels, summary_dir);
        plot_distance_heatmap(D, conv_labels, summary_dir);
        plot_diff_surfaces(all_results, conv_idx, D, conv_labels, summary_dir);
    else
        fprintf('No converged pairs with solution data; skipping distance analysis.\n');
    end
end

% ---- summary table ----
function write_summary_table(all_results, labels, summary_dir)
    fpath = fullfile(summary_dir, 'multi_u0_sweep_summary.csv');
    fid = fopen(fpath, 'w');
    fprintf(fid, 'u0_label,converged,final_t,final_residual,cont_l2_error,psd_ratio,lambda_min,cond_J,failure_type\n');
    for k = 1:numel(labels)
        r = all_results{k};
        if isempty(r), continue; end
        fprintf(fid, '%s,%d,%.6e,%.6e,%.6e,%.6e,%.6e,%.6e,%s\n', ...
            r.label, r.success, r.final_t, r.final_residual, ...
            r.cont_l2_error, r.psd_ratio, r.lambda_min, r.cond_J, ...
            r.failure_reason);
    end
    fclose(fid);
    fprintf('Summary table written to %s\n', fpath);
end

% ---- pairwise distances ----
function [D, conv_labels, conv_idx] = compute_pairwise_distances(all_results, labels)
    % find converged results with solution data
    conv_idx = [];
    for k = 1:numel(all_results)
        r = all_results{k};
        if ~isempty(r) && r.success && ~isempty(r.u_num_eval)
            conv_idx(end+1) = k; %#ok<AGROW>
        end
    end

    n = numel(conv_idx);
    conv_labels = labels(conv_idx);
    D = zeros(n, n);

    for i = 1:n
        for j = i+1:n
            delta = all_results{conv_idx(i)}.u_num_eval - ...
                    all_results{conv_idx(j)}.u_num_eval;
            D(i,j) = max(abs(delta(:)));
            D(j,i) = D(i,j);
        end
    end
end

% ---- write distance CSV ----
function write_distance_csv(D, conv_labels, summary_dir)
    fpath = fullfile(summary_dir, 'pairwise_distance_linf.csv');
    fid = fopen(fpath, 'w');
    % header
    fprintf(fid, 'u0_label');
    for j = 1:numel(conv_labels)
        fprintf(fid, ',%s', conv_labels{j});
    end
    fprintf(fid, '\n');
    % rows
    for i = 1:numel(conv_labels)
        fprintf(fid, '%s', conv_labels{i});
        for j = 1:numel(conv_labels)
            fprintf(fid, ',%.6e', D(i,j));
        end
        fprintf(fid, '\n');
    end
    fclose(fid);
    fprintf('Distance matrix written to %s\n', fpath);
end

% ---- distance heatmap ----
function plot_distance_heatmap(D, conv_labels, summary_dir)
    n = size(D, 1);
    D_plot = D;
    D_plot(1:n+1:end) = NaN;   % diagonal to NaN

    % use log10 for better color range (avoid log10(0))
    D_log = D_plot;
    D_log(D_plot > 0) = log10(D_plot(D_plot > 0));
    D_log(D_plot == 0 & ~isnan(D_plot)) = NaN;

    fig = figure('Visible', 'off', 'Position', [100, 100, 800, 700]);
    imagesc(D_log);
    colormap(parula);
    cb = colorbar;
    cb.Label.String = 'log_{10}(L^\infty distance)';
    set(gca, 'XTick', 1:n, 'XTickLabel', conv_labels, 'XTickLabelRotation', 45);
    set(gca, 'YTick', 1:n, 'YTickLabel', conv_labels);
    title('Pairwise L^\infty distance between terminal solutions');

    % annotate cells
    for i = 1:n
        for j = 1:n
            if i ~= j
                txt = sprintf('%.1e', D(i,j));
                text(j, i, txt, 'HorizontalAlignment', 'center', ...
                    'FontSize', 7, 'Color', 'w');
            end
        end
    end

    saveas(fig, fullfile(summary_dir, 'pairwise_distance_heatmap.png'));
    close(fig);
    fprintf('Distance heatmap saved.\n');
end

% ---- difference surfaces ----
function plot_diff_surfaces(all_results, conv_idx, D, conv_labels, summary_dir)
    n = numel(conv_idx);
    diff_dir = fullfile(summary_dir, 'diff_surfaces');

    pairs_plotted = 0;
    for i = 1:n
        for j = i+1:n
            if D(i,j) > 1e-4
                if ~isfolder(diff_dir), mkdir(diff_dir); end

                ri = all_results{conv_idx(i)};
                rj = all_results{conv_idx(j)};
                diff_u = ri.u_num_eval - rj.u_num_eval;

                fig = figure('Visible', 'off', 'Position', [100, 100, 700, 500]);
                surf(ri.x_eval, ri.y_eval, diff_u, 'EdgeColor', 'none');
                xlabel('x'); ylabel('y'); zlabel('u_i - u_j');
                title(sprintf('%s minus %s  (L^\\infty = %.2e)', ...
                    conv_labels{i}, conv_labels{j}, D(i,j)));
                colorbar;
                view(135, 30);

                fname = sprintf('diff_%s_vs_%s.png', conv_labels{i}, conv_labels{j});
                saveas(fig, fullfile(diff_dir, fname));
                close(fig);
                pairs_plotted = pairs_plotted + 1;
            end
        end
    end
    fprintf('Plotted %d difference surface(s).\n', pairs_plotted);
end

% =========================================================================
%  HELPER: failure result
% =========================================================================
function r = make_failure_result(label, msg)
    r = struct();
    r.label = label;
    r.success = false;
    r.failure_reason = msg;
    r.final_t = NaN;
    r.final_residual = NaN;
    r.cont_l2_error = NaN;
    r.psd_ratio = NaN;
    r.lambda_min = NaN;
    r.cond_J = NaN;
    r.u_num_eval = [];
    r.x_eval = [];
    r.y_eval = [];
    r.u0_eval = [];
    r.output_dir = '';
end

% =========================================================================
%  HELPER: skip result
% =========================================================================
function r = make_skip_result(label, reason)
    r = make_failure_result(label, reason);
end

% =========================================================================
%  HELPER: build interpolant from grid data (convention-agnostic)
% =========================================================================
function fun = make_interpolant(eval_grid, vals)
%MAKE_INTERPOLANT  Wrap grid values into a function handle via scatteredInterpolant.
%   Works regardless of whether the grid is meshgrid or ndgrid.
    F = scatteredInterpolant(eval_grid.x(:), eval_grid.y(:), vals(:), 'natural', 'linear');
    fun = @(x, y) reshape(F(x(:), y(:)), size(x));
end
