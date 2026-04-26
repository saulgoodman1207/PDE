function result = phase2_ma_multisolve_demo(opts)
%PHASE2_MA_MULTISOLVE_DEMO Phase 2b disk multi-anchor orchestration demo.
%   result = PHASE2_MA_MULTISOLVE_DEMO(opts) builds the disk basis, selects
%   lambda*, solves the anchor gallery, clusters the final states, and
%   writes the Phase 2b delivery artifacts.
    if nargin < 1
        opts = struct();
    end
    opts = apply_demo_defaults(opts);
    ensure_reference_path();
    t_run = tic;

    B = disk_basis_build(opts.N, opts.M);
    Mat = disk_matrices(B);
    gallery = disk_anchor_gallery(B, Mat);

    parab_neg = find_anchor(gallery, 'parab_neg');
    solver_opts = make_solver_opts(opts);
    sweep_table = disk_lambda_sweep(opts.lambda_grid, parab_neg.U0, B, Mat, solver_opts);
    [lambda_star, lambda_star_source] = select_lambda_star(sweep_table, opts);

    anchor_results = cell(1, numel(gallery));
    for i = 1:numel(gallery)
        anchor = gallery{i};
        solver_result = disk_ma_solver(anchor.U0, anchor.U0, lambda_star, B, Mat, solver_opts);
        anchor_results{i} = package_anchor_result(anchor, solver_result, ...
            lambda_star, B, Mat);
    end

    clusters = disk_branch_cluster(anchor_results, B, Mat, 1e-3);
    clusters = add_writer_cluster_fields(clusters);
    anchor_results = assign_cluster_ids(anchor_results, clusters);

    output_dir = opts.output_dir;
    if ~isfolder(output_dir)
        mkdir(output_dir);
    end

    metadata = struct( ...
        'N', opts.N, ...
        'M', opts.M, ...
        'lambda_star', lambda_star, ...
        'lambda_star_source', lambda_star_source, ...
        'newton_tol', opts.newton.tol, ...
        'max_homotopy_steps', opts.n_steps, ...
        'total_cpu_seconds', toc(t_run), ...
        'git_hash', current_git_hash());

    disk_output_writer(metadata, sweep_table, anchor_results, clusters, output_dir);
    render_accepted_branches(clusters, B, Mat, output_dir);

    result = struct( ...
        'metadata', metadata, ...
        'sweep_table', sweep_table, ...
        'anchor_results', {anchor_results}, ...
        'clusters', {clusters}, ...
        'output_dir', output_dir);
end

function ensure_reference_path()
    demo_dir = fileparts(mfilename('fullpath'));
    disk_root = fileparts(demo_dir);
    worktree_root = fileparts(disk_root);
    liwang_dir = fullfile(worktree_root, 'research_u0_multisolve', 'liwang_reference');
    if isfolder(liwang_dir) ...
            && ~(helper_from_reference('r_jacobi', liwang_dir) ...
                 && helper_from_reference('gauss', liwang_dir))
        addpath(liwang_dir, '-begin');
    end
end

function tf = helper_from_reference(helper_name, liwang_dir)
    helper_path = which(helper_name);
    if isempty(helper_path)
        tf = false;
        return;
    end

    reference_prefix = lower(strrep([liwang_dir filesep], '\', '/'));
    helper_path = lower(strrep(helper_path, '\', '/'));
    tf = startsWith(helper_path, reference_prefix);
end

function opts = apply_demo_defaults(opts)
    timestamp = char(datetime('now', 'Format', 'yyyyMMdd_HHmmss'));
    defaults = struct( ...
        'N', 20, ...
        'M', 20, ...
        'lambda_grid', [0.1, 0.3, 1, 3, 6, 10, 14, 20], ...
        'lambda_star_override', [], ...
        'output_dir', fullfile('output', 'disk_phase2b_multisolve', timestamp), ...
        'newton', struct('tol', 1e-10, 'max_iter', 25), ...
        't_start', 1.0, ...
        't_end', 0.0, ...
        'n_steps', 20, ...
        'max_halvings', 6);
    opts = apply_defaults(opts, defaults);
    if ~isfield(opts, 'newton') || isempty(opts.newton)
        opts.newton = defaults.newton;
    else
        opts.newton = apply_defaults(opts.newton, defaults.newton);
    end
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

function solver_opts = make_solver_opts(opts)
    solver_opts = struct( ...
        't_start', opts.t_start, ...
        't_end', opts.t_end, ...
        'n_steps', opts.n_steps, ...
        'max_halvings', opts.max_halvings, ...
        'newton', opts.newton);
end

function anchor = find_anchor(gallery, label)
    for i = 1:numel(gallery)
        if strcmp(gallery{i}.label, label)
            anchor = gallery{i};
            return;
        end
    end
    error('phase2_ma_multisolve_demo:missingAnchor', ...
        'Anchor %s was not found in disk_anchor_gallery.', label);
end

function [lambda_star, source] = select_lambda_star(sweep_table, opts)
    if ~isempty(opts.lambda_star_override)
        lambda_star = opts.lambda_star_override;
        source = 'override';
        return;
    end

    star_idx = find(sweep_table.lambda_star, 1, 'first');
    if isempty(star_idx)
        error('phase2_ma_multisolve_demo:noLambdaStar', ...
            'No lambda_star row was selected by disk_lambda_sweep.');
    end
    lambda_star = sweep_table.lambda(star_idx);
    source = 'sweep';
end

function anchor_result = package_anchor_result(anchor, solver_result, lambda_star, B, Mat)
    final_residual = NaN;
    if isfield(solver_result, 'residual_history') && ~isempty(solver_result.residual_history)
        final_residual = solver_result.residual_history(end);
    end
    grid_residual_inf = NaN;
    if isfield(solver_result, 'U_final') && ~isempty(solver_result.U_final)
        [~, R_grid] = disk_ma_residual(solver_result.U_final, 0.0, ...
            anchor.U0, lambda_star, B, Mat);
        grid_residual_inf = max(abs(R_grid));
    end

    cv = disk_convexity_check(solver_result.U_final, Mat);
    l2_norm = disk_l2_distance(solver_result.U_final, ...
        zeros(size(solver_result.U_final)), B, Mat);
    symmetry = disk_symmetry_class(solver_result.U_final, B);

    failure_reason = '';
    if ~solver_result.success
        failure_reason = get_field_or(solver_result, 'reason', 'solver failed');
    end
    failure_newton_reason = get_field_or(solver_result, 'failure_newton_reason', '');
    failure_jacobian_rcond = get_field_or(solver_result, 'failure_jacobian_rcond', NaN);
    failure_jacobian_cond_est = get_field_or(solver_result, 'failure_jacobian_cond_est', NaN);

    history = package_history(solver_result, lambda_star, l2_norm, cv);
    anchor_result = struct( ...
        'label', anchor.label, ...
        'success', solver_result.success, ...
        'U_final', solver_result.U_final, ...
        'final_residual', final_residual, ...
        'grid_residual_inf', grid_residual_inf, ...
        'l2_norm', l2_norm, ...
        'min_hessian_eig', cv.min_eig, ...
        'symmetry', symmetry, ...
        'cluster_id', 0, ...
        'failure_reason', failure_reason, ...
        'failure_newton_reason', failure_newton_reason, ...
        'failure_jacobian_rcond', failure_jacobian_rcond, ...
        'failure_jacobian_cond_est', failure_jacobian_cond_est, ...
        'history', history);
end

function history = package_history(solver_result, lambda_star, l2_norm, cv)
    t_values = get_field_or(solver_result, 't_values', zeros(0, 1));
    residuals = get_field_or(solver_result, 'residual_history', zeros(0, 1));
    newton_iters = get_field_or(solver_result, 'newton_iters', zeros(0, 1));
    newton_reasons = get_field_or(solver_result, 'newton_reasons', {});
    jacobian_rconds = get_field_or(solver_result, 'jacobian_rcond_history', zeros(0, 1));
    jacobian_cond_ests = get_field_or(solver_result, 'jacobian_cond_est_history', zeros(0, 1));
    n = max([numel(t_values), numel(residuals), numel(newton_iters), ...
        numel(newton_reasons), numel(jacobian_rconds), numel(jacobian_cond_ests)]);

    history = struct( ...
        'lambda', repmat(lambda_star, n, 1), ...
        't', pad_column(t_values, n), ...
        'residual', pad_column(residuals, n), ...
        'newton_iters', pad_column(newton_iters, n), ...
        'newton_reason', {pad_text_column(newton_reasons, n)}, ...
        'jacobian_rcond', pad_column(jacobian_rconds, n), ...
        'jacobian_cond_est', pad_column(jacobian_cond_ests, n), ...
        'l2_norm_at_t', repmat(l2_norm, n, 1), ...
        'min_hessian_eig_at_t', repmat(cv.min_eig, n, 1), ...
        'max_hessian_eig_at_t', repmat(cv.max_eig, n, 1), ...
        'indef_ratio_at_t', repmat(cv.indef_ratio, n, 1));
end

function values = pad_column(values, n)
    values = values(:);
    if numel(values) < n
        values(end+1:n, 1) = NaN;
    end
end

function values = pad_text_column(values, n)
    if isstring(values)
        values = cellstr(values(:));
    elseif ischar(values)
        values = {values};
    else
        values = values(:);
    end
    if numel(values) < n
        values(end+1:n, 1) = {''};
    end
end

function clusters = add_writer_cluster_fields(clusters)
    for i = 1:numel(clusters)
        clusters{i}.cluster_id = i;
        clusters{i}.l2_norm_rep = clusters{i}.l2_norm;
        clusters{i}.min_hessian_eig_rep = clusters{i}.convexity.min_eig;
        clusters{i}.grid_residual_inf_rep = get_field_or(clusters{i}, ...
            'grid_residual_inf', NaN);
    end
end

function anchor_results = assign_cluster_ids(anchor_results, clusters)
    for c = 1:numel(clusters)
        members = clusters{c}.member_anchors;
        for i = 1:numel(anchor_results)
            if any(strcmp(members, anchor_results{i}.label))
                anchor_results{i}.cluster_id = clusters{c}.cluster_id;
            end
        end
    end
end

function render_accepted_branches(clusters, B, Mat, output_dir)
    for i = 1:numel(clusters)
        if clusters{i}.accepted
            output_path = fullfile(output_dir, sprintf('branch_%d.png', clusters{i}.cluster_id));
            disk_polar_plot(clusters{i}.representative_U, B, Mat, output_path);
        end
    end
end

function value = get_field_or(s, name, fallback)
    if isstruct(s) && isfield(s, name)
        value = s.(name);
    else
        value = fallback;
    end
end

function hash = current_git_hash()
    hash = 'unknown';
    [status, out] = system('git rev-parse --short HEAD');
    if status == 0
        hash = strtrim(out);
    end
end
