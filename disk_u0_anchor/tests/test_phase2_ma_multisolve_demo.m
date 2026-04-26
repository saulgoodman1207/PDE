function tests = test_phase2_ma_multisolve_demo()
    tests = functiontests(localfunctions);
end

function test_phase2_ma_multisolve_demo_writes_phase2b_artifacts(tc)
    output_dir = tempname;
    cleanup = onCleanup(@() cleanup_dir(output_dir));

    opts = struct( ...
        'N', 10, ...
        'M', 3, ...
        'lambda_grid', [0.1, 0.5, 1.0], ...
        'lambda_star_override', 0.1, ...
        'output_dir', output_dir, ...
        'newton', struct('tol', 1e-8, 'max_iter', 20), ...
        't_start', 1.0, ...
        't_end', 0.0, ...
        'n_steps', 6, ...
        'max_halvings', 4);

    result = phase2_ma_multisolve_demo(opts);

    verifyTrue(tc, isstruct(result));
    verifyTrue(tc, isfield(result, 'metadata'));
    verifyTrue(tc, isfield(result, 'sweep_table'));
    verifyTrue(tc, isfield(result, 'anchor_results'));
    verifyTrue(tc, isfield(result, 'clusters'));
    verifyTrue(tc, isfield(result, 'output_dir'));
    verifyEqual(tc, result.output_dir, output_dir);
    verifyEqual(tc, numel(result.anchor_results), 6);
    verifyEqual(tc, result.metadata.lambda_star, 0.1);
    verifyEqual(tc, result.metadata.lambda_star_source, 'override');

    expected_anchor_fields = {'label', 'success', 'U_final', 'final_residual', ...
        'grid_residual_inf', 'l2_norm', 'min_hessian_eig', 'symmetry', ...
        'cluster_id', 'failure_reason', 'history'};
    for i = 1:numel(result.anchor_results)
        for j = 1:numel(expected_anchor_fields)
            verifyTrue(tc, isfield(result.anchor_results{i}, expected_anchor_fields{j}), ...
                sprintf('anchor %d missing field %s', i, expected_anchor_fields{j}));
        end
    end

    verifyGreaterThanOrEqual(tc, numel(result.clusters), 1);
    expected_cluster_fields = {'cluster_id', 'member_anchors', 'l2_norm_rep', ...
        'min_hessian_eig_rep', 'grid_residual_inf_rep', 'grid_verified', ...
        'symmetry', 'accepted'};
    for i = 1:numel(result.clusters)
        for j = 1:numel(expected_cluster_fields)
            verifyTrue(tc, isfield(result.clusters{i}, expected_cluster_fields{j}), ...
                sprintf('cluster %d missing field %s', i, expected_cluster_fields{j}));
        end
    end
    summary_path = fullfile(output_dir, 'summary.md');
    verifyTrue(tc, isfile(summary_path));
    verifyTrue(tc, isfile(fullfile(output_dir, 'history.csv')));
    verifyTrue(tc, isfile(fullfile(output_dir, 'lambda_sweep.png')));
    summary_text = fileread(summary_path);
    verifyNotEmpty(tc, strfind(summary_text, 'Phase 2b acceptance'));
end

function test_phase2_ma_multisolve_demo_renders_only_accepted_branch_images(tc)
    output_dir = tempname;
    cleanup = onCleanup(@() cleanup_dir(output_dir));

    opts = struct( ...
        'N', 10, ...
        'M', 3, ...
        'lambda_grid', [0.1, 0.5, 1.0], ...
        'lambda_star_override', 0.5, ...
        'output_dir', output_dir, ...
        'newton', struct('tol', 1e-8, 'max_iter', 20), ...
        't_start', 1.0, ...
        't_end', 0.0, ...
        'n_steps', 6, ...
        'max_halvings', 4);

    result = phase2_ma_multisolve_demo(opts);
    accepted = cellfun(@(c) logical(c.accepted), result.clusters);

    verifyTrue(tc, isfile(fullfile(output_dir, 'summary.md')));
    verifyTrue(tc, isfile(fullfile(output_dir, 'history.csv')));
    verifyTrue(tc, isfile(fullfile(output_dir, 'lambda_sweep.png')));
    branch_files = dir(fullfile(output_dir, 'branch_*.png'));
    verifyEqual(tc, numel(branch_files), sum(accepted));

    if ~any(accepted)
        return;
    end

    accepted_idx = find(accepted);
    for i = 1:numel(accepted_idx)
        cluster = result.clusters{accepted_idx(i)};
        image_path = fullfile(output_dir, sprintf('branch_%d.png', cluster.cluster_id));
        verifyTrue(tc, isfile(image_path), ...
            sprintf('missing branch image for cluster %d', cluster.cluster_id));
        image_info = dir(image_path);
        verifyGreaterThan(tc, image_info.bytes, 0, ...
            sprintf('empty branch image for cluster %d', cluster.cluster_id));
    end
end

function test_phase2_ma_multisolve_demo_bootstraps_reference_path(tc)
    old_path = path;
    restore = onCleanup(@() path(old_path));

    here = fileparts(mfilename('fullpath'));
    worktree_root = fileparts(fileparts(here));
    liwang_dir = fullfile(worktree_root, 'research_u0_multisolve', 'liwang_reference');
    rmpath(liwang_dir);

    output_dir = tempname;
    cleanup = onCleanup(@() cleanup_dir(output_dir));

    opts = struct( ...
        'N', 4, ...
        'M', 1, ...
        'lambda_grid', 0.1, ...
        'lambda_star_override', 0.1, ...
        'output_dir', output_dir, ...
        'newton', struct('tol', 1e-8, 'max_iter', 3), ...
        't_start', 1.0, ...
        't_end', 0.0, ...
        'n_steps', 1, ...
        'max_halvings', 1);

    result = phase2_ma_multisolve_demo(opts);

    verifyTrue(tc, isstruct(result));
    verifyTrue(tc, isfield(result, 'metadata'));
    verifyEqual(tc, result.metadata.lambda_star, 0.1);
    verifyTrue(tc, helper_from_reference('r_jacobi', liwang_dir));
    verifyTrue(tc, helper_from_reference('gauss', liwang_dir));
    verifyTrue(tc, isfile(fullfile(output_dir, 'summary.md')));
end

function cleanup_dir(path)
    if isfolder(path)
        rmdir(path, 's');
    end
end

function tf = helper_from_reference(helper_name, liwang_dir)
    helper_path = which(helper_name);
    reference_prefix = lower(strrep([liwang_dir filesep], '\', '/'));
    helper_path = lower(strrep(helper_path, '\', '/'));
    tf = startsWith(helper_path, reference_prefix);
end
