function tests = test_disk_lambda_sweep()
    tests = functiontests(localfunctions);
end

function test_returns_table_with_expected_columns(tc)
    N = 10; M = 3;
    B   = disk_basis_build(N, M);
    Mat = disk_matrices(B);
    gallery = disk_anchor_gallery(B, Mat);
    pn = gallery{2};
    lambda_grid = [0.1, 0.5];
    opts = struct( ...
        't_start', 1.0, 't_end', 0.0, 'n_steps', 4, 'max_halvings', 4, ...
        'newton', struct('tol', 1e-8, 'max_iter', 25));
    tbl = disk_lambda_sweep(lambda_grid, pn.U0, B, Mat, opts);
    expected_cols = {'lambda', 'success', 'final_residual', 'l2_norm', ...
                     'min_hessian_eig', 'max_hessian_eig', 'indef_ratio', ...
                     'newton_iters', 'cpu_seconds', 'lambda_star'};
    actual_cols = tbl.Properties.VariableNames;
    for i = 1:numel(expected_cols)
        verifyTrue(tc, ismember(expected_cols{i}, actual_cols), ...
            sprintf('column %s missing', expected_cols{i}));
    end
    verifyEqual(tc, height(tbl), numel(lambda_grid));
end

function test_lambda_star_marks_at_most_one_row(tc)
    N = 10; M = 3;
    B   = disk_basis_build(N, M);
    Mat = disk_matrices(B);
    gallery = disk_anchor_gallery(B, Mat);
    pn = gallery{2};
    lambda_grid = [0.1, 0.5, 1.0];
    opts = struct( ...
        't_start', 1.0, 't_end', 0.0, 'n_steps', 4, 'max_halvings', 4, ...
        'newton', struct('tol', 1e-8, 'max_iter', 25));
    tbl = disk_lambda_sweep(lambda_grid, pn.U0, B, Mat, opts);
    verifyLessThanOrEqual(tc, sum(tbl.lambda_star), 1);
end

function test_lambda_star_satisfies_acceptance_criteria(tc)
    N = 10; M = 3;
    B   = disk_basis_build(N, M);
    Mat = disk_matrices(B);
    gallery = disk_anchor_gallery(B, Mat);
    pn = gallery{2};
    lambda_grid = [0.1, 0.3, 0.5];
    opts = struct( ...
        't_start', 1.0, 't_end', 0.0, 'n_steps', 4, 'max_halvings', 4, ...
        'newton', struct('tol', 1e-8, 'max_iter', 25));
    tbl = disk_lambda_sweep(lambda_grid, pn.U0, B, Mat, opts);
    star_idx = find(tbl.lambda_star, 1);
    if isempty(star_idx)
        % It's allowed for no row to be marked if the rule fails for all lambda.
        return;
    end
    verifyTrue(tc, tbl.success(star_idx));
    verifyLessThanOrEqual(tc, tbl.final_residual(star_idx), 1e-8);
    verifyGreaterThanOrEqual(tc, tbl.min_hessian_eig(star_idx), -1e-8);
end

function test_unsorted_grid_selects_smallest_qualifying_lambda(tc)
    mock_dir = tempname;
    mkdir(mock_dir);
    cleanup = onCleanup(@() remove_mock_dir(mock_dir));
    install_lambda_sweep_mocks(mock_dir, false);

    lambda_grid = [0.5, 0.1, 0.3];
    tbl = disk_lambda_sweep(lambda_grid, 0, struct(), struct(), struct());

    verifyEqual(tc, tbl.lambda, lambda_grid(:));
    verifyEqual(tc, tbl.success(:)', [true, true, true]);
    verifyEqual(tc, tbl.lambda(tbl.lambda_star), 0.1);
end

function test_unsorted_grid_checks_adjacency_in_lambda_order(tc)
    mock_dir = tempname;
    mkdir(mock_dir);
    cleanup = onCleanup(@() remove_mock_dir(mock_dir));
    install_lambda_sweep_mocks(mock_dir, true);

    lambda_grid = [0.1, 0.5, 0.3];
    tbl = disk_lambda_sweep(lambda_grid, 0, struct(), struct(), struct());

    verifyEqual(tc, tbl.lambda, lambda_grid(:));
    verifyEqual(tc, tbl.success(:)', [true, false, true]);
    verifyEqual(tc, tbl.lambda(tbl.lambda_star), 0.1);
end

function install_lambda_sweep_mocks(mock_dir, fail_lambda_05)
    if fail_lambda_05
        success_expr = "lambda ~= 0.5";
    else
        success_expr = "true";
    end
    write_mock_file(mock_dir, 'disk_ma_solver.m', [ ...
        "function result = disk_ma_solver(~, ~, lambda, ~, ~, ~)" ...
        "result.U_final = lambda;" ...
        "result.success = " + success_expr + ";" ...
        "result.reason = 'ok';" ...
        "result.t_values = 0;" ...
        "result.residual_history = 0;" ...
        "result.newton_iters = 1;" ...
        "end"]);
    write_mock_file(mock_dir, 'disk_l2_distance.m', [ ...
        "function d = disk_l2_distance(U_A, U_B, ~, ~)" ...
        "d = abs(U_A - U_B);" ...
        "end"]);
    write_mock_file(mock_dir, 'disk_convexity_check.m', [ ...
        "function res = disk_convexity_check(~, ~)" ...
        "res = struct('min_eig', 0, 'max_eig', 1, 'indef_ratio', 0);" ...
        "end"]);
    addpath(mock_dir, '-begin');
    rehash;
end

function write_mock_file(mock_dir, name, lines)
    fid = fopen(fullfile(mock_dir, name), 'w');
    cleaner = onCleanup(@() fclose(fid));
    for i = 1:numel(lines)
        fprintf(fid, '%s\n', lines(i));
    end
end

function remove_mock_dir(mock_dir)
    if contains(path, mock_dir)
        rmpath(mock_dir);
    end
    if isfolder(mock_dir)
        rmdir(mock_dir, 's');
    end
    rehash;
end
