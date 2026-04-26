function tests = test_disk_ma_solver()
    tests = functiontests(localfunctions);
end

function test_newton_at_t1_converges_in_one_step(tc)
    N = 10; M = 3;
    B = disk_basis_build(N, M);
    Mat = disk_matrices(B);
    dim = 2 * M * (N - 1) + N;
    rng(11);
    U0 = 0.01 * randn(dim, 1);
    U_init = U0 + 0.001 * randn(dim, 1);
    opts = struct('tol', 1e-10, 'max_iter', 10);

    [U_out, info] = disk_ma_newton(U_init, 1.0, U0, 1.0, B, Mat, opts);
    verifyTrue(tc, info.converged);
    verifyLessThan(tc, max(abs(U_out - U0)), 1e-8);
    verifyLessThanOrEqual(tc, info.iter, 5);
end

function test_newton_reports_failure_on_maxit(tc)
    N = 8; M = 2;
    B = disk_basis_build(N, M);
    Mat = disk_matrices(B);
    dim = 2 * M * (N - 1) + N;
    rng(3);
    U0 = zeros(dim, 1);
    U_init = 0.5 * randn(dim, 1);
    opts = struct('tol', 1e-12, 'max_iter', 1);

    [~, info] = disk_ma_newton(U_init, 0.0, U0, 2.0, B, Mat, opts);
    verifyFalse(tc, info.converged);
    verifyEqual(tc, info.iter, 1);
    verifyEqual(tc, info.reason, 'max_iterations_reached');
    verifyTrue(tc, isfield(info, 'jacobian_rcond'));
    verifyTrue(tc, isfield(info, 'jacobian_cond_est'));
    verifyGreaterThanOrEqual(tc, info.jacobian_rcond, 0);
    verifyGreaterThanOrEqual(tc, info.jacobian_cond_est, 1);
end

function test_solver_failure_records_newton_reason_and_jacobian_condition(tc)
    N = 5; M = 1;
    B = disk_basis_build(N, M);
    Mat = disk_matrices(B);
    dim = 2 * M * (N - 1) + N;
    rng(1);
    U0 = 0.02 * randn(dim, 1);
    U_init = U0;
    opts = struct( ...
        't_start', 1.0, ...
        't_end', 0.0, ...
        'n_steps', 1, ...
        'max_halvings', 1, ...
        'newton', struct('tol', 1e-12, 'max_iter', 1));
    lambda = 2.0;

    result = disk_ma_solver(U_init, U0, lambda, B, Mat, opts);

    verifyFalse(tc, result.success);
    verifyTrue(tc, isfield(result, 'failure_newton_reason'));
    verifyTrue(tc, isfield(result, 'failure_jacobian_rcond'));
    verifyTrue(tc, isfield(result, 'failure_jacobian_cond_est'));
    verifyEqual(tc, result.failure_newton_reason, 'max_iterations_reached');
    verifyGreaterThanOrEqual(tc, result.failure_jacobian_rcond, 0);
    verifyGreaterThanOrEqual(tc, result.failure_jacobian_cond_est, 1);
    verifyNotEmpty(tc, strfind(result.reason, 'max_iterations_reached'));
    verifyNotEmpty(tc, strfind(result.reason, 'jacobian_cond_est'));
end

function test_homotopy_converges_from_zero_anchor_small_lambda(tc)
    N = 10; M = 3;
    B = disk_basis_build(N, M);
    Mat = disk_matrices(B);
    dim = 2 * M * (N - 1) + N;
    U0 = zeros(dim, 1);
    U_init = zeros(dim, 1);
    opts = struct( ...
        't_start', 1.0, ...
        't_end', 0.0, ...
        'n_steps', 20, ...
        'max_halvings', 6, ...
        'newton', struct('tol', 1e-8, 'max_iter', 25));
    lambda = 0.1;

    result = disk_ma_solver(U_init, U0, lambda, B, Mat, opts);
    verifyTrue(tc, result.success, ...
        sprintf('solver did not converge: %s', result.reason));
    verifyLessThan(tc, result.residual_history(end), 1e-7);
    verifyEqual(tc, numel(result.U_final), dim);
end

function test_homotopy_accepts_halved_intermediate_levels(tc)
    N = 5; M = 1;
    B = disk_basis_build(N, M);
    Mat = disk_matrices(B);
    dim = 2 * M * (N - 1) + N;
    rng(1);
    U0 = 0.02 * randn(dim, 1);
    U_init = U0;
    opts = struct( ...
        't_start', 1.0, ...
        't_end', 0.0, ...
        'n_steps', 1, ...
        'max_halvings', 10, ...
        'newton', struct('tol', 1e-8, 'max_iter', 6));
    lambda = 2.0;

    result = disk_ma_solver(U_init, U0, lambda, B, Mat, opts);
    verifyTrue(tc, result.success, ...
        sprintf('solver did not converge: %s', result.reason));
    verifyGreaterThan(tc, numel(result.t_values), opts.n_steps + 1);
    verifyEqual(tc, result.t_values(1), opts.t_start, 'AbsTol', 1e-14);
    verifyEqual(tc, result.t_values(end), opts.t_end, 'AbsTol', 1e-14);
    verifyLessThan(tc, result.residual_history(end), 1e-7);
end
