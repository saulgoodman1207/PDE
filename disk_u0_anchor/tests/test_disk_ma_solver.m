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
end
