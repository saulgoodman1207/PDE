function tests = test_disk_ma_jacobian()
    tests = functiontests(localfunctions);
end

function test_shape(tc)
    N = 8; M = 3;
    B = disk_basis_build(N, M);
    Mat = disk_matrices(B);
    dim = 2 * M * (N - 1) + N;
    U = zeros(dim, 1);
    U0 = zeros(dim, 1);

    J = disk_ma_jacobian(U, 0.5, U0, 1.0, B, Mat);
    verifyEqual(tc, size(J), [dim, dim]);
end

function test_jacobian_at_t1_matches_identity(tc)
    N = 8; M = 3;
    B = disk_basis_build(N, M);
    Mat = disk_matrices(B);
    dim = 2 * M * (N - 1) + N;
    U = randn(dim, 1) * 0.01;
    U0 = randn(dim, 1) * 0.01;

    J = disk_ma_jacobian(U, 1.0, U0, 2.0, B, Mat);
    verifyEqual(tc, J, eye(dim), 'AbsTol', 1e-10);
end

function test_jacobian_matches_fd(tc)
    N = 8; M = 3;
    B = disk_basis_build(N, M);
    Mat = disk_matrices(B);
    dim = 2 * M * (N - 1) + N;
    rng(123);
    U = 0.01 * randn(dim, 1);
    U0 = 0.01 * randn(dim, 1);
    t = 0.3;
    lambda = 1.5;

    J_ana = disk_ma_jacobian(U, t, U0, lambda, B, Mat);
    eps_ = 1e-6;
    J_fd = zeros(dim, dim);
    for k = 1:dim
        e = zeros(dim, 1);
        e(k) = 1;
        Rp = disk_ma_residual(U + eps_ * e, t, U0, lambda, B, Mat);
        Rm = disk_ma_residual(U - eps_ * e, t, U0, lambda, B, Mat);
        J_fd(:, k) = (Rp - Rm) / (2 * eps_);
    end

    denom = max(abs(J_ana(:))) + eps;
    rel = max(abs(J_ana(:) - J_fd(:))) / denom;
    verifyLessThan(tc, rel, 1e-6);
end
