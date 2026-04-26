function tests = test_disk_ma_residual()
    tests = functiontests(localfunctions);
end

function test_shape(tc)
    N = 10; M = 3;
    B = disk_basis_build(N, M);
    Mat = disk_matrices(B);
    dim = 2 * M * (N - 1) + N;
    U = zeros(dim, 1);
    U0 = zeros(dim, 1);
    t = 0.5;
    lambda = 1.0;

    [R_spec, R_grid] = disk_ma_residual(U, t, U0, lambda, B, Mat);
    Q = (N + 1) * (4 * M + 1);
    verifyEqual(tc, numel(R_spec), dim);
    verifyEqual(tc, numel(R_grid), Q);
end

function test_anchor_at_t1_zero(tc)
    N = 10; M = 3;
    B = disk_basis_build(N, M);
    Mat = disk_matrices(B);
    dim = 2 * M * (N - 1) + N;
    U0 = randn(dim, 1);
    U = U0;

    [R_spec, R_grid] = disk_ma_residual(U, 1.0, U0, 3.0, B, Mat);
    verifyLessThan(tc, max(abs(R_spec)), 1e-12);
    verifyLessThan(tc, max(abs(R_grid)), 1e-12);
end

function test_anchor_at_t1_nonzero(tc)
    N = 10; M = 3;
    B = disk_basis_build(N, M);
    Mat = disk_matrices(B);
    dim = 2 * M * (N - 1) + N;
    U = randn(dim, 1);
    U0 = randn(dim, 1);

    [~, R_grid] = disk_ma_residual(U, 1.0, U0, 4.0, B, Mat);
    expected = Mat.E * U - Mat.E * U0;
    verifyEqual(tc, R_grid, expected, 'AbsTol', 1e-14);
end

function test_ma_at_t0_matches_det_minus_f(tc)
    N = 10; M = 3;
    B = disk_basis_build(N, M);
    Mat = disk_matrices(B);
    dim = 2 * M * (N - 1) + N;
    rng(42);
    U = randn(dim, 1) * 0.01;
    U0 = zeros(dim, 1);
    lambda = 2.5;

    [~, R_grid] = disk_ma_residual(U, 0.0, U0, lambda, B, Mat);
    u = Mat.E * U;
    uxx = Mat.D_xx * U;
    uyy = Mat.D_yy * U;
    uxy = Mat.D_xy * U;
    expected = uxx .* uyy - uxy.^2 - lambda * (1 + u.^4);
    verifyEqual(tc, R_grid, expected, 'AbsTol', 1e-12);
end

function test_spec_is_complete_l2_projection(tc)
    N = 10; M = 3;
    B = disk_basis_build(N, M);
    Mat = disk_matrices(B);
    dim = 2 * M * (N - 1) + N;
    rng(7);
    U = randn(dim, 1) * 0.01;
    U0 = zeros(dim, 1);

    [R_spec, R_grid] = disk_ma_residual(U, 0.0, U0, 1.0, B, Mat);
    nr = N + 1;
    nt = 4 * M + 1;
    w_quad = zeros(nr * nt, 1);
    for i = 1:nr
        for k = 1:nt
            q = (i - 1) * nt + k;
            w_quad(q) = B.wtx(i) * B.wty * B.rtx(i);
        end
    end
    expected_spec = Mat.L2_mass \ (Mat.E.' * (w_quad .* R_grid));
    verifyEqual(tc, R_spec, expected_spec, 'AbsTol', 1e-10);
end

function test_t1_spec_residual_is_coefficient_difference(tc)
    N = 10; M = 3;
    B = disk_basis_build(N, M);
    Mat = disk_matrices(B);
    dim = 2 * M * (N - 1) + N;
    rng(11);
    U = randn(dim, 1);
    U0 = randn(dim, 1);

    R_spec = disk_ma_residual(U, 1.0, U0, 2.0, B, Mat);
    verifyEqual(tc, R_spec, U - U0, 'AbsTol', 1e-11);
end
