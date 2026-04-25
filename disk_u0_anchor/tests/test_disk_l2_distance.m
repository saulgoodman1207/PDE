function tests = test_disk_l2_distance()
    tests = functiontests(localfunctions);
end

function test_identical_inputs_zero(tc)
    N = 10; M = 3;
    B   = disk_basis_build(N, M);
    Mat = disk_matrices(B);
    rng(1);
    U = randn(2*M*(N-1) + N, 1);
    d = disk_l2_distance(U, U, B, Mat);
    verifyEqual(tc, d, 0, 'AbsTol', 1e-14);
end

function test_against_analytic_one_minus_rsq(tc)
    % d(0, U_b) where E*U_b = (1 - r^2). Analytic L2 = sqrt(pi/3).
    % Integral over disk: int_0^{2*pi} int_0^1 (1-r^2)^2 r dr dtheta = pi/3.
    N = 20; M = 5;
    B   = disk_basis_build(N, M);
    Mat = disk_matrices(B);
    nr = N + 1; nt = 4*M + 1;
    target = zeros(nr * nt, 1);
    for i = 1:nr
        r = B.rtx(i);
        for k = 1:nt
            q = (i-1)*nt + k;
            target(q) = 1 - r^2;
        end
    end
    U_b = Mat.E \ target;
    U_a = zeros(size(U_b));
    d = disk_l2_distance(U_a, U_b, B, Mat);
    verifyEqual(tc, d, sqrt(pi/3), 'RelTol', 1e-8);
end

function test_triangle_inequality(tc)
    N = 10; M = 3;
    B   = disk_basis_build(N, M);
    Mat = disk_matrices(B);
    dim = 2*M*(N-1) + N;
    rng(7);
    U_A = randn(dim, 1);
    U_B = randn(dim, 1);
    U_C = randn(dim, 1);
    d_AB = disk_l2_distance(U_A, U_B, B, Mat);
    d_BC = disk_l2_distance(U_B, U_C, B, Mat);
    d_AC = disk_l2_distance(U_A, U_C, B, Mat);
    verifyLessThanOrEqual(tc, d_AC, d_AB + d_BC + 1e-12);
end

function test_symmetry(tc)
    N = 10; M = 3;
    B   = disk_basis_build(N, M);
    Mat = disk_matrices(B);
    dim = 2*M*(N-1) + N;
    rng(11);
    U_A = randn(dim, 1);
    U_B = randn(dim, 1);
    verifyEqual(tc, ...
        disk_l2_distance(U_A, U_B, B, Mat), ...
        disk_l2_distance(U_B, U_A, B, Mat), ...
        'AbsTol', 1e-14);
end
