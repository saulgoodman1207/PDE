function tests = test_disk_matrices
    tests = functiontests(localfunctions);
end

function test_fields_present(tc)
    B = disk_basis_build(10, 5);
    M = disk_matrices(B);
    expected = {'A','A1','B','C','C1','E','D_r','D_t','D_xx','D_yy','D_xy', ...
        'quad_weights','L2_mass','L2_mass_chol'};
    for k = 1:numel(expected)
        verifyTrue(tc, isfield(M, expected{k}), ...
            sprintf('missing field: %s', expected{k}));
    end
end

function test_shapes(tc)
    N = 14;
    B = disk_basis_build(N, 3);
    M = disk_matrices(B);
    verifyEqual(tc, size(M.A),  [N-1, N-1]);
    verifyEqual(tc, size(M.A1), [N,   N]);
    verifyEqual(tc, size(M.B),  [N-1, N-1]);
    verifyEqual(tc, size(M.C),  [N-1, N-1]);
    verifyEqual(tc, size(M.C1), [N,   N]);
    Q = (N + 1) * (4 * B.M + 1);
    dim = 2 * B.M * (N - 1) + N;
    verifyEqual(tc, size(M.E),    [Q, dim]);
    verifyEqual(tc, size(M.D_r),  [Q, dim]);
    verifyEqual(tc, size(M.D_t),  [Q, dim]);
    verifyEqual(tc, size(M.D_xx), [Q, dim]);
    verifyEqual(tc, size(M.D_yy), [Q, dim]);
    verifyEqual(tc, size(M.D_xy), [Q, dim]);
    verifyEqual(tc, size(M.quad_weights), [Q, 1]);
    verifyEqual(tc, size(M.L2_mass), [dim, dim]);
    verifyEqual(tc, size(M.L2_mass_chol), [dim, dim]);
end

function test_delegates_to_helpers(tc)
    % Belt-and-suspenders: disk_matrices output must equal per-matrix builders.
    N = 8;
    B = disk_basis_build(N, 2);
    M = disk_matrices(B);
    verifyEqual(tc, M.A,  matrix_A(N));
    verifyEqual(tc, M.A1, matrix_A1(N));
    verifyEqual(tc, M.B,  matrix_B(N));
    verifyEqual(tc, M.C,  matrix_C(N));
    verifyEqual(tc, M.C1, matrix_C1(N));
end

function test_l2_mass_matches_quadrature_gram(tc)
    B = disk_basis_build(8, 2);
    M = disk_matrices(B);
    expected = M.E.' * (M.quad_weights .* M.E);
    expected = 0.5 * (expected + expected.');

    verifyEqual(tc, M.L2_mass, expected, 'AbsTol', 1e-12);
    verifyLessThan(tc, norm(M.L2_mass - M.L2_mass_chol * M.L2_mass_chol.', inf), 1e-11);
end
