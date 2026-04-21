function tests = test_disk_matrices
    tests = functiontests(localfunctions);
end

function test_fields_present(tc)
    B = disk_basis_build(10, 5);
    M = disk_matrices(B);
    expected = {'A','A1','B','C','C1'};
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
