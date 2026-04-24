function tests = test_matrix_D_r
    tests = functiontests(localfunctions);
end

function test_shape(tc)
    N = 10; M = 4;
    B = disk_basis_build(N, M);
    D_r = matrix_D_r(B);
    Q = (N + 1) * (4*M + 1);
    dim = 2 * M * (N - 1) + N;
    verifyEqual(tc, size(D_r), [Q, dim]);
end

function test_phi_block_column_matches_values(tc)
    N = 10; M = 3; j0 = 1;
    B = disk_basis_build(N, M);
    D_r = matrix_D_r(B);
    col_idx = M * (N - 1) + (j0 + 1);
    expected = zeros((N+1) * (4*M+1), 1);
    for i = 1:N+1
        for k = 1:4*M+1
            q = (i - 1) * (4*M + 1) + k;
            expected(q) = B.phi_r(j0+1, i);
        end
    end
    verifyEqual(tc, D_r(:, col_idx), expected, 'AbsTol', 1e-14);
end

function test_sin_block_column_matches_values(tc)
    N = 10; M = 3; m = 2; j0 = 0;
    B = disk_basis_build(N, M);
    D_r = matrix_D_r(B);
    col_idx = (m - 1) * (N - 1) + (j0 + 1);
    expected = zeros((N+1) * (4*M+1), 1);
    for i = 1:N+1
        for k = 1:4*M+1
            q = (i - 1) * (4*M + 1) + k;
            expected(q) = B.psi_r(j0+1, i) * sin(m * B.rty(k));
        end
    end
    verifyEqual(tc, D_r(:, col_idx), expected, 'AbsTol', 1e-14);
end

function test_cos_block_column_matches_values(tc)
    N = 10; M = 3; m = 3; j0 = 2;
    B = disk_basis_build(N, M);
    D_r = matrix_D_r(B);
    col_idx = M * (N - 1) + N + (m - 1) * (N - 1) + (j0 + 1);
    expected = zeros((N+1) * (4*M+1), 1);
    for i = 1:N+1
        for k = 1:4*M+1
            q = (i - 1) * (4*M + 1) + k;
            expected(q) = B.psi_r(j0+1, i) * cos(m * B.rty(k));
        end
    end
    verifyEqual(tc, D_r(:, col_idx), expected, 'AbsTol', 1e-14);
end
