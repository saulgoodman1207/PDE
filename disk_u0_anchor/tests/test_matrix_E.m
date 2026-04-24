function tests = test_matrix_E
    tests = functiontests(localfunctions);
end

function test_shape(tc)
    N = 10; M = 4;
    B = disk_basis_build(N, M);
    E = matrix_E(B);
    Q = (N + 1) * (4*M + 1);
    dim = 2 * M * (N - 1) + N;
    verifyEqual(tc, size(E), [Q, dim]);
end

function test_phi_block_column_matches_values(tc)
    N = 8; M = 3; j0 = 2;
    B = disk_basis_build(N, M);
    E = matrix_E(B);
    col_idx = M * (N - 1) + (j0 + 1);
    expected = zeros((N+1) * (4*M+1), 1);
    for i = 1:N+1
        for k = 1:4*M+1
            q = (i - 1) * (4*M + 1) + k;
            expected(q) = B.phi(j0+1, i);
        end
    end
    verifyEqual(tc, E(:, col_idx), expected, 'AbsTol', 1e-14);
end

function test_sin_block_column_matches_values(tc)
    N = 8; M = 3; m = 2; j0 = 1;
    B = disk_basis_build(N, M);
    E = matrix_E(B);
    col_idx = (m - 1) * (N - 1) + (j0 + 1);
    expected = zeros((N+1) * (4*M+1), 1);
    for i = 1:N+1
        for k = 1:4*M+1
            q = (i - 1) * (4*M + 1) + k;
            expected(q) = B.psi(j0+1, i) * sin(m * B.rty(k));
        end
    end
    verifyEqual(tc, E(:, col_idx), expected, 'AbsTol', 1e-14);
end

function test_cos_block_column_matches_values(tc)
    N = 8; M = 3; m = 3; j0 = 0;
    B = disk_basis_build(N, M);
    E = matrix_E(B);
    col_idx = M * (N - 1) + N + (m - 1) * (N - 1) + (j0 + 1);
    expected = zeros((N+1) * (4*M+1), 1);
    for i = 1:N+1
        for k = 1:4*M+1
            q = (i - 1) * (4*M + 1) + k;
            expected(q) = B.psi(j0+1, i) * cos(m * B.rty(k));
        end
    end
    verifyEqual(tc, E(:, col_idx), expected, 'AbsTol', 1e-14);
end
