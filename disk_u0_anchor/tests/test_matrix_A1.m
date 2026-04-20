function tests = test_matrix_A1
    tests = functiontests(localfunctions);
end

function test_shape(tc)
    N = 10;
    A1 = matrix_A1(N);
    verifyEqual(tc, size(A1), [N, N]);
    verifyTrue(tc, issparse(A1));
end

function test_is_diagonal(tc)
    A1 = matrix_A1(8);
    verifyEqual(tc, nnz(A1 - diag(diag(A1))), 0);
end

function test_diagonal_formula(tc)
    N = 10;
    A1 = full(matrix_A1(N));
    for i = 1:N
        verifyEqual(tc, A1(i,i), 2*(i-1)+2, 'AbsTol', 1e-14);
    end
end

function test_matches_liwang_amd(tc)
    % amd.m A1 is (n-1)x(n-1) because there it uses n-1 phi functions.
    % Our convention: phi_j uses N functions (j = 0..N-1), so our A1 is
    % N x N. Numerical values on the diagonal are 2j+2 either way.
    n = 10;
    A1_ref = diag(2*(1:n-1) - 2 + 2);    % reproduces Li-Wang diagonal
    A1 = full(matrix_A1(n-1));
    verifyEqual(tc, A1, A1_ref, 'AbsTol', 1e-14);
end
