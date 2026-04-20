function tests = test_matrix_A
    tests = functiontests(localfunctions);
end

function test_shape_and_sparsity(tc)
    N = 12;
    A = matrix_A(N);
    verifyEqual(tc, size(A), [N-1, N-1]);
    verifyTrue(tc, issparse(A));
    % Tridiagonal
    B = full(A);
    verifyTrue(tc, all(all(abs(B - tril(triu(B,-1),1)) < 1e-14)));
end

function test_symmetric(tc)
    A = full(matrix_A(8));
    verifyEqual(tc, A, A.', 'AbsTol', 1e-14);
end

function test_diagonal_formula(tc)
    N = 10;
    A = full(matrix_A(N));
    for i = 1:N-1
        verifyEqual(tc, A(i,i), 4*(i-1)+6, 'AbsTol', 1e-14);
    end
end

function test_superdiagonal_formula(tc)
    N = 10;
    A = full(matrix_A(N));
    for i = 1:N-2
        verifyEqual(tc, A(i,i+1), 2*(i-1)+4, 'AbsTol', 1e-14);
    end
end

function test_matches_liwang_amd(tc)
    % Replicate the exact construction of `A` in amd.m lines 47-54.
    n = 10;
    A_ref = zeros(n-1);
    for i = 1:n-1
        A_ref(i,i) = 4*(i-1) + 6;
        if i < n-1
            A_ref(i,i+1) = 2*(i-1) + 4;
            A_ref(i+1,i) = A_ref(i,i+1);
        end
    end
    A = full(matrix_A(n));
    verifyEqual(tc, A, A_ref, 'AbsTol', 1e-14);
end
