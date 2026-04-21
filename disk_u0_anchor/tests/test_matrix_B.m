function tests = test_matrix_B
    tests = functiontests(localfunctions);
end

function test_shape(tc)
    N = 10;
    B = matrix_B(N);
    verifyEqual(tc, size(B), [N-1, N-1]);
    verifyTrue(tc, issparse(B));
end

function test_symmetric_tridiagonal(tc)
    B = full(matrix_B(8));
    verifyEqual(tc, B, B.', 'AbsTol', 1e-14);
    verifyTrue(tc, all(all(abs(B - tril(triu(B,-1),1)) < 1e-14)));
end

function test_matches_liwang_amd(tc)
    n = 10;
    B_ref = zeros(n-1);
    for i = 1:n-1
        B_ref(i,i) = 2*(2*(i-1)+3) / (i*(i+1));
        if i < n-1
            B_ref(i,i+1) = -2/(i+1);
            B_ref(i+1,i) = B_ref(i,i+1);
        end
    end
    B = full(matrix_B(n));
    verifyEqual(tc, B, B_ref, 'AbsTol', 1e-14);
end
