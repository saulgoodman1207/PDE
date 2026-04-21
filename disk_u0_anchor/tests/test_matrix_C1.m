function tests = test_matrix_C1
    tests = functiontests(localfunctions);
end

function test_shape(tc)
    N = 10;
    C1 = matrix_C1(N);
    verifyEqual(tc, size(C1), [N, N]);
    verifyTrue(tc, issparse(C1));
end

function test_symmetric(tc)
    C1 = full(matrix_C1(10));
    verifyEqual(tc, C1, C1.', 'AbsTol', 1e-14);
end

function test_matches_liwang_amd(tc)
    % amd.m uses a (n-1)x(n-1) C1; our N maps to their n-1.
    n_liwang = 10;
    C1_ref = zeros(n_liwang-1);
    for i = 1:n_liwang-1
        C1_ref(i,i) = 4*i / ((2*(i-1)+1) * (2*(i-1)+3));
        if i < n_liwang-1
            C1_ref(i,i+1) = 4 / ((2*(i-1)+1)*(2*(i-1)+3)*(2*(i-1)+5));
            C1_ref(i+1,i) = C1_ref(i,i+1);
        end
        if i < n_liwang-2
            C1_ref(i,i+2) = -2*(i+1) / ((2*(i-1)+3)*(2*(i-1)+5));
            C1_ref(i+2,i) = C1_ref(i,i+2);
        end
    end
    C1 = full(matrix_C1(n_liwang-1));
    verifyEqual(tc, C1, C1_ref, 'AbsTol', 1e-14);
end
