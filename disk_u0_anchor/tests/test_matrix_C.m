function tests = test_matrix_C
    tests = functiontests(localfunctions);
end

function test_shape(tc)
    N = 10;
    C = matrix_C(N);
    verifyEqual(tc, size(C), [N-1, N-1]);
    verifyTrue(tc, issparse(C));
end

function test_symmetric(tc)
    C = full(matrix_C(10));
    verifyEqual(tc, C, C.', 'AbsTol', 1e-14);
end

function test_matches_liwang_amd(tc)
    n = 10;
    C_ref = zeros(n-1);
    for i = 1:n-1
        C_ref(i,i) = 2/(2*(i-1)+1) + 2/(2*(i-1)+5);
        if i < n-1
            C_ref(i,i+1) = 2/((2*(i-1)+1)*(2*(i-1)+5)) ...
                         + 2*(i+2)/((2*(i-1)+5)*(2*(i-1)+7));
            C_ref(i+1,i) = C_ref(i,i+1);
        end
        if i < n-2
            C_ref(i,i+2) = -2/(2*(i-1)+5);
            C_ref(i+2,i) = C_ref(i,i+2);
        end
        if i < n-3
            C_ref(i,i+3) = -2*(i+2) / ((2*(i-1)+5)*(2*(i-1)+7));
            C_ref(i+3,i) = C_ref(i,i+3);
        end
    end
    C = full(matrix_C(n));
    verifyEqual(tc, C, C_ref, 'AbsTol', 1e-14);
end
