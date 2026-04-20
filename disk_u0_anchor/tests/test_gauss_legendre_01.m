function tests = test_gauss_legendre_01
    tests = functiontests(localfunctions);
end

function test_num_nodes_and_weights(tc)
    N = 10;
    [x, w] = gauss_legendre_01(N);
    verifyEqual(tc, numel(x), N);
    verifyEqual(tc, numel(w), N);
    verifyEqual(tc, size(x), [N 1]);
end

function test_nodes_in_open_interval(tc)
    [x, ~] = gauss_legendre_01(12);
    verifyTrue(tc, all(x > 0) && all(x < 1));
end

function test_nodes_strictly_increasing(tc)
    [x, ~] = gauss_legendre_01(12);
    verifyTrue(tc, all(diff(x) > 0));
end

function test_weights_sum_to_one(tc)
    [~, w] = gauss_legendre_01(16);
    verifyEqual(tc, sum(w), 1.0, 'AbsTol', 1e-14);
end

function test_integrates_monomials_exactly(tc)
    % N-point Gauss-Legendre is exact for polynomials up to degree 2N-1.
    N = 8;
    [x, w] = gauss_legendre_01(N);
    for k = 0:2*N-1
        I_exact = 1/(k+1);
        I_quad  = sum(w .* x.^k);
        verifyEqual(tc, I_quad, I_exact, 'AbsTol', 1e-12, ...
            sprintf('monomial x^%d', k));
    end
end
