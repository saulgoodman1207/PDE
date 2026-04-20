function tests = test_legendre_at_nodes
    tests = functiontests(localfunctions);
end

function test_output_shape(tc)
    nmax = 6;
    x = [0.0; 0.25; 0.5; 0.75; 1.0];
    L = legendre_at_nodes(nmax, x);
    verifyEqual(tc, size(L), [nmax+1, numel(x)]);
end

function test_L0_is_ones(tc)
    x = linspace(0, 1, 11)';
    L = legendre_at_nodes(5, x);
    verifyEqual(tc, L(1, :), ones(1, numel(x)), 'AbsTol', 0);
end

function test_L1_is_2x_minus_1(tc)
    x = linspace(0, 1, 11)';
    L = legendre_at_nodes(5, x);
    verifyEqual(tc, L(2, :), (2*x - 1).', 'AbsTol', 1e-14);
end

function test_L_at_one_is_one(tc)
    nmax = 10;
    L = legendre_at_nodes(nmax, 1);
    verifyEqual(tc, L(:), ones(nmax+1, 1), 'AbsTol', 1e-14);
end

function test_L_at_zero_alternates(tc)
    % On [0,1], L_j(0) = (-1)^j (from standard shift).
    nmax = 8;
    L = legendre_at_nodes(nmax, 0);
    expected = ((-1).^(0:nmax)).';
    verifyEqual(tc, L(:), expected, 'AbsTol', 1e-14);
end

function test_orthogonality(tc)
    % int_0^1 L_m L_n dx = delta_{mn} / (2n+1)
    N = 12;
    nmax = 8;
    [x, w] = gauss_legendre_01(N);
    L = legendre_at_nodes(nmax, x);
    G = L * diag(w) * L.';              % (nmax+1) x (nmax+1)
    expected = diag(1 ./ (2*(0:nmax)+1));
    verifyEqual(tc, G, expected, 'AbsTol', 1e-12);
end
