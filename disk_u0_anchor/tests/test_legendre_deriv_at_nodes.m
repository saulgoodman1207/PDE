function tests = test_legendre_deriv_at_nodes
    tests = functiontests(localfunctions);
end

function test_output_shapes(tc)
    x = linspace(0.1, 0.9, 5).';
    [Ld, Ldd] = legendre_deriv_at_nodes(4, x);
    verifyEqual(tc, size(Ld),  [5, 5]);
    verifyEqual(tc, size(Ldd), [5, 5]);
end

function test_L0_derivatives_are_zero(tc)
    x = linspace(0.05, 0.95, 7).';
    [Ld, Ldd] = legendre_deriv_at_nodes(3, x);
    verifyEqual(tc, Ld(1, :),  zeros(1, 7), 'AbsTol', 1e-14);
    verifyEqual(tc, Ldd(1, :), zeros(1, 7), 'AbsTol', 1e-14);
end

function test_L1_first_derivative_is_two(tc)
    x = linspace(0.05, 0.95, 7).';
    [Ld, Ldd] = legendre_deriv_at_nodes(3, x);
    verifyEqual(tc, Ld(2, :),  2 * ones(1, 7), 'AbsTol', 1e-14);
    verifyEqual(tc, Ldd(2, :), zeros(1, 7),    'AbsTol', 1e-14);
end

function test_L2_against_analytic(tc)
    x = linspace(0.05, 0.95, 7).';
    [Ld, Ldd] = legendre_deriv_at_nodes(2, x);
    verifyEqual(tc, Ld(3, :),  (12*x - 6).', 'AbsTol', 1e-12);
    verifyEqual(tc, Ldd(3, :), 12 * ones(1, 7), 'AbsTol', 1e-12);
end

function test_fd_matches_analytic(tc)
    x  = linspace(0.1, 0.9, 5).';
    e  = 1e-5;
    Lc = legendre_at_nodes(6, x);
    Lp = legendre_at_nodes(6, x + e);
    Lm = legendre_at_nodes(6, x - e);
    [Ld, Ldd] = legendre_deriv_at_nodes(6, x);
    fd1 = (Lp - Lm) / (2 * e);
    fd2 = (Lp - 2 * Lc + Lm) / (e^2);
    verifyLessThan(tc, max(abs(Ld(:)  - fd1(:))), 1e-6);
    verifyLessThan(tc, max(abs(Ldd(:) - fd2(:))), 1e-4);
end
