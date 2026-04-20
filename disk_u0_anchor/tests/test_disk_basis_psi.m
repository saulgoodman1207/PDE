function tests = test_disk_basis_psi
    tests = functiontests(localfunctions);
end

function test_output_shape(tc)
    N = 10;
    x = linspace(0, 1, 5)';
    Psi = disk_basis_psi(N, x);
    verifyEqual(tc, size(Psi), [N-1, numel(x)]);
end

function test_vanishes_at_zero(tc)
    N = 8;
    Psi = disk_basis_psi(N, 0);
    verifyEqual(tc, Psi(:), zeros(N-1, 1), 'AbsTol', 1e-14);
end

function test_vanishes_at_one(tc)
    N = 8;
    Psi = disk_basis_psi(N, 1);
    verifyEqual(tc, Psi(:), zeros(N-1, 1), 'AbsTol', 1e-14);
end

function test_matches_manual_L_difference(tc)
    N = 6;
    x = (0.1:0.2:0.9)';
    L = legendre_at_nodes(N, x);
    expected = L(1:N-1, :) - L(3:N+1, :);   % L_j − L_{j+2}, j=0..N-2
    Psi = disk_basis_psi(N, x);
    verifyEqual(tc, Psi, expected, 'AbsTol', 1e-14);
end
