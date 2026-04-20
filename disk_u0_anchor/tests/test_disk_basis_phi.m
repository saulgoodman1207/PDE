function tests = test_disk_basis_phi
    tests = functiontests(localfunctions);
end

function test_output_shape(tc)
    N = 10;
    x = linspace(0, 1, 5)';
    Phi = disk_basis_phi(N, x);
    verifyEqual(tc, size(Phi), [N, numel(x)]);
end

function test_vanishes_at_one(tc)
    N = 8;
    Phi = disk_basis_phi(N, 1);
    verifyEqual(tc, Phi(:), zeros(N,1), 'AbsTol', 1e-14);
end

function test_matches_manual_L_difference(tc)
    % phi_j = L_j - L_{j+1} by definition
    N = 5;
    x = (0.1:0.2:0.9)';
    L = legendre_at_nodes(N, x);        % (N+1) x numel(x)
    expected = L(1:N, :) - L(2:N+1, :); % rows j=0..N-1  minus  j+1=1..N
    Phi = disk_basis_phi(N, x);
    verifyEqual(tc, Phi, expected, 'AbsTol', 1e-14);
end
