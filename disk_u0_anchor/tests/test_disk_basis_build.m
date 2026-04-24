function tests = test_disk_basis_build
    tests = functiontests(localfunctions);
end

function test_fields_present(tc)
    B = disk_basis_build(10, 5);
    expected = {'N','M','r_nodes','r_weights','theta_nodes','theta_weight', ...
                'legendre_at_r','phi_at_r','psi_at_r', ...
                'rtx','wtx','rty','wty','le','phi','psi', ...
                'phi_r','phi_rr','psi_r','psi_rr'};
    for k = 1:numel(expected)
        verifyTrue(tc, isfield(B, expected{k}), ...
            sprintf('missing field: %s', expected{k}));
    end
end

function test_dimensions(tc)
    N = 12; M = 7;
    B = disk_basis_build(N, M);
    verifyEqual(tc, numel(B.r_nodes),      N+1);
    verifyEqual(tc, numel(B.r_weights),    N+1);
    verifyEqual(tc, numel(B.theta_nodes),  4*M+1);
    verifyEqual(tc, size(B.legendre_at_r), [N+1, N+1]);
    verifyEqual(tc, size(B.phi_at_r),      [N,   N+1]);
    verifyEqual(tc, size(B.psi_at_r),      [N-1, N+1]);
    verifyEqual(tc, size(B.le),            [N+1, N+1]);
    verifyEqual(tc, size(B.phi),           [N,   N+1]);
    verifyEqual(tc, size(B.psi),           [N-1, N+1]);
    verifyEqual(tc, B.rtx, B.r_nodes);
    verifyEqual(tc, B.wtx, B.r_weights);
    verifyEqual(tc, B.rty, B.theta_nodes);
    verifyEqual(tc, B.wty, B.theta_weight);
    verifyEqual(tc, B.le, B.legendre_at_r);
    verifyEqual(tc, B.phi, B.phi_at_r);
    verifyEqual(tc, B.psi, B.psi_at_r);
end

function test_derivative_tables_shape_and_fd(tc)
    N = 10;
    B = disk_basis_build(N, 3);
    verifyEqual(tc, size(B.phi_r),  [N,   N+1]);
    verifyEqual(tc, size(B.phi_rr), [N,   N+1]);
    verifyEqual(tc, size(B.psi_r),  [N-1, N+1]);
    verifyEqual(tc, size(B.psi_rr), [N-1, N+1]);

    q = 5;
    r0 = B.rtx(q);
    eps_ = 1e-5;

    phi_p = disk_basis_phi(N, r0 + eps_);
    phi_m = disk_basis_phi(N, r0 - eps_);
    fd_phi = (phi_p - phi_m) / (2 * eps_);
    verifyLessThan(tc, max(abs(B.phi_r(:, q) - fd_phi)), 1e-6);

    psi_p = disk_basis_psi(N, r0 + eps_);
    psi_m = disk_basis_psi(N, r0 - eps_);
    fd_psi = (psi_p - psi_m) / (2 * eps_);
    verifyLessThan(tc, max(abs(B.psi_r(:, q) - fd_psi)), 1e-6);
end

function test_theta_nodes_cover_circle(tc)
    B = disk_basis_build(4, 3);
    % theta_k = 2*pi*k / (4M+1), k = 0..4M
    M = 3;
    expected = (2*pi/(4*M+1)) * (0:4*M).';
    verifyEqual(tc, B.theta_nodes(:), expected, 'AbsTol', 1e-14);
    verifyEqual(tc, B.theta_weight, 2*pi/(4*M+1), 'AbsTol', 1e-14);
end

function test_boundary_values_vanish(tc)
    B = disk_basis_build(8, 4);
    % phi(r=1) should be 0; r=1 is not a node in general, but the
    % LAST Legendre node is the closest-to-1. Just check the boundary
    % algebraically by re-evaluating at 1.
    phi_at_one = disk_basis_phi(B.N, 1);
    psi_at_one = disk_basis_psi(B.N, 1);
    verifyEqual(tc, phi_at_one(:), zeros(B.N,  1), 'AbsTol', 1e-14);
    verifyEqual(tc, psi_at_one(:), zeros(B.N-1,1), 'AbsTol', 1e-14);
end
