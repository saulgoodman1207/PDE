function B = disk_basis_build(N, M)
%DISK_BASIS_BUILD Assemble the Fourier-Legendre disk basis struct.
%   B = DISK_BASIS_BUILD(N, M) constructs all quadrature nodes, Legendre
%   tables, and radial basis evaluations needed downstream by
%   disk_matrices and the Phase 1 eigenvalue driver.
%
%   Inputs:
%       N — radial truncation (per Li-Wang, paper §3.2)
%       M — angular half-truncation; total angular basis size = 2M+1
%
%   Output struct fields:
%       B.N, B.M
%       B.r_nodes(1:N+1), B.r_weights(1:N+1)        — GL on [0,1]
%       B.theta_nodes(1:4M+1), B.theta_weight       — equispaced, 4M+1 nodes
%       B.legendre_at_r (N+1 x N+1)                 — L_j(r_q)
%       B.phi_at_r      (N   x N+1)                 — phi_j(r_q), k=0
%       B.psi_at_r      (N-1 x N+1)                 — psi_j(r_q), k>=1
%       B.phi_r         (N   x N+1)                 - phi_j'(r_q)
%       B.phi_rr        (N   x N+1)                 - phi_j''(r_q)
%       B.psi_r         (N-1 x N+1)                 - psi_j'(r_q)
%       B.psi_rr        (N-1 x N+1)                 - psi_j''(r_q)
%       B.rtx, B.wtx, B.rty, B.wty, B.le, B.phi, B.psi
%                                                       — spec-compatible aliases
%
%   Reference: Li-Wang 2013 §3.2; amd.m lines 5–45 (with radial nodes
%   shifted to [0,1] per amd_gjf.m convention).
    if N < 3
        error('disk_basis_build:N', 'N must be >= 3.');
    end
    if M < 1
        error('disk_basis_build:M', 'M must be >= 1.');
    end
    [B.r_nodes, B.r_weights] = gauss_legendre_01(N+1);
    B.N = N;
    B.M = M;
    B.theta_nodes   = (2*pi/(4*M+1)) * (0:4*M).';
    B.theta_weight  = 2*pi/(4*M+1);
    B.legendre_at_r = legendre_at_nodes(N,   B.r_nodes);
    B.phi_at_r      = disk_basis_phi   (N,   B.r_nodes);
    B.psi_at_r      = disk_basis_psi   (N,   B.r_nodes);

    % Compatibility aliases used by the Phase 2 design/addendum.
    B.rtx = B.r_nodes;
    B.wtx = B.r_weights;
    B.rty = B.theta_nodes;
    B.wty = B.theta_weight;
    B.le  = B.legendre_at_r;
    B.phi = B.phi_at_r;
    B.psi = B.psi_at_r;

    [Ld, Ldd] = legendre_deriv_at_nodes(N, B.r_nodes);
    B.phi_r  = Ld(1:N, :)     - Ld(2:N+1, :);
    B.phi_rr = Ldd(1:N, :)    - Ldd(2:N+1, :);
    B.psi_r  = Ld(1:N-1, :)   - Ld(3:N+1, :);
    B.psi_rr = Ldd(1:N-1, :)  - Ldd(3:N+1, :);
end
