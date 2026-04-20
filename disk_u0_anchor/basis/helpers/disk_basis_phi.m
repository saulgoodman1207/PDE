function Phi = disk_basis_phi(N, x)
%DISK_BASIS_PHI Radial basis for k = 0 angular mode.
%   Phi = DISK_BASIS_PHI(N, x) returns an N x numel(x) matrix whose
%   j-th row (1-based, so physical index jp = j - 1) evaluates
%
%       phi_{jp}(x) = L_{jp}(x) - L_{jp+1}(x)
%
%   at the column nodes x. These span the k = 0 (purely radial) angular
%   mode of the Fourier-Legendre disk basis (Li-Wang 2013 paper §3.2).
%   Each phi_{jp} vanishes at x = 1 (Dirichlet on the disk boundary).
%
%   Li-Wang MATLAB code calls this `psi1`.
    L = legendre_at_nodes(N, x);         % (N+1) x numel(x)
    Phi = L(1:N, :) - L(2:N+1, :);
end
