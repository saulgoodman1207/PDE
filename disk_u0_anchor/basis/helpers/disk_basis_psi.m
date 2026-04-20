function Psi = disk_basis_psi(N, x)
%DISK_BASIS_PSI Radial basis for k >= 1 angular modes.
%   Psi = DISK_BASIS_PSI(N, x) returns an (N-1) x numel(x) matrix whose
%   j-th row (1-based, physical index jp = j - 1) evaluates
%
%       psi_{jp}(x) = L_{jp}(x) - L_{jp+2}(x)
%
%   at the column nodes x. Used with sin(k theta) / cos(k theta) for
%   k >= 1. Vanishes at both x = 0 (implicit pole condition) and x = 1
%   (Dirichlet on disk boundary). Paper §3.2.
%
%   Li-Wang MATLAB code calls this `psi`.
    L = legendre_at_nodes(N, x);         % (N+1) x numel(x)
    Psi = L(1:N-1, :) - L(3:N+1, :);
end
