function [lambdas, vectors] = disk_laplace_eig(B, Mat, k_requested)
%DISK_LAPLACE_EIG Smallest Dirichlet -Delta eigenvalues on the unit disk.
%   [lambdas, vectors] = DISK_LAPLACE_EIG(B, Mat, k_requested) solves the
%   block-diagonal generalized eigenvalue problem
%
%       K v = (lambda/4) * Mass * v
%
%   assembled from Li-Wang's radial matrices. Returns the k_requested
%   smallest eigenvalues (with multiplicity) in ascending order and, if
%   requested, their coefficient eigenvectors as columns of `vectors`.
%
%   Stiffness block at angular mode |m|:
%       A  + m^2 * B       for m >= 1
%       A1                 for m  = 0
%   Mass block at angular mode |m|:
%       C                  for m >= 1
%       C1                 for m  = 0
%
%   The 1/4 factor is the radial Jacobian from r = (xi+1)/2 (Legendre on
%   [-1,1] mapped to [0,1]). See amd.m lines 77-106 (stiffness fja),
%   165-178 (mass fj3), and 385 ((mu+lemda0)/4 * fj3 * x).
    N = B.N; %#ok<NASGU>
    M = B.M;
    K_blocks    = cell(1, 2*M + 1);
    Mass_blocks = cell(1, 2*M + 1);
    % sin(m theta), m = 1..M
    for m = 1:M
        K_blocks{m}    = Mat.A + (m^2) * Mat.B;
        Mass_blocks{m} = Mat.C;
    end
    % cos(0 theta)
    K_blocks{M+1}    = Mat.A1;
    Mass_blocks{M+1} = Mat.C1;
    % cos(m theta), m = 1..M
    for m = 1:M
        K_blocks{M+1+m}    = Mat.A + (m^2) * Mat.B;
        Mass_blocks{M+1+m} = Mat.C;
    end
    K    = blkdiag(K_blocks{:});
    Mass = blkdiag(Mass_blocks{:});

    if nargout <= 1
        d = eig(full(K), full(Mass));
        sorted = sort(real(d));
        lambdas = 4 * sorted(1:k_requested);
    else
        [V, D] = eig(full(K), full(Mass));
        [sorted, idx] = sort(real(diag(D)));
        lambdas = 4 * sorted(1:k_requested);
        vectors = V(:, idx(1:k_requested));
    end
end
