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
%   The 1/4 factor is the radial Jacobian from the affine map
%   r = (xi+1)/2 (Legendre on [-1,1] mapped to the disk's [0,1]): the
%   Laplacian in the xi coordinate picks up a factor of 4 relative to
%   the r coordinate, so the Dirichlet -Delta eigenvalues on the unit
%   disk are 4 x the eigenvalues of the assembled (xi-space) pencil.
%   See amd.m lines 77-106 (stiffness fja) and 165-178 (mass fj3) for
%   the block assembly; line 385 ((mu+lemda0)/4 * fj3 * x) confirms the
%   same 1/4 scaling appears in amd.m's Newton residual.
    M = B.M;
    validate_laplace_inputs(B, Mat, k_requested);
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

function validate_laplace_inputs(B, Mat, k_requested)
    if ~isnumeric(k_requested) || ~isscalar(k_requested) || ...
            ~isfinite(k_requested) || k_requested ~= round(k_requested) || ...
            k_requested < 1
        error('disk_laplace_eig:badKRequested', ...
            'k_requested must be a positive integer scalar.');
    end

    N = B.N;
    M = B.M;
    dim = 2 * M * (N - 1) + N;
    if k_requested > dim
        error('disk_laplace_eig:badKRequested', ...
            'k_requested=%d exceeds spectral dimension %d.', k_requested, dim);
    end

    expected = struct( ...
        'A',  [N-1, N-1], ...
        'A1', [N,   N], ...
        'B',  [N-1, N-1], ...
        'C',  [N-1, N-1], ...
        'C1', [N,   N]);
    names = fieldnames(expected);
    for i = 1:numel(names)
        name = names{i};
        expected_size = expected.(name);
        if ~isfield(Mat, name) || ~isequal(size(Mat.(name)), expected_size)
            error('disk_laplace_eig:badMatrixDimensions', ...
                'Mat.%s must have size [%d %d].', ...
                name, expected_size(1), expected_size(2));
        end
    end
end
