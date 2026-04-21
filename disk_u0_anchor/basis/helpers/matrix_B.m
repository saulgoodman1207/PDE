function B = matrix_B(N)
%MATRIX_B Li-Wang 2013 paper eq (3.5) radial matrix for psi basis.
%   B = MATRIX_B(N) returns a sparse symmetric tridiagonal (N-1)x(N-1)
%   matrix with
%       diag(i,i)    = 2(2j+3) / ((j+1)(j+2))   (paper row index j=0..N-2,
%                       matlab row i = j+1)
%       super(i,i+1) = -2 / (j+2)
%   Li-Wang amd.m lines 55–61.
    n = N - 1;
    j = (0:n-1).';
    d_main  = 2*(2*j + 3) ./ ((j+1) .* (j+2));
    d_super = -2 ./ (j(1:end-1) + 2);
    B = spdiags([[d_super; 0], d_main, [0; d_super]], -1:1, n, n);
end
