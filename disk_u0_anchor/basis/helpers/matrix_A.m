function A = matrix_A(N)
%MATRIX_A Li-Wang 2013 paper eq (3.4) radial matrix for psi basis.
%   A = MATRIX_A(N) returns a sparse symmetric tridiagonal (N-1)x(N-1)
%   matrix with
%       diag(j,j)    = 4j + 6      (j = 0..N-2)
%       super(j,j+1) = 2j + 4      (j = 0..N-3)
%   Paper §3.2, eq (3.4); Li-Wang amd.m lines 47–54.
    n = N - 1;
    j = (0:n-1).';
    d_main  = 4*j + 6;
    d_super = 2*j(1:end-1) + 4;
    A = spdiags([[d_super; 0], d_main, [0; d_super]], -1:1, n, n);
end
