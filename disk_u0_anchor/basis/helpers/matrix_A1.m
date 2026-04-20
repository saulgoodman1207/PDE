function A1 = matrix_A1(N)
%MATRIX_A1 Li-Wang radial matrix for phi basis, k = 0 angular mode.
%   A1 = MATRIX_A1(N) returns a sparse diagonal NxN matrix with
%       diag(j,j) = 2j + 2,     j = 0..N-1
%   Li-Wang amd.m lines 26-29.
    d = 2*(0:N-1).' + 2;
    A1 = spdiags(d, 0, N, N);
end
