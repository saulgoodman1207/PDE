function C = matrix_C(N)
%MATRIX_C Li-Wang 2013 paper eq (3.6) radial matrix for psi basis.
%   C = MATRIX_C(N) returns a sparse symmetric seven-diagonal
%   (N-1)x(N-1) matrix matching the construction in amd.m lines 62–76.
%
%   Entries (matlab row i, paper index j = i-1):
%       diag  : 2/(2j+1) + 2/(2j+5)
%       off+1 : 2/((2j+1)(2j+5)) + 2(j+3)/((2j+5)(2j+7))
%       off+2 : -2/(2j+5)
%       off+3 : -2(j+3) / ((2j+5)(2j+7))
%   (all symmetric)
    n = N - 1;
    C = sparse(n, n);
    for i = 1:n
        j = i - 1;
        C(i, i) = 2/(2*j + 1) + 2/(2*j + 5);
        if i < n
            C(i, i+1) = 2/((2*j+1)*(2*j+5)) + 2*(j+3)/((2*j+5)*(2*j+7));
            C(i+1, i) = C(i, i+1);
        end
        if i < n - 1
            C(i, i+2) = -2/(2*j + 5);
            C(i+2, i) = C(i, i+2);
        end
        if i < n - 2
            C(i, i+3) = -2*(j+3) / ((2*j+5)*(2*j+7));
            C(i+3, i) = C(i, i+3);
        end
    end
end
