function C1 = matrix_C1(N)
%MATRIX_C1 Li-Wang radial matrix for phi basis, k = 0 mass contribution.
%   C1 = MATRIX_C1(N) returns a sparse symmetric NxN matrix matching
%   amd.m lines 30–40 (the block invoked as matrix C for the k=0 slot).
    C1 = sparse(N, N);
    for i = 1:N
        j = i - 1;
        C1(i, i) = 4*i / ((2*j + 1) * (2*j + 3));
        if i < N
            C1(i, i+1) = 4 / ((2*j + 1) * (2*j + 3) * (2*j + 5));
            C1(i+1, i) = C1(i, i+1);
        end
        if i < N - 1
            C1(i, i+2) = -2*(i+1) / ((2*j + 3) * (2*j + 5));
            C1(i+2, i) = C1(i, i+2);
        end
    end
end
