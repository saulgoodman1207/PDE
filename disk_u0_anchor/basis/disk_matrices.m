function M = disk_matrices(B)
%DISK_MATRICES Bundle of Li-Wang radial matrices for the disk basis.
%   M = DISK_MATRICES(B) assembles the five sparse matrices from paper
%   §3.2 (A, B, C) and their k=0 counterparts (A1, C1). Returned struct:
%       M.A  (N-1 x N-1)   stiffness for psi basis (paper eq 3.4)
%       M.A1 (N   x N  )   stiffness for phi basis (k=0)
%       M.B  (N-1 x N-1)   angular coeff for psi  (paper eq 3.5)
%       M.C  (N-1 x N-1)   mass for psi           (paper eq 3.6)
%       M.C1 (N   x N  )   mass for phi (k=0)
%   Phase 1 only uses the fields above; Phase 2 will extend this struct
%   with Hessian-related matrices.
    N = B.N;
    M.A  = matrix_A (N);
    M.A1 = matrix_A1(N);
    M.B  = matrix_B (N);
    M.C  = matrix_C (N);
    M.C1 = matrix_C1(N);
end
