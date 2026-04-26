function M = disk_matrices(B)
%DISK_MATRICES Li-Wang radial matrices plus Phase 2 grid operators.
%   M = DISK_MATRICES(B) returns Phase 1 Laplacian matrices
%   A, A1, B, C, C1 and Phase 2 value/Hessian matrices
%   E, D_r, D_t, D_xx, D_yy, D_xy. It also caches the polar-quadrature
%   L2 mass Gram matrix for projecting grid residuals into coefficient
%   space.
    N = B.N;
    M.A  = matrix_A (N);
    M.A1 = matrix_A1(N);
    M.B  = matrix_B (N);
    M.C  = matrix_C (N);
    M.C1 = matrix_C1(N);

    M.E = matrix_E(B);
    M.D_r = matrix_D_r(B);
    M.D_t = matrix_D_t(B);
    [M.D_xx, M.D_yy, M.D_xy] = matrix_D_cart(B);
    M.quad_weights = disk_quadrature_weights(B);
    M.L2_mass = M.E.' * (M.quad_weights .* M.E);
    M.L2_mass = 0.5 * (M.L2_mass + M.L2_mass.');
    M.L2_mass_chol = chol(M.L2_mass, 'lower');
end
