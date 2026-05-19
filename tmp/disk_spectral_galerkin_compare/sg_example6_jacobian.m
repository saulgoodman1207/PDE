function J_spec = sg_example6_jacobian(U, t, U0, lambda, B, Mat) %#ok<INUSD>
%SG_EXAMPLE6_JACOBIAN Analytic weak-moment Jacobian for Example 6.
    u = Mat.E * U;
    [D_x, D_y] = sg_example6_gradient_matrices(B, Mat);
    ux = D_x * U;
    uy = D_y * U;
    uxx = Mat.D_xx * U;
    uyy = Mat.D_yy * U;
    uxy = Mat.D_xy * U;
    [~, minus_fu, minus_fux, minus_fuy] = sg_example6_rhs_values( ...
        u, ux, uy, lambda);

    coef_xx = (1 - t) * uyy;
    coef_yy = (1 - t) * uxx;
    coef_xy = -2 * (1 - t) * uxy;
    coef_x = (1 - t) * minus_fux;
    coef_y = (1 - t) * minus_fuy;
    coef_E = (1 - t) * minus_fu + t;

    J_grid = (coef_xx .* Mat.D_xx) ...
           + (coef_yy .* Mat.D_yy) ...
           + (coef_xy .* Mat.D_xy) ...
           + (coef_x .* D_x) ...
           + (coef_y .* D_y) ...
           + (coef_E .* Mat.E);

    J_spec = sg_disk_weak_moments(J_grid, Mat);
end
