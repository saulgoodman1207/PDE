function J_spec = sg_state_jacobian(U, t, U0, lambda, problem, B, Mat) %#ok<INUSD>
%SG_STATE_JACOBIAN Analytic weak-moment Jacobian for state-dependent examples.
    u = Mat.E * U;
    uxx = Mat.D_xx * U;
    uyy = Mat.D_yy * U;
    uxy = Mat.D_xy * U;
    [~, minus_fu] = sg_state_rhs_values(u, lambda, problem);

    coef_xx = (1 - t) * uyy;
    coef_yy = (1 - t) * uxx;
    coef_xy = -2 * (1 - t) * uxy;
    coef_E = (1 - t) * minus_fu + t;

    J_grid = (coef_xx .* Mat.D_xx) ...
           + (coef_yy .* Mat.D_yy) ...
           + (coef_xy .* Mat.D_xy) ...
           + (coef_E .* Mat.E);

    J_spec = sg_disk_weak_moments(J_grid, Mat);
end
