function J_spec = disk_ma_jacobian(U, t, U0, lambda, B, Mat) %#ok<INUSD>
%DISK_MA_JACOBIAN Analytic Jacobian of disk_ma_residual with respect to U.
%   The pointwise derivative is
%
%       (1-t) * (diag(uyy)D_xx + diag(uxx)D_yy - 2diag(uxy)D_xy
%                - 4lambda diag(u.^3)E) + tE.
%
%   The returned matrix is the complete L2-projected coefficient Jacobian
%   of the residual returned by disk_ma_residual.
    u = Mat.E * U;
    uxx = Mat.D_xx * U;
    uyy = Mat.D_yy * U;
    uxy = Mat.D_xy * U;

    coef_xx = (1 - t) * uyy;
    coef_yy = (1 - t) * uxx;
    coef_xy = -2 * (1 - t) * uxy;
    coef_E = -4 * lambda * (1 - t) * (u.^3) + t;

    J_grid = (coef_xx .* Mat.D_xx) ...
           + (coef_yy .* Mat.D_yy) ...
           + (coef_xy .* Mat.D_xy) ...
           + (coef_E .* Mat.E);

    J_weak = Mat.E.' * (Mat.quad_weights .* J_grid);
    J_spec = disk_l2_project_coefficients(J_weak, Mat);
end
