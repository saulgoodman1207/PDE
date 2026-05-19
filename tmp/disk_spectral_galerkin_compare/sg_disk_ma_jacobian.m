function J_spec = sg_disk_ma_jacobian(U, t, U0, lambda, B, Mat) %#ok<INUSD>
%SG_DISK_MA_JACOBIAN Analytic Jacobian of sg_disk_ma_residual.
%   The pointwise derivative is assembled on the polar grid and then tested
%   against the Fourier-Legendre basis through E' * W.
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

    J_spec = sg_disk_weak_moments(J_grid, Mat);
end
