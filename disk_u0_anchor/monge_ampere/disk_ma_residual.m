function [R_spec, R_grid] = disk_ma_residual(U, t, U0, lambda, B, Mat)
%DISK_MA_RESIDUAL u0-anchor Monge-Ampere residual on the disk.
%   [R_spec, R_grid] = DISK_MA_RESIDUAL(U, t, U0, lambda, B, Mat)
%   evaluates
%
%       (1 - t) * (det(D2 u) - lambda * (1 + u^4)) + t * (u - u0)
%
%   on the polar tensor grid, then returns the complete L2-projected
%   coefficient residual G\(E'*W*R_grid), where G = E'*W*E. Nonlinear
%   dealiased integration is deferred.
    u = Mat.E * U;
    u0_grid = Mat.E * U0;
    uxx = Mat.D_xx * U;
    uyy = Mat.D_yy * U;
    uxy = Mat.D_xy * U;

    ma_term = uxx .* uyy - uxy.^2 - lambda * (1 + u.^4);
    anchor_term = u - u0_grid;
    R_grid = (1 - t) * ma_term + t * anchor_term;

    R_weak = Mat.E.' * (Mat.quad_weights .* R_grid);
    R_spec = disk_l2_project_coefficients(R_weak, Mat);
end
