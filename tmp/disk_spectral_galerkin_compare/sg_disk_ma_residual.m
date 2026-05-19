function [R_spec, R_grid] = sg_disk_ma_residual(U, t, U0, lambda, B, Mat) %#ok<INUSD>
%SG_DISK_MA_RESIDUAL Weak-moment spectral-Galerkin disk MA residual.
%   This experimental comparator evaluates the same strong Monge-Ampere
%   residual as disk_ma_residual on the polar tensor grid, but returns the
%   Galerkin weak moments E' * W * R_grid instead of G \ (E' * W * R_grid).
    u = Mat.E * U;
    u0_grid = Mat.E * U0;
    uxx = Mat.D_xx * U;
    uyy = Mat.D_yy * U;
    uxy = Mat.D_xy * U;

    ma_term = uxx .* uyy - uxy.^2 - lambda * (1 + u.^4);
    anchor_term = u - u0_grid;
    R_grid = (1 - t) * ma_term + t * anchor_term;

    R_spec = sg_disk_weak_moments(R_grid, Mat);
end
