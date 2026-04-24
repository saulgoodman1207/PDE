function J_spec = disk_ma_jacobian(U, t, U0, lambda, B, Mat) %#ok<INUSD>
%DISK_MA_JACOBIAN Analytic Jacobian of disk_ma_residual with respect to U.
%   The pointwise derivative is
%
%       (1-t) * (diag(uyy)D_xx + diag(uxx)D_yy - 2diag(uxy)D_xy
%                - 4lambda diag(u.^3)E) + tE.
%
%   The returned matrix is Galerkin-projected with the same quadrature
%   weights used by disk_ma_residual.
    N = B.N;
    M = B.M;
    nr = N + 1;
    nt = 4 * M + 1;

    u = Mat.E * U;
    uxx = Mat.D_xx * U;
    uyy = Mat.D_yy * U;
    uxy = Mat.D_xy * U;

    w_quad = zeros(nr * nt, 1);
    for i = 1:nr
        row = (i - 1) * nt + (1:nt);
        w_quad(row) = B.wtx(i) * B.wty * B.rtx(i);
    end

    coef_xx = (1 - t) * uyy;
    coef_yy = (1 - t) * uxx;
    coef_xy = -2 * (1 - t) * uxy;
    coef_E = -4 * lambda * (1 - t) * (u.^3) + t;

    J_grid = (coef_xx .* Mat.D_xx) ...
           + (coef_yy .* Mat.D_yy) ...
           + (coef_xy .* Mat.D_xy) ...
           + (coef_E .* Mat.E);

    J_spec = Mat.E.' * (w_quad .* J_grid);
end
