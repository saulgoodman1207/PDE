function [R_spec, R_grid] = disk_ma_residual(U, t, U0, lambda, B, Mat)
%DISK_MA_RESIDUAL u0-anchor Monge-Ampere residual on the disk.
%   [R_spec, R_grid] = DISK_MA_RESIDUAL(U, t, U0, lambda, B, Mat)
%   evaluates
%
%       (1 - t) * (det(D2 u) - lambda * (1 + u^4)) + t * (u - u0)
%
%   on the polar tensor grid, then forms the discrete weighted quadrature
%   projection with the polar-Jacobian weights. This is the Phase 2a
%   pseudospectral residual; nonlinear dealiased integration is deferred.
    N = B.N;
    M = B.M;
    nr = N + 1;
    nt = 4 * M + 1;

    u = Mat.E * U;
    u0_grid = Mat.E * U0;
    uxx = Mat.D_xx * U;
    uyy = Mat.D_yy * U;
    uxy = Mat.D_xy * U;

    ma_term = uxx .* uyy - uxy.^2 - lambda * (1 + u.^4);
    anchor_term = u - u0_grid;
    R_grid = (1 - t) * ma_term + t * anchor_term;

    w_quad = zeros(nr * nt, 1);
    for i = 1:nr
        row = (i - 1) * nt + (1:nt);
        w_quad(row) = B.wtx(i) * B.wty * B.rtx(i);
    end

    R_spec = Mat.E.' * (w_quad .* R_grid);
end
