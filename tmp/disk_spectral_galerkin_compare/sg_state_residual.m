function [R_spec, R_grid] = sg_state_residual(U, t, U0, lambda, problem, B, Mat) %#ok<INUSD>
%SG_STATE_RESIDUAL Weak-moment SG residual for state-dependent disk examples.
    u = Mat.E * U;
    u0_grid = Mat.E * U0;
    uxx = Mat.D_xx * U;
    uyy = Mat.D_yy * U;
    uxy = Mat.D_xy * U;

    det_grid = uxx .* uyy - uxy.^2;
    rhs = sg_state_rhs_values(u, lambda, problem);
    R_grid = (1 - t) * (det_grid - rhs) + t * (u - u0_grid);

    R_spec = sg_disk_weak_moments(R_grid, Mat);
end
