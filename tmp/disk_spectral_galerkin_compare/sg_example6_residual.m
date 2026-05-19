function [R_spec, R_grid] = sg_example6_residual(U, t, U0, lambda, B, Mat)
%SG_EXAMPLE6_RESIDUAL Weak-moment residual for Example 6.
%   Example 6 solves det(D2u)=lambda^2*exp(-2u)*(1+|grad u|^2)^2.
    u = Mat.E * U;
    u0_grid = Mat.E * U0;
    [ux, uy] = sg_example6_gradient_values(U, B, Mat);
    uxx = Mat.D_xx * U;
    uyy = Mat.D_yy * U;
    uxy = Mat.D_xy * U;

    det_grid = uxx .* uyy - uxy.^2;
    rhs = sg_example6_rhs_values(u, ux, uy, lambda);
    R_grid = (1 - t) * (det_grid - rhs) + t * (u - u0_grid);

    R_spec = sg_disk_weak_moments(R_grid, Mat);
end
