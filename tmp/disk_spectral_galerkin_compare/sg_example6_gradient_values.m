function [ux, uy] = sg_example6_gradient_values(U, B, Mat)
%SG_EXAMPLE6_GRADIENT_VALUES Cartesian gradient values on the polar grid.
    [D_x, D_y] = sg_example6_gradient_matrices(B, Mat);
    ux = D_x * U;
    uy = D_y * U;
end
