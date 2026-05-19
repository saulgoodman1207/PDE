function [rhs, minus_fu, minus_fux, minus_fuy] = sg_example6_rhs_values(u, ux, uy, lambda)
%SG_EXAMPLE6_RHS_VALUES RHS and derivatives for det(D2u)-f(u,grad u).
    grad_sq = ux.^2 + uy.^2;
    one_plus_grad_sq = 1 + grad_sq;
    exp_factor = exp(-2 * u);
    rhs = lambda^2 * exp_factor .* (one_plus_grad_sq .^ 2);
    minus_fu = 2 * rhs;
    grad_coef = -4 * lambda^2 * exp_factor .* one_plus_grad_sq;
    minus_fux = grad_coef .* ux;
    minus_fuy = grad_coef .* uy;
end
