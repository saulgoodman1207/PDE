function [rhs, minus_fu] = sg_state_rhs_values(u, lambda, problem)
%SG_STATE_RHS_VALUES RHS and residual derivative for state-dependent examples.
%   minus_fu is the derivative of -RHS(u) with respect to u, so the
%   residual derivative for det(D2u)-RHS(u) contributes minus_fu * delta u.
    equation_id = string(problem.equation_id);
    switch equation_id
        case "u4"
            rhs = lambda * (1 + u.^4);
            minus_fu = -4 * lambda * u.^3;
        case "one_plus_neguq_sq"
            q = problem.q;
            neg_u = -u;
            power_q = neg_u.^q;
            rhs = lambda^2 * (1 + power_q).^2;
            minus_fu = 2 * q * lambda^2 * (1 + power_q) .* neg_u.^(q - 1);
        case "exp_neg_u"
            rhs = lambda * exp(-u);
            minus_fu = lambda * exp(-u);
        otherwise
            error('sgStateRhs:unknownEquation', ...
                'Unknown state-dependent equation_id: %s.', equation_id);
    end
end
