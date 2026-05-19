function [U, info] = sg_state_newton(U, t, U0, lambda, problem, B, Mat, opts)
%SG_STATE_NEWTON Newton loop for state-dependent weak-moment SG residuals.
    if nargin < 8
        opts = struct();
    end
    opts = apply_newton_defaults(opts);

    info = struct('converged', false, 'iter', 0, 'residual', NaN, ...
                  'reason', 'not_started', ...
                  'jacobian_rcond', NaN, ...
                  'jacobian_cond_est', NaN, ...
                  'last_alpha', NaN);
    for it = 1:opts.max_iter
        [R, ~] = sg_state_residual(U, t, U0, lambda, problem, B, Mat);
        res_norm = max(abs(R));
        info.iter = it;
        info.residual = res_norm;
        if res_norm < opts.tol
            info.converged = true;
            info.reason = 'newton_tol_reached';
            return;
        end

        J = sg_state_jacobian(U, t, U0, lambda, problem, B, Mat);
        info.jacobian_rcond = rcond(J);
        info.jacobian_cond_est = rcond_to_cond(info.jacobian_rcond);
        dU = -(J \ R);

        alpha = 1.0;
        accepted = false;
        while alpha >= opts.line_search_min
            info.last_alpha = alpha;
            U_trial = U + alpha * dU;
            R_trial = sg_state_residual(U_trial, t, U0, lambda, problem, B, Mat);
            trial_norm = max(abs(R_trial));
            if trial_norm < (1 - 1e-4 * alpha) * res_norm
                U = U_trial;
                accepted = true;
                break;
            end
            alpha = alpha / 2;
        end

        if ~accepted
            info.reason = 'line_search_failed';
            return;
        end
    end

    R = sg_state_residual(U, t, U0, lambda, problem, B, Mat);
    info.residual = max(abs(R));
    info.converged = info.residual < opts.tol;
    if info.converged
        info.reason = 'newton_tol_reached';
    else
        info.reason = 'max_iterations_reached';
    end
end

function cond_est = rcond_to_cond(jacobian_rcond)
    if isnan(jacobian_rcond)
        cond_est = NaN;
    elseif jacobian_rcond == 0
        cond_est = Inf;
    else
        cond_est = 1 / jacobian_rcond;
    end
end

function opts = apply_newton_defaults(opts)
    if ~isfield(opts, 'tol') || isempty(opts.tol)
        opts.tol = 1e-10;
    end
    if ~isfield(opts, 'max_iter') || isempty(opts.max_iter)
        opts.max_iter = 30;
    end
    if ~isfield(opts, 'line_search_min') || isempty(opts.line_search_min)
        opts.line_search_min = 1e-8;
    end
end
