function [U, info] = disk_ma_newton(U, t, U0, lambda, B, Mat, opts)
%DISK_MA_NEWTON Newton inner loop at a fixed homotopy level.
%   [U, info] = DISK_MA_NEWTON(U, t, U0, lambda, B, Mat, opts) solves
%   disk_ma_residual(U, t, U0, lambda, B, Mat) = 0 starting from U.
    if nargin < 7
        opts = struct();
    end
    opts = apply_newton_defaults(opts);

    info = struct('converged', false, 'iter', 0, 'residual', NaN, ...
                  'reason', 'not_started');
    for it = 1:opts.max_iter
        [R, ~] = disk_ma_residual(U, t, U0, lambda, B, Mat);
        res_norm = max(abs(R));
        info.iter = it;
        info.residual = res_norm;
        if res_norm < opts.tol
            info.converged = true;
            info.reason = 'newton_tol_reached';
            return;
        end

        J = disk_ma_jacobian(U, t, U0, lambda, B, Mat);
        dU = -(J \ R);

        alpha = 1.0;
        accepted = false;
        while alpha >= opts.line_search_min
            U_trial = U + alpha * dU;
            [R_trial, ~] = disk_ma_residual(U_trial, t, U0, lambda, B, Mat);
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

    [R, ~] = disk_ma_residual(U, t, U0, lambda, B, Mat);
    info.residual = max(abs(R));
    info.converged = info.residual < opts.tol;
    if info.converged
        info.reason = 'newton_tol_reached';
    else
        info.reason = 'max_iterations_reached';
    end
end

function opts = apply_newton_defaults(opts)
    if ~isfield(opts, 'tol') || isempty(opts.tol)
        opts.tol = 1e-10;
    end
    if ~isfield(opts, 'max_iter') || isempty(opts.max_iter)
        opts.max_iter = 20;
    end
    if ~isfield(opts, 'line_search_min') || isempty(opts.line_search_min)
        opts.line_search_min = 2^-12;
    end
end
