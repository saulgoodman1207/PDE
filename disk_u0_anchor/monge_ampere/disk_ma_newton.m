function [U, info] = disk_ma_newton(U, t, U0, lambda, B, Mat, opts)
%DISK_MA_NEWTON Newton inner loop at a fixed homotopy level.
%   [U, info] = DISK_MA_NEWTON(U, t, U0, lambda, B, Mat, opts) solves
%   disk_ma_residual(U, t, U0, lambda, B, Mat) = 0 starting from U.
    if nargin < 7
        opts = struct();
    end
    opts = apply_newton_defaults(opts);

    info = struct('converged', false, 'iter', 0, 'residual', NaN);
    for it = 1:opts.max_iter
        [R, ~] = disk_ma_residual(U, t, U0, lambda, B, Mat);
        res_norm = max(abs(R));
        info.iter = it;
        info.residual = res_norm;
        if res_norm < opts.tol
            info.converged = true;
            return;
        end

        J = disk_ma_jacobian(U, t, U0, lambda, B, Mat);
        U = U - (J \ R);
    end

    [R, ~] = disk_ma_residual(U, t, U0, lambda, B, Mat);
    info.residual = max(abs(R));
    info.converged = info.residual < opts.tol;
end

function opts = apply_newton_defaults(opts)
    if ~isfield(opts, 'tol') || isempty(opts.tol)
        opts.tol = 1e-10;
    end
    if ~isfield(opts, 'max_iter') || isempty(opts.max_iter)
        opts.max_iter = 20;
    end
end
