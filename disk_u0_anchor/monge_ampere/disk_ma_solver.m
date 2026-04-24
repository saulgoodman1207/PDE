function result = disk_ma_solver(U_init, U0, lambda, B, Mat, opts)
%DISK_MA_SOLVER Fixed-step t-homotopy + Newton driver for disk MA.
%   result = DISK_MA_SOLVER(U_init, U0, lambda, B, Mat, opts) walks t from
%   opts.t_start to opts.t_end, retrying failed levels with step halving.
    if nargin < 6
        opts = struct();
    end
    opts = apply_solver_defaults(opts);

    t_schedule = linspace(opts.t_start, opts.t_end, opts.n_steps + 1);
    U = U_init;
    t_values = zeros(0, 1);
    residuals = zeros(0, 1);
    iters = zeros(0, 1);

    [U, info] = disk_ma_newton(U, t_schedule(1), U0, lambda, B, Mat, opts.newton);
    [t_values, residuals, iters] = append_level( ...
        t_values, residuals, iters, t_schedule(1), info);
    if ~info.converged
        result = package_result(U, false, 'Initial level did not converge', ...
                                t_values, residuals, iters);
        return;
    end

    idx = 1;
    while idx < numel(t_schedule)
        t_prev = t_schedule(idx);
        t_next = t_schedule(idx + 1);
        step = t_next - t_prev;
        accepted = false;
        t_try = t_next;

        for h = 0:opts.max_halvings
            t_try = t_prev + step;
            [U_try, info] = disk_ma_newton(U, t_try, U0, lambda, B, Mat, opts.newton);
            if info.converged
                U = U_try;
                [t_values, residuals, iters] = append_level( ...
                    t_values, residuals, iters, t_try, info);
                accepted = true;

                if abs(t_try - t_next) <= 1e-14
                    idx = idx + 1;
                else
                    t_schedule = [t_schedule(1:idx), t_try, t_schedule(idx+1:end)]; %#ok<AGROW>
                    idx = idx + 1;
                end
                break;
            end
            step = step / 2;
        end

        if ~accepted
            result = package_result(U, false, ...
                sprintf('Newton failed at t=%.3e after %d halvings', ...
                        t_try, opts.max_halvings), ...
                t_values, residuals, iters);
            return;
        end
    end

    result = package_result(U, true, 'ok', t_values, residuals, iters);
end

function opts = apply_solver_defaults(opts)
    defaults = struct( ...
        't_start', 1.0, ...
        't_end', 0.0, ...
        'n_steps', 10, ...
        'max_halvings', 6);
    opts = apply_defaults(opts, defaults);
    if ~isfield(opts, 'newton') || isempty(opts.newton)
        opts.newton = struct();
    end
    opts.newton = apply_defaults(opts.newton, struct('tol', 1e-10, 'max_iter', 20));
end

function s = apply_defaults(s, defaults)
    names = fieldnames(defaults);
    for i = 1:numel(names)
        name = names{i};
        if ~isfield(s, name) || isempty(s.(name))
            s.(name) = defaults.(name);
        end
    end
end

function [t_values, residuals, iters] = append_level(t_values, residuals, iters, t, info)
    t_values(end+1, 1) = t;
    residuals(end+1, 1) = info.residual;
    iters(end+1, 1) = info.iter;
end

function result = package_result(U, success, reason, t_values, residuals, iters)
    result = struct( ...
        'U_final', U, ...
        'success', success, ...
        'reason', reason, ...
        't_values', t_values, ...
        'residual_history', residuals, ...
        'newton_iters', iters);
end
