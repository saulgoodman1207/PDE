function tbl = disk_lambda_sweep(lambda_grid, U0_anchor, B, Mat, opts)
%DISK_LAMBDA_SWEEP  Single-anchor lambda-sweep + automatic lambda* selection.
%   tbl = DISK_LAMBDA_SWEEP(lambda_grid, U0_anchor, B, Mat, opts) runs
%   disk_ma_solver once per lambda in lambda_grid (anchor and initial U both
%   set to U0_anchor), and returns a table with one row per lambda.
%
%   Columns:
%       lambda, success, final_residual, l2_norm, min_hessian_eig,
%       max_hessian_eig, indef_ratio, newton_iters, cpu_seconds, lambda_star
%
%   Automatic lambda* selection rule: choose the smallest lambda satisfying
%       (1) success == true
%       (2) final_residual <= 1e-8
%       (3) min_hessian_eig >= -1e-8
%       (4) at least one adjacent lambda also satisfies (1)-(3)
%   Mark its row's lambda_star = true; all other rows have lambda_star = false.
%
%   Reference: Phase 2b addendum section C.
    n = numel(lambda_grid);
    lambda          = lambda_grid(:);
    success         = false(n, 1);
    final_residual  = nan(n, 1);
    l2_norm         = nan(n, 1);
    min_hessian_eig = nan(n, 1);
    max_hessian_eig = nan(n, 1);
    indef_ratio     = nan(n, 1);
    newton_iters    = zeros(n, 1);
    cpu_seconds     = zeros(n, 1);

    for i = 1:n
        t0 = tic;
        result = disk_ma_solver(U0_anchor, U0_anchor, lambda(i), B, Mat, opts);
        cpu_seconds(i) = toc(t0);

        success(i) = result.success;
        if ~isempty(result.residual_history)
            final_residual(i) = result.residual_history(end);
        end
        l2_norm(i) = sqrt(disk_l2_distance(result.U_final, ...
                                           zeros(size(result.U_final)), ...
                                           B, Mat)^2);
        cv = disk_convexity_check(result.U_final, Mat);
        min_hessian_eig(i) = cv.min_eig;
        max_hessian_eig(i) = cv.max_eig;
        indef_ratio(i) = cv.indef_ratio;
        newton_iters(i) = sum(result.newton_iters);
    end

    ok = success & (final_residual <= 1e-8) & (min_hessian_eig >= -1e-8);
    lambda_star = false(n, 1);
    [~, lambda_order] = sort(lambda);
    for j = 1:n
        i = lambda_order(j);
        if ~ok(i)
            continue;
        end
        adj_ok = false;
        if j > 1 && ok(lambda_order(j - 1))
            adj_ok = true;
        end
        if j < n && ok(lambda_order(j + 1))
            adj_ok = true;
        end
        if adj_ok
            lambda_star(i) = true;
            break;
        end
    end

    tbl = table(lambda, success, final_residual, l2_norm, ...
                min_hessian_eig, max_hessian_eig, indef_ratio, ...
                newton_iters, cpu_seconds, lambda_star);
end
