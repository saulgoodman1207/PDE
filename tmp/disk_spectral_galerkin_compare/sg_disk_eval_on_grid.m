function values = sg_disk_eval_on_grid(U_src, B_src, B_eval)
%SG_DISK_EVAL_ON_GRID Evaluate source coefficients on another polar grid.
    E_cross = sg_disk_cross_eval_matrix(B_src, B_eval);
    if size(E_cross, 2) ~= numel(U_src)
        error('sg_disk_eval_on_grid:dimensionMismatch', ...
            'Expected %d coefficients, got %d.', size(E_cross, 2), numel(U_src));
    end
    values = E_cross * U_src;
end
