function disk_output_writer(metadata, sweep_table, anchor_results, clusters, output_dir)
%DISK_OUTPUT_WRITER Write Phase 2b disk run summary artifacts.
%   disk_output_writer(metadata, sweep_table, anchor_results, clusters,
%   output_dir) creates summary.md, history.csv, and lambda_sweep.png.
    if ~isfolder(output_dir)
        mkdir(output_dir);
    end

    write_summary(fullfile(output_dir, 'summary.md'), metadata, sweep_table, ...
        anchor_results, clusters);
    write_history(fullfile(output_dir, 'history.csv'), metadata, anchor_results);
    write_lambda_plot(fullfile(output_dir, 'lambda_sweep.png'), metadata, sweep_table);
end

function write_summary(path, metadata, sweep_table, anchor_results, clusters)
    fid = fopen(path, 'w');
    if fid < 0
        error('disk_output_writer:OpenFailed', 'Could not open %s for writing.', path);
    end
    cleanup = onCleanup(@() fclose(fid)); %#ok<NASGU>

    fprintf(fid, '# Disk Phase 2b summary\n\n');

    fprintf(fid, '## Run metadata\n\n');
    metadata_fields = {'N', 'M', 'lambda_star', 'lambda_star_source', ...
        'newton_tol', 'max_homotopy_steps', 'total_cpu_seconds', 'git_hash'};
    for i = 1:numel(metadata_fields)
        name = metadata_fields{i};
        fprintf(fid, '- %s: %s\n', name, format_value(get_field_or(metadata, name, '')));
    end
    fprintf(fid, '\n');

    fprintf(fid, '## Lambda sweep table\n\n');
    write_markdown_table(fid, sweep_table);
    fprintf(fid, '\n');

    fprintf(fid, '## Per-anchor results at lambda*\n\n');
    fprintf(fid, '| anchor_label | success | final_residual | grid_residual_inf | l2_norm | min_hessian_eig | symmetry | cluster_id | failure_reason | failure_newton_reason | failure_jacobian_rcond | failure_jacobian_cond_est |\n');
    fprintf(fid, '| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |\n');
    for i = 1:numel(anchor_results)
        result = anchor_results{i};
        label = get_field_or(result, 'label', sprintf('anchor_%d', i));
        fprintf(fid, '| %s | %s | %s | %s | %s | %s | %s | %s | %s | %s | %s | %s |\n', label, ...
            format_value(get_field_or(result, 'success', '')), ...
            format_value(get_field_or(result, 'final_residual', '')), ...
            format_value(get_field_or(result, 'grid_residual_inf', '')), ...
            format_value(get_field_or(result, 'l2_norm', '')), ...
            format_value(get_field_or(result, 'min_hessian_eig', '')), ...
            format_value(get_field_or(result, 'symmetry', '')), ...
            format_value(get_field_or(result, 'cluster_id', '')), ...
            format_value(get_field_or(result, 'failure_reason', '')), ...
            format_value(get_field_or(result, 'failure_newton_reason', '')), ...
            format_value(get_field_or(result, 'failure_jacobian_rcond', '')), ...
            format_value(get_field_or(result, 'failure_jacobian_cond_est', '')));
    end
    fprintf(fid, '\n');

    fprintf(fid, '## Clusters\n\n');
    fprintf(fid, '| cluster_id | member_anchors | l2_norm_rep | min_hessian_eig_rep | grid_residual_inf_rep | grid_verified | symmetry | accepted |\n');
    fprintf(fid, '| --- | --- | --- | --- | --- | --- | --- | --- |\n');
    accepted_count = 0;
    for i = 1:numel(clusters)
        cluster = clusters{i};
        accepted = logical(get_field_or(cluster, 'accepted', false));
        accepted_count = accepted_count + double(accepted);
        fprintf(fid, '| %s | %s | %s | %s | %s | %s | %s | %s |\n', ...
            format_value(get_field_or(cluster, 'cluster_id', i)), ...
            join_labels(get_field_or(cluster, 'member_anchors', {})), ...
            format_value(get_field_or(cluster, 'l2_norm_rep', '')), ...
            format_value(get_field_or(cluster, 'min_hessian_eig_rep', '')), ...
            format_value(get_field_or(cluster, 'grid_residual_inf_rep', '')), ...
            format_value(get_field_or(cluster, 'grid_verified', '')), ...
            format_value(get_field_or(cluster, 'symmetry', '')), ...
            format_value(accepted));
    end
    fprintf(fid, '\n');

    lambda_star = get_field_or(metadata, 'lambda_star', NaN);
    fprintf(fid, '## Conclusion\n\n');
    fprintf(fid, 'Phase 2b acceptance: %d accepted convex branches at lambda* = %s.\n', ...
        accepted_count, format_value(lambda_star));
end

function write_markdown_table(fid, tbl)
    names = tbl.Properties.VariableNames;
    fprintf(fid, '|');
    for j = 1:numel(names)
        fprintf(fid, ' %s |', names{j});
    end
    fprintf(fid, '\n|');
    for j = 1:numel(names)
        fprintf(fid, ' --- |');
    end
    fprintf(fid, '\n');

    for i = 1:height(tbl)
        fprintf(fid, '|');
        for j = 1:numel(names)
            value = tbl{i, j};
            if iscell(value)
                value = value{1};
            end
            fprintf(fid, ' %s |', format_value(value));
        end
        fprintf(fid, '\n');
    end
end

function write_history(path, ~, anchor_results)
    labels = {};
    lambdas = [];
    t_values = [];
    residuals = [];
    newton_iters = [];
    newton_reasons = {};
    jacobian_rconds = [];
    jacobian_cond_ests = [];
    l2_norms = [];
    min_hessian_eigs = [];
    max_hessian_eigs = [];
    indef_ratios = [];

    for i = 1:numel(anchor_results)
        result = anchor_results{i};
        label = get_field_or(result, 'label', sprintf('anchor_%d', i));
        n = history_length(result);
        for k = 1:n
            labels{end + 1, 1} = label; %#ok<AGROW>
            lambdas(end + 1, 1) = history_value(result, 'lambda', k); %#ok<AGROW>
            t_values(end + 1, 1) = history_value(result, 't', k); %#ok<AGROW>
            residuals(end + 1, 1) = history_value(result, 'residual', k); %#ok<AGROW>
            newton_iters(end + 1, 1) = history_value(result, 'newton_iters', k); %#ok<AGROW>
            newton_reasons{end + 1, 1} = history_text_value(result, 'newton_reason', k); %#ok<AGROW>
            jacobian_rconds(end + 1, 1) = history_value(result, 'jacobian_rcond', k); %#ok<AGROW>
            jacobian_cond_ests(end + 1, 1) = history_value(result, 'jacobian_cond_est', k); %#ok<AGROW>
            l2_norms(end + 1, 1) = history_value(result, 'l2_norm_at_t', k); %#ok<AGROW>
            min_hessian_eigs(end + 1, 1) = history_value(result, 'min_hessian_eig_at_t', k); %#ok<AGROW>
            max_hessian_eigs(end + 1, 1) = history_value(result, 'max_hessian_eig_at_t', k); %#ok<AGROW>
            indef_ratios(end + 1, 1) = history_value(result, 'indef_ratio_at_t', k); %#ok<AGROW>
        end
    end

    history_table = table(labels, lambdas, t_values, residuals, newton_iters, ...
        newton_reasons, jacobian_rconds, jacobian_cond_ests, ...
        l2_norms, min_hessian_eigs, max_hessian_eigs, indef_ratios, ...
        'VariableNames', {'anchor_label', 'lambda', 't', 'residual', ...
        'newton_iters', 'newton_reason', 'jacobian_rcond', ...
        'jacobian_cond_est', 'l2_norm_at_t', 'min_hessian_eig_at_t', ...
        'max_hessian_eig_at_t', 'indef_ratio_at_t'});
    writetable(history_table, path);
end

function write_lambda_plot(path, metadata, sweep_table)
    fig = figure('Visible', 'off');
    cleanup = onCleanup(@() close(fig)); %#ok<NASGU>

    lambda = sweep_table.lambda;
    yyaxis left;
    semilogx(lambda, sweep_table.l2_norm, '-o', 'LineWidth', 1.2);
    ylabel('l2 norm');

    yyaxis right;
    semilogx(lambda, sweep_table.min_hessian_eig, '-s', 'LineWidth', 1.2);
    ylabel('min Hessian eigenvalue');

    xlabel('lambda');
    grid on;
    title('Lambda sweep');

    lambda_star = get_field_or(metadata, 'lambda_star', NaN);
    if isfinite(lambda_star)
        xline(lambda_star, '--k', 'lambda*');
    end

    print(fig, path, '-dpng', '-r150');
end

function n = history_length(result)
    if isfield(result, 'history')
        candidates = {'lambda', 't', 'residual', 'newton_iters', 'l2_norm_at_t', ...
            'min_hessian_eig_at_t', 'max_hessian_eig_at_t', 'indef_ratio_at_t'};
        n = 0;
        for i = 1:numel(candidates)
            if isfield(result.history, candidates{i})
                n = max(n, numel(result.history.(candidates{i})));
            end
        end
        return;
    end

    candidates = {'t_values', 't_history', 'residual_history', 'residuals'};
    n = 0;
    for i = 1:numel(candidates)
        if isfield(result, candidates{i})
            n = max(n, numel(result.(candidates{i})));
        end
    end
end

function value = history_value(result, name, idx)
    value = NaN;
    if ~isfield(result, 'history') || ~isfield(result.history, name)
        return;
    end
    series = result.history.(name);
    if isempty(series)
        value = NaN;
    elseif isscalar(series)
        value = series;
    elseif idx <= numel(series)
        value = series(idx);
    end
end

function value = history_text_value(result, name, idx)
    value = '';
    if ~isfield(result, 'history') || ~isfield(result.history, name)
        return;
    end
    series = result.history.(name);
    if isstring(series)
        series = cellstr(series(:));
    elseif ischar(series)
        series = {series};
    end
    if isempty(series)
        value = '';
    elseif isscalar(series)
        value = series{1};
    elseif idx <= numel(series)
        value = series{idx};
    end
end

function value = get_field_or(s, name, fallback)
    if isstruct(s) && isfield(s, name)
        value = s.(name);
    else
        value = fallback;
    end
end

function text = join_labels(labels)
    if isempty(labels)
        text = '';
        return;
    end
    if ischar(labels)
        text = labels;
        return;
    end
    if isstring(labels)
        labels = cellstr(labels);
    end
    text = labels{1};
    for i = 2:numel(labels)
        text = [text, ', ', labels{i}]; %#ok<AGROW>
    end
end

function text = format_value(value)
    if isstring(value)
        value = char(value);
    end
    if ischar(value)
        text = value;
    elseif islogical(value)
        if isscalar(value)
            text = lower(mat2str(value));
        else
            text = mat2str(value);
        end
    elseif isnumeric(value)
        if isscalar(value)
            text = sprintf('%.15g', value);
        else
            text = mat2str(value);
        end
    else
        text = char(string(value));
    end
end
