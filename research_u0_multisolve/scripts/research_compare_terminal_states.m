function research_compare_terminal_states(results_dir)
%RESEARCH_COMPARE_TERMINAL_STATES  Re-analyse terminal states from a multi-u0 sweep.
%
%   research_compare_terminal_states()
%   research_compare_terminal_states('path/to/multi_u0_sweep_paper_example_5_1')
%
% Reads the sweep summary CSV produced by run_multi_u0_sweep, displays
% convergence statistics and the pairwise L-inf distance matrix, and
% flags candidate different-solution pairs (delta_inf > 1e-4).

    if nargin < 1
        repo_root = fileparts(fileparts(fileparts(mfilename('fullpath'))));
        results_dir = fullfile(repo_root, 'research_u0_multisolve', ...
            'results', 'multi_u0_sweep_paper_example_5_1');
    end

    summary_dir = fullfile(results_dir, 'summary');

    %% 1. Summary table
    summary_file = fullfile(summary_dir, 'multi_u0_sweep_summary.csv');
    assert(isfile(summary_file), 'Summary file not found: %s', summary_file);

    T = readtable(summary_file);
    fprintf('\n=== Multi-u0 sweep results (%d candidates) ===\n', height(T));
    fprintf('Converged: %d / %d\n', sum(T.converged), height(T));
    fprintf('\n');

    % display key columns
    disp(T(:, {'u0_label', 'converged', 'final_residual', 'cont_l2_error', ...
               'psd_ratio', 'lambda_min'}));

    %% 2. Distance matrix
    dist_file = fullfile(summary_dir, 'pairwise_distance_linf.csv');
    if ~isfile(dist_file)
        fprintf('No distance matrix file found. Skipping pairwise analysis.\n');
        return;
    end

    D = readtable(dist_file, 'ReadRowNames', true);
    dist_vals = table2array(D);
    labels = D.Properties.RowNames;
    n = numel(labels);

    fprintf('\n=== Pairwise L-inf distance matrix ===\n');
    disp(D);

    %% 3. Flag candidate different solutions
    threshold = 1e-4;
    [row, col] = find(triu(dist_vals > threshold, 1));

    if isempty(row)
        fprintf('\nNo candidate pairs with delta_inf > %.0e.\n', threshold);
        fprintf('All converged runs appear to reach the same terminal state.\n');
    else
        fprintf('\n=== Candidate different solutions (delta_inf > %.0e) ===\n', threshold);
        for k = 1:numel(row)
            fprintf('  %s  vs  %s : %.2e\n', ...
                labels{row(k)}, labels{col(k)}, dist_vals(row(k), col(k)));
        end
        fprintf('\nThese pairs should be verified with N-convergence (Phase 3).\n');
    end

    %% 4. Cluster summary
    fprintf('\n=== Clustering by threshold %.0e ===\n', threshold);
    cluster_id = zeros(n, 1);
    next_cluster = 1;
    for i = 1:n
        if cluster_id(i) == 0
            cluster_id(i) = next_cluster;
            for j = i+1:n
                if dist_vals(i, j) <= threshold && cluster_id(j) == 0
                    cluster_id(j) = next_cluster;
                end
            end
            next_cluster = next_cluster + 1;
        end
    end

    for c = 1:max(cluster_id)
        members = labels(cluster_id == c);
        fprintf('  Cluster %d: %s\n', c, strjoin(members, ', '));
    end
end
