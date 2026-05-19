function out = run_sg_example6_prolong_ladder(varargin)
%RUN_SG_EXAMPLE6_PROLONG_LADDER Run Example 6 with SG weak moments.
%   At every N/M level, the existing new-framework ODE-root profiles are
%   projected into the current basis.  Accepted convex solutions from the
%   previous level are also L2-transferred and corrected with the SG
%   weak-moment Newton solve.
    paths = sg_add_paths();
    cfg = parse_inputs(varargin{:});
    output_dir = make_output_dir(paths.worktree_root, cfg.output_root);

    fprintf('SG Example 6 prolong ladder\n');
    fprintf('N grid: %s\n', strjoin(string(cfg.N_grid), ','));
    fprintf('M grid: %s\n', strjoin(string(cfg.M_grid), ','));
    fprintf('Rich gallery at entrance: %d (%s)\n', ...
        cfg.include_rich_gallery, string(cfg.gallery_profile));
    fprintf('Output dir: %s\n', output_dir);

    all_rows = {};
    summary_rows = {};
    solutions = {};
    case_id = 0;

    for spec_idx = 1:numel(cfg.specs)
        spec = cfg.specs(spec_idx);
        prior = {};
        fprintf('\n[%d/%d] lambda=%.15g roots=%s\n', spec_idx, ...
            numel(cfg.specs), spec.lambda, strjoin(string(spec.root_indices), ','));

        for level_idx = 1:numel(cfg.N_grid)
            N = cfg.N_grid(level_idx);
            M = cfg.M_grid(level_idx);
            B = disk_basis_build(N, M);
            Mat = disk_matrices(B);

            anchors = make_ode_root_anchors(spec, B, Mat);
            if level_idx == 1 && cfg.include_rich_gallery
                anchors = [sg_example6_rich_gallery_anchors( ...
                    spec.lambda, B, Mat, cfg); anchors]; %#ok<AGROW>
            end
            if level_idx > 1
                anchors = [anchors; prolong_prior_anchors(prior, B, Mat)]; %#ok<AGROW>
            end
            fprintf('LEVEL lambda=%.15g N=%d M=%d anchors=%d\n', ...
                spec.lambda, N, M, numel(anchors));

            level_records = {};
            level_solutions = {};
            for j = 1:numel(anchors)
                case_id = case_id + 1;
                anchor = anchors{j};
                result = sg_example6_solver(anchor.U0, anchor.U0, ...
                    spec.lambda, B, Mat, cfg.solver_opts);
                diag = example6_diagnostics(result.U_final, anchor.U0, ...
                    spec.lambda, B, Mat);
                final_residual = final_history_value(result.residual_history);
                accepted = result.success && final_residual <= cfg.accepted_spec_tol;
                final_convex = diag.min_hessian_eig >= cfg.final_convex_tol;
                l2_norm = sqrt(max(0, result.U_final.' * Mat.L2_mass * result.U_final));

                row = struct( ...
                    'case_id', case_id, ...
                    'lambda', spec.lambda, ...
                    'spec_tag', string(spec.tag), ...
                    'level_idx', level_idx, ...
                    'N', N, ...
                    'M', M, ...
                    'anchor', string(anchor.label), ...
                    'source_label', string(anchor.source_label), ...
                    'source_root_idx', anchor.source_root_idx, ...
                    'anchor_family', string(anchor.anchor_family), ...
                    'evidence_role', string(anchor.evidence_role), ...
                    'success', logical(result.success), ...
                    'accepted', logical(accepted), ...
                    'final_convex', logical(final_convex), ...
                    'final_residual_sg_inf', final_residual, ...
                    'current_l2_coeff_residual_inf', diag.current_l2_coeff_residual_inf, ...
                    'grid_residual_inf', diag.grid_residual_inf, ...
                    'min_hessian_eig', diag.min_hessian_eig, ...
                    'max_hessian_eig', diag.max_hessian_eig, ...
                    'u_min', diag.u_min, ...
                    'u_max', diag.u_max, ...
                    'l2_norm', l2_norm, ...
                    'last_t', final_history_value(result.t_values), ...
                    'newton_total_iters', sum(result.newton_iters), ...
                    'reason', string(result.reason));
                all_rows{end+1, 1} = row; %#ok<AGROW>
                level_records{end+1, 1} = row; %#ok<AGROW>
                solutions{end+1, 1} = result.U_final; %#ok<AGROW>
                level_solutions{end+1, 1} = result.U_final; %#ok<AGROW>

                fprintf('  case %04d %-34s success=%d acc=%d convex=%d sg=%.3e l2=%.3e grid=%.3e umin=%.6g\n', ...
                    case_id, anchor.label, result.success, accepted, ...
                    final_convex, final_residual, ...
                    diag.current_l2_coeff_residual_inf, diag.grid_residual_inf, ...
                    diag.u_min);
            end

            level_table = rows_to_table(level_records);
            cluster_info = cluster_level(level_table, level_solutions, Mat, cfg.cluster_tol);
            summary_rows{end+1, 1} = struct( ... %#ok<AGROW>
                'lambda', spec.lambda, ...
                'spec_tag', string(spec.tag), ...
                'N', N, ...
                'M', M, ...
                'case_count', height(level_table), ...
                'accepted_count', sum(level_table.accepted), ...
                'accepted_convex_count', sum(level_table.accepted & level_table.final_convex), ...
                'accepted_convex_cluster_count', cluster_info.cluster_count, ...
                'u_min_values', string(strjoin(string(cluster_info.u_mins), ';')), ...
                'max_sg_residual', max_or_nan(level_table.final_residual_sg_inf(level_table.accepted)), ...
                'max_l2_residual', max_or_nan(level_table.current_l2_coeff_residual_inf(level_table.accepted)), ...
                'max_grid_residual', max_or_nan(level_table.grid_residual_inf(level_table.accepted)), ...
                'min_hessian_eig', min_or_nan(level_table.min_hessian_eig(level_table.accepted & level_table.final_convex)));

            prior = accepted_convex_prior(level_table, level_solutions, B, Mat);
            if isempty(prior)
                fprintf('  no accepted-convex representatives to prolong; next level will use fresh ODE roots only.\n');
            end
        end
    end

    case_table = rows_to_table(all_rows);
    summary_table = rows_to_table(summary_rows);
    writetable(case_table, fullfile(output_dir, 'case_table.csv'));
    writetable(summary_table, fullfile(output_dir, 'summary_table.csv'));
    out = struct('output_dir', output_dir, 'cfg', cfg, ...
        'case_table', case_table, 'summary_table', summary_table, ...
        'solutions', {solutions});
    save(fullfile(output_dir, 'run_metadata.mat'), 'out', '-v7.3');
    write_readme(fullfile(output_dir, 'README.md'), out);
end

function cfg = parse_inputs(varargin)
    cfg = struct();
    cfg.N_grid = [6, 8, 10, 12, 14, 16];
    cfg.M_grid = [6, 6, 6, 6, 10, 12];
    cfg.output_root = fullfile('output', 'disk_sg_example6_prolong_ladder');
    cfg.include_rich_gallery = false;
    cfg.gallery_profile = "base";
    cfg.initial_convex_margin = 1e-4;
    cfg.accepted_spec_tol = 1e-8;
    cfg.final_convex_tol = -1e-8;
    cfg.cluster_tol = 1e-3;
    cfg.solver_opts = struct('t_start', 1.0, 't_end', 0.0, ...
        'n_steps', 20, 'max_halvings', 8, ...
        'newton', struct('tol', 1e-10, 'max_iter', 30, ...
                         'line_search_min', 1e-8));
    cfg.specs = default_specs();

    if mod(numel(varargin), 2) ~= 0
        error('run_sg_example6_prolong_ladder:badInputs', ...
            'Options must be name-value pairs.');
    end
    for k = 1:2:numel(varargin)
        name = varargin{k};
        value = varargin{k + 1};
        if ~isfield(cfg, name)
            error('run_sg_example6_prolong_ladder:badOption', ...
                'Unknown option: %s.', name);
        end
        cfg.(name) = value;
    end
    if numel(cfg.M_grid) ~= numel(cfg.N_grid)
        error('run_sg_example6_prolong_ladder:badGrid', ...
            'M_grid must have the same length as N_grid.');
    end
end

function specs = default_specs()
    specs = struct('lambda', {}, 'ode_dir', {}, 'root_indices', {}, 'tag', {});
    specs(end+1) = spec(0.5625, ...
        'output/diagnostic_radial_ode_branches/20260515_201415', [1, 2], ...
        'lam0562500000');
    specs(end+1) = spec(0.56875, ...
        'output/diagnostic_radial_ode_branches/20260515_201415', [1, 2], ...
        'lam0568750000');
    specs(end+1) = spec(0.571875, ...
        'output/diagnostic_radial_ode_branches/20260515_201415', [1, 2], ...
        'lam0571875000');
    specs(end+1) = spec(0.5726806640625, ...
        'output/diagnostic_radial_ode_branches/20260515_212540', [1, 2], ...
        'lam0572680664');
    specs(end+1) = spec(0.572705078125, ...
        'output/diagnostic_radial_ode_branches/20260515_212534', 1, ...
        'lam0572705078');
    specs(end+1) = spec(0.572756958007812, ...
        'output/diagnostic_radial_ode_branches/20260515_213925', 1, ...
        'lam0572756958');
    specs(end+1) = spec(0.572759628295898, ...
        'output/diagnostic_radial_ode_branches/20260515_214833', 1, ...
        'lam0572759628');
end

function s = spec(lambda, ode_dir, root_indices, tag)
    s = struct('lambda', lambda, 'ode_dir', ode_dir, ...
        'root_indices', root_indices, 'tag', tag);
end

function anchors = make_ode_root_anchors(spec, B, Mat)
    anchors = {};
    for root_idx = spec.root_indices(:).'
        profile_csv = fullfile(spec.ode_dir, sprintf( ...
            'radial_profile_lam%04d_root%02d.csv', ...
            round(1000 * spec.lambda), root_idx));
        U0 = profile_csv_to_coefficients(profile_csv, B, Mat);
        anchors{end+1, 1} = struct( ... %#ok<AGROW>
            'label', sprintf('newfw_ode_root%02d_N%02d_M%02d', root_idx, B.N, B.M), ...
            'source_label', sprintf('ode_root%02d', root_idx), ...
            'source_root_idx', root_idx, ...
            'anchor_family', 'native_ode_profile_csv', ...
            'evidence_role', 'native_ode_root_seed', ...
            'U0', U0);
    end
end

function anchors = prolong_prior_anchors(prior, B, Mat)
    anchors = {};
    for i = 1:numel(prior)
        rep = prior{i};
        T = sg_disk_transfer_matrix(rep.B, B, Mat);
        U0 = T * rep.U;
        anchors{end+1, 1} = struct( ... %#ok<AGROW>
            'label', sprintf('prolong_%s_to_N%02d_M%02d', rep.label, B.N, B.M), ...
            'source_label', string(rep.label), ...
            'source_root_idx', rep.source_root_idx, ...
            'anchor_family', 'accepted_convex_representative_prolongation', ...
            'evidence_role', 'accepted_convex_representative', ...
            'U0', U0);
    end
end

function U = profile_csv_to_coefficients(profile_csv, B, Mat)
    profile = readmatrix(profile_csv);
    if size(profile, 2) < 2
        error('run_sg_example6_prolong_ladder:badProfile', ...
            'Profile CSV must contain r,u columns: %s.', profile_csv);
    end
    r_src = profile(:, 1);
    u_src = profile(:, 2);
    [r_src, order] = sort(r_src(:));
    u_src = u_src(order);
    [r_src, unique_idx] = unique(r_src, 'stable');
    u_src = u_src(unique_idx);

    nr = B.N + 1;
    nt = 4 * B.M + 1;
    vals = interp1(r_src, u_src, B.rtx, 'pchip');
    grid = zeros(nr * nt, 1);
    for i = 1:nr
        grid((i - 1) * nt + (1:nt)) = vals(i);
    end
    U = disk_l2_project_grid_function(grid, Mat);
end

function d = example6_diagnostics(U, U0, lambda, B, Mat) %#ok<INUSD>
    [R_sg, R_grid] = sg_example6_residual(U, 0.0, U0, lambda, B, Mat);
    R_l2 = disk_l2_project_coefficients(R_sg, Mat);
    cv = disk_convexity_check(U, Mat);
    u = Mat.E * U;
    d = struct( ...
        'sg_residual_inf', max(abs(R_sg)), ...
        'current_l2_coeff_residual_inf', max(abs(R_l2)), ...
        'grid_residual_inf', max(abs(R_grid)), ...
        'min_hessian_eig', cv.min_eig, ...
        'max_hessian_eig', cv.max_eig, ...
        'u_min', min(u), ...
        'u_max', max(u));
end

function prior = accepted_convex_prior(level_table, level_solutions, B, Mat)
    prior = {};
    if isempty(level_table)
        return;
    end
    keep = find(level_table.accepted & level_table.final_convex);
    for i = keep(:).'
        prior{end+1, 1} = struct( ... %#ok<AGROW>
            'label', char(level_table.anchor(i)), ...
            'source_root_idx', level_table.source_root_idx(i), ...
            'B', B, ...
            'Mat', Mat, ...
            'U', level_solutions{i});
    end
end

function info = cluster_level(level_table, level_solutions, Mat, tol)
    info = struct('cluster_count', 0, 'u_mins', []);
    if isempty(level_table)
        return;
    end
    keep = find(level_table.accepted & level_table.final_convex);
    reps = {};
    u_mins = [];
    for i = keep(:).'
        U = level_solutions{i};
        assigned = false;
        for j = 1:numel(reps)
            if coeff_l2_distance(U, reps{j}, Mat) <= tol
                assigned = true;
                break;
            end
        end
        if ~assigned
            reps{end+1, 1} = U; %#ok<AGROW>
            u_mins(end+1, 1) = -level_table.u_min(i); %#ok<AGROW>
        end
    end
    info.cluster_count = numel(reps);
    info.u_mins = sort(u_mins).';
end

function d = coeff_l2_distance(Ua, Ub, Mat)
    dU = Ua - Ub;
    d = sqrt(max(0, dU.' * Mat.L2_mass * dU));
end

function tbl = rows_to_table(rows)
    if isempty(rows)
        tbl = table();
    else
        tbl = struct2table(vertcat(rows{:}));
    end
end

function value = final_history_value(v)
    if isempty(v)
        value = NaN;
    else
        value = v(end);
    end
end

function value = max_or_nan(v)
    if isempty(v)
        value = NaN;
    else
        value = max(v);
    end
end

function value = min_or_nan(v)
    if isempty(v)
        value = NaN;
    else
        value = min(v);
    end
end

function output_dir = make_output_dir(worktree_root, output_root)
    timestamp = datestr(now, 'yyyymmdd_HHMMSS');
    output_dir = fullfile(worktree_root, output_root, timestamp);
    if ~isfolder(output_dir)
        mkdir(output_dir);
    end
end

function write_readme(path, out)
    fid = fopen(path, 'w');
    if fid < 0
        error('run_sg_example6_prolong_ladder:readme', ...
            'Could not open README.');
    end
    cleaner = onCleanup(@() fclose(fid));
    fprintf(fid, '# SG Example 6 Prolongation Ladder\n\n');
    fprintf(fid, '- Equation: `det(D2u)=lambda^2*exp(-2u)*(1+|grad u|^2)^2`.\n');
    fprintf(fid, '- Discretization: SG weak moments `E''*W*R_grid`.\n');
    fprintf(fid, '- ODE-root seeds: existing new-framework ODE-root radial profiles are projected by discrete L2 projection at every N/M level.\n');
    fprintf(fid, '- Rich gallery at entrance: `%d`, profile `%s`.\n', ...
        out.cfg.include_rich_gallery, string(out.cfg.gallery_profile));
    fprintf(fid, '- Rich gallery content, when enabled: radial amplitude ladder, legacy parabola seeds, RHS Poisson seeds, gradient-aware radial seeds, convex-filtered eigen seeds, and supplementary basin probes.\n');
    fprintf(fid, '- Prolongation: accepted-convex SG representatives are transferred by `G_t^{-1}E_t''W_tE_{src->tgt}`.\n');
    fprintf(fid, '- N grid: `%s`.\n', strjoin(string(out.cfg.N_grid), ', '));
    fprintf(fid, '- M grid: `%s`.\n\n', strjoin(string(out.cfg.M_grid), ', '));
    fprintf(fid, 'Summary CSV: `summary_table.csv`.\n');
    fprintf(fid, 'Case CSV: `case_table.csv`.\n\n');
    if ~isempty(out.summary_table)
        fprintf(fid, '| lambda | N | M | cases | accepted convex | clusters | u-min depths | max SG residual | max L2 residual | max grid residual |\n');
        fprintf(fid, '|---:|---:|---:|---:|---:|---:|---|---:|---:|---:|\n');
        for i = 1:height(out.summary_table)
            r = out.summary_table(i, :);
            fprintf(fid, '| %.15g | %d | %d | %d | %d | %d | `%s` | %.3e | %.3e | %.3e |\n', ...
                r.lambda, r.N, r.M, r.case_count, ...
                r.accepted_convex_count, r.accepted_convex_cluster_count, ...
                r.u_min_values, r.max_sg_residual, ...
                r.max_l2_residual, r.max_grid_residual);
        end
    end
end
