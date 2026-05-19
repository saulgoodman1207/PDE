function anchors = sg_example6_rich_gallery_anchors(lambda, B, Mat, cfg)
%SG_EXAMPLE6_RICH_GALLERY_ANCHORS New-framework-style seeds for SG runs.
%   These anchors mirror the analytic gallery and supplementary basin probes
%   used by the projected pseudospectral Example 6 workflow.  Native ODE-root
%   CSV reinjection is handled by run_sg_example6_prolong_ladder.
    cfg = apply_gallery_defaults(cfg);
    parab_half = make_parab_half(B, Mat);

    anchors = {};
    anchors = [anchors; make_radial_ladder(lambda, parab_half, cfg)]; %#ok<AGROW>
    anchors = [anchors; make_legacy_parabola_anchors(B, Mat)]; %#ok<AGROW>
    anchors = [anchors; make_poisson_anchors(lambda, parab_half, B, Mat, cfg)]; %#ok<AGROW>
    anchors = [anchors; make_gradient_aware_radial_anchors(lambda, B, Mat)]; %#ok<AGROW>
    anchors = [anchors; make_radial_ode_shooting_anchors(lambda, B, Mat)]; %#ok<AGROW>
    anchors = [anchors; make_lambda_continuation_anchors(lambda, B, Mat, cfg)]; %#ok<AGROW>
    anchors = [anchors; make_convex_filtered_eigen_anchors(lambda, parab_half, B, Mat, cfg)]; %#ok<AGROW>
    anchors = [anchors; make_basin_probe_anchors(lambda, parab_half, B, Mat, cfg)]; %#ok<AGROW>
end

function cfg = apply_gallery_defaults(cfg)
    if nargin < 1 || isempty(cfg)
        cfg = struct();
    end
    if ~isfield(cfg, 'gallery_profile')
        cfg.gallery_profile = "base";
    end
    if ~isfield(cfg, 'initial_convex_margin')
        cfg.initial_convex_margin = 1e-4;
    end
    if ~isfield(cfg, 'n_steps')
        cfg.n_steps = 20;
    end
    if ~isfield(cfg, 'max_halvings')
        cfg.max_halvings = 8;
    end
    if ~isfield(cfg, 'newton_tol')
        cfg.newton_tol = 1e-10;
    end
    if ~isfield(cfg, 'newton_max_iter')
        cfg.newton_max_iter = 30;
    end
end

function anchors = make_radial_ladder(lambda, parab_half, cfg)
    anchors = {};
    [multipliers, low_extra, high_extra] = radial_multipliers_for_profile(cfg.gallery_profile);
    for i = 1:numel(multipliers)
        m = multipliers(i);
        if ismember_tol(m, low_extra)
            label = sprintf('lowamp_radial_abslam_m%04d', round(1000 * m));
            family = 'low_amplitude_dense_radial_convex_ladder';
        elseif ismember_tol(m, high_extra)
            label = sprintf('highamp_radial_abslam_m%04d', round(1000 * m));
            family = 'high_amplitude_dense_radial_convex_ladder';
        else
            label = sprintf('radial_abslam_m%04d', round(1000 * m));
            family = 'lambda_scaled_radial_convex_ladder';
        end
        anchors{end+1, 1} = make_anchor(label, abs(lambda) * m * parab_half, ...
            family, 'lambda_scaled_radial_seed'); %#ok<AGROW>
    end
end

function anchors = make_legacy_parabola_anchors(B, Mat)
    anchors = {};
    legacy_parab_neg = make_legacy_normalized_parab_neg(B, Mat);
    legacy_scales = [0.080, 0.100, 0.120, 0.140, ...
        0.160, 0.180, 0.200, 0.240];
    for i = 1:numel(legacy_scales)
        scale = legacy_scales(i);
        anchors{end+1, 1} = make_anchor( ...
            sprintf('legacy_parab_neg_dense_a%04d', round(1000 * scale)), ...
            scale * legacy_parab_neg, ...
            'empirical_legacy_normalized_parabola_absolute_amplitude', ...
            'empirical_absolute_seed'); %#ok<AGROW>
    end
end

function anchors = make_poisson_anchors(lambda, parab_half, B, Mat, cfg)
    anchors = {};
    specs = { ...
        'rhs_poisson_amgm_lower_uref0', ...
            make_rhs_poisson_seed(lambda, 0, B, Mat, 'amgm_lower'), ...
        'rhs_poisson_amgm_lower_fixedpoint_1iter', ...
            make_rhs_poisson_seed(lambda, 1, B, Mat, 'amgm_lower'), ...
        'rhs_poisson_amgm_lower_fixedpoint_2iter', ...
            make_rhs_poisson_seed(lambda, 2, B, Mat, 'amgm_lower'), ...
        'rhs_poisson_isotropic_uref0', ...
            make_rhs_poisson_seed(lambda, 0, B, Mat, 'isotropic'), ...
        'rhs_poisson_isotropic_fixedpoint_1iter', ...
            make_rhs_poisson_seed(lambda, 1, B, Mat, 'isotropic'), ...
        'rhs_poisson_isotropic_fixedpoint_2iter', ...
            make_rhs_poisson_seed(lambda, 2, B, Mat, 'isotropic')};
    radial_center = abs(lambda) * 1.05 * parab_half;
    for i = 1:2:numel(specs)
        [U, raw_min, convexified, alpha, failed] = convexify_seed( ...
            specs{i + 1}, radial_center, Mat, cfg.initial_convex_margin);
        anchor = make_anchor(specs{i}, U, ...
            'rhs_scaled_poisson_semi_implicit_convexified', ...
            'rhs_scaled_poisson_seed');
        anchor.initial_min_hessian_eig_raw = raw_min;
        anchor.convexified = logical(convexified);
        anchor.convexify_alpha = alpha;
        anchor.convexify_failed = logical(failed);
        anchors{end+1, 1} = anchor; %#ok<AGROW>
    end
end

function anchors = make_gradient_aware_radial_anchors(lambda, B, Mat)
    anchors = {};
    amp_multipliers = [0.5, 1.0, 2.0, 4.0, 8.0];
    slope_powers = [2, 3, 4, 6];
    blend = 0.80;
    for i = 1:numel(amp_multipliers)
        m = amp_multipliers(i);
        for j = 1:numel(slope_powers)
            k = slope_powers(j);
            U = gradient_aware_radial_coefficients(abs(lambda) * m, k, blend, B, Mat);
            anchors{end+1, 1} = make_anchor( ...
                sprintf('gradaware_radial_abslam_m%04d_k%02d', round(1000 * m), k), ...
                U, 'gradient_aware_amp_slope_radial_ladder', ...
                'lambda_scaled_radial_slope_seed'); %#ok<AGROW>
        end
    end
end

function anchors = make_radial_ode_shooting_anchors(lambda, B, Mat)
    anchors = {};
    depths = radial_ode_depth_roots(lambda);
    max_roots = min(3, numel(depths));
    for i = 1:max_roots
        depth = depths(i);
        [r_src, u_src, ok, boundary_value] = radial_ode_profile(lambda, depth);
        if ~ok
            continue;
        end
        U = radial_values_to_coefficients(r_src, u_src, B, Mat);
        anchors{end+1, 1} = make_anchor( ...
            sprintf('radial_ode_shoot_root%02d_depth%05d_bdry%+05d', ...
                i, round(10000 * depth), round(10000 * boundary_value)), ...
            U, 'radial_ode_shooting_bvp_seed', ...
            'radial_ode_shooting_seed'); %#ok<AGROW>
    end
end

function anchors = make_lambda_continuation_anchors(lambda, B, Mat, cfg)
    anchors = {};
    target_lambda = abs(lambda);
    if target_lambda <= 0
        return;
    end
    start_lambda = min(0.1, target_lambda);
    lambda_path = lambda_continuation_path(start_lambda, target_lambda);
    start_depths = radial_ode_depth_roots(start_lambda);
    max_roots = min(2, numel(start_depths));
    if max_roots == 0
        return;
    end
    opts = lambda_continuation_solver_options(cfg);
    for root_idx = 1:max_roots
        [r_src, u_src, ok] = radial_ode_profile(start_lambda, start_depths(root_idx));
        if ~ok
            continue;
        end
        U = radial_values_to_coefficients(r_src, u_src, B, Mat);
        result = sg_example6_solver(U, U, lambda_path(1), B, Mat, opts);
        if ~result.success
            continue;
        end
        U = result.U_final;
        success = true;
        for k = 2:numel(lambda_path)
            [U_next, info] = sg_example6_newton( ...
                U, 0, U, lambda_path(k), B, Mat, opts.newton);
            if ~info.converged
                success = false;
                break;
            end
            U = U_next;
        end
        if success
            anchor = make_anchor( ...
                sprintf('lambda_continuation_lam%04d_root%02d', ...
                    round(1000 * target_lambda), root_idx), ...
                U, 'lambda_continuation_from_small_lambda_radial_ode', ...
                'lambda_continuation_seed');
            anchor.source_root_idx = root_idx;
            anchors{end+1, 1} = anchor; %#ok<AGROW>
        end
    end
end

function lambda_path = lambda_continuation_path(start_lambda, target_lambda)
    if abs(target_lambda - start_lambda) <= 1e-14
        lambda_path = target_lambda;
        return;
    end
    n_steps = max(2, min(10, ceil(abs(target_lambda - start_lambda) / 0.1) + 1));
    lambda_path = linspace(start_lambda, target_lambda, n_steps);
end

function opts = lambda_continuation_solver_options(cfg)
    opts = struct( ...
        't_start', 1.0, ...
        't_end', 0.0, ...
        'n_steps', max(8, ceil(cfg.n_steps / 2)), ...
        'max_halvings', cfg.max_halvings, ...
        'newton', struct('tol', cfg.newton_tol, ...
            'max_iter', cfg.newton_max_iter, ...
            'line_search_min', 1e-8));
end

function depths = radial_ode_depth_roots(lambda)
    scan = unique([linspace(1e-4, 0.5, 30), ...
        linspace(0.55, 2.5, 40), linspace(2.75, 8.0, 22)]);
    values = NaN(size(scan));
    for i = 1:numel(scan)
        [~, ~, ok, boundary_value] = radial_ode_profile(lambda, scan(i));
        if ok
            values(i) = boundary_value;
        end
    end
    depths = [];
    for i = 1:(numel(scan) - 1)
        a = scan(i);
        b = scan(i + 1);
        fa = values(i);
        fb = values(i + 1);
        if ~isfinite(fa) || ~isfinite(fb)
            continue;
        end
        if abs(fa) <= 1e-8
            depths(end+1) = a; %#ok<AGROW>
        elseif fa * fb < 0
            depths(end+1) = radial_ode_bisect_depth(lambda, a, b, fa); %#ok<AGROW>
        end
    end
    if isempty(depths)
        finite_idx = find(isfinite(values));
        if ~isempty(finite_idx)
            [~, best_local] = min(abs(values(finite_idx)));
            depths = scan(finite_idx(best_local));
        end
    end
    depths = unique(round(depths * 1e10) / 1e10, 'stable');
end

function depth = radial_ode_bisect_depth(lambda, a, b, fa)
    for it = 1:48
        mid = 0.5 * (a + b);
        [~, ~, ok, fm] = radial_ode_profile(lambda, mid);
        if ~ok || ~isfinite(fm)
            b = mid;
            continue;
        end
        if abs(fm) <= 1e-10
            depth = mid;
            return;
        end
        if fa * fm <= 0
            b = mid;
        else
            a = mid;
            fa = fm;
        end
    end
    depth = 0.5 * (a + b);
end

function [r, u, ok, boundary_value] = radial_ode_profile(lambda, center_depth)
    n = 2000;
    r = linspace(0, 1, n + 1).';
    h = r(2) - r(1);
    y = [-abs(center_depth); 0];
    u = zeros(n + 1, 1);
    u(1) = y(1);
    ok = true;
    for i = 1:n
        [y, ok] = radial_ode_rk4_step(r(i), y, h, lambda);
        if ~ok
            boundary_value = NaN;
            return;
        end
        y(2) = max(y(2), 0);
        u(i + 1) = y(1);
    end
    boundary_value = u(end);
end

function [y_next, ok] = radial_ode_rk4_step(r, y, h, lambda)
    ok = true;
    k1 = radial_ode_rhs(r, y, lambda);
    k2 = radial_ode_rhs(r + 0.5 * h, y + 0.5 * h * k1, lambda);
    k3 = radial_ode_rhs(r + 0.5 * h, y + 0.5 * h * k2, lambda);
    k4 = radial_ode_rhs(r + h, y + h * k3, lambda);
    y_next = y + (h / 6) * (k1 + 2 * k2 + 2 * k3 + k4);
    if any(~isfinite(y_next)) || abs(y_next(1)) > 1e4 || y_next(2) > 1e8
        ok = false;
    end
end

function dy = radial_ode_rhs(r, y, lambda)
    u = y(1);
    w = max(y(2), 0);
    p2 = 2 * w;
    exp_arg = min(max(-2 * u, -80), 80);
    rhs = lambda^2 * exp(exp_arg) * (1 + p2)^2;
    dy = [sqrt(p2); r * rhs];
end

function anchors = make_convex_filtered_eigen_anchors(lambda, parab_half, B, Mat, cfg)
    anchors = {};
    dim = size(Mat.E, 2);
    [~, vectors] = disk_laplace_eig(B, Mat, min(max(8, 4), dim));
    n_use = min(4, size(vectors, 2));
    modes = cell(1, n_use);
    for k = 1:n_use
        modes{k} = canonicalize_mode(vectors(:, k), Mat);
    end

    [multipliers, low_extra, high_extra] = eigen_center_multipliers_for_profile(cfg.gallery_profile);
    for c = 1:numel(multipliers)
        m = multipliers(c);
        U_base = abs(lambda) * m * parab_half;
        for k = 1:numel(modes)
            for sgn = [-1, 1]
                U_dir = sgn * modes{k};
                eps_use = find_convex_eps(U_base, U_dir, Mat, cfg.initial_convex_margin);
                if eps_use <= 1e-10
                    continue;
                end
                U = U_base + eps_use * U_dir;
                if disk_convexity_check(U, Mat).min_eig < cfg.initial_convex_margin
                    eps_use = 0.999 * eps_use;
                    U = U_base + eps_use * U_dir;
                end
                if ismember_tol(m, low_extra)
                    label = sprintf('lowamp_convexeig_abslam_m%04d_k%d_%s_eps%05d', ...
                        round(1000 * m), k, sign_label(sgn), round(10000 * eps_use));
                    family = 'low_amplitude_dense_convex_filtered_eigen_direction';
                elseif ismember_tol(m, high_extra)
                    label = sprintf('highamp_convexeig_abslam_m%04d_k%d_%s_eps%05d', ...
                        round(1000 * m), k, sign_label(sgn), round(10000 * eps_use));
                    family = 'high_amplitude_dense_convex_filtered_eigen_direction';
                else
                    label = sprintf('convexeig_abslam_m%04d_k%d_%s_eps%05d', ...
                        round(1000 * m), k, sign_label(sgn), round(10000 * eps_use));
                    family = 'lambda_scaled_convex_filtered_eigen_direction';
                end
                anchors{end+1, 1} = make_anchor(label, U, family, ...
                    'lambda_scaled_eigen_seed'); %#ok<AGROW>
            end
        end
    end
end

function anchors = make_basin_probe_anchors(lambda, parab_half, B, Mat, cfg)
    anchors = {};
    dim = size(Mat.E, 2);
    [~, vectors] = disk_laplace_eig(B, Mat, min(max(8, 4), dim));
    eig1 = canonicalize_mode(vectors(:, 1), Mat);
    eig3 = canonicalize_mode(vectors(:, min(3, size(vectors, 2))), Mat);

    anchors{end+1, 1} = make_anchor('pure_eig1', eig1, ...
        'supplementary_basin_probe_pure_eigenmode', 'basin_probe'); %#ok<AGROW>
    anchors{end+1, 1} = make_anchor('pure_eig3', eig3, ...
        'supplementary_basin_probe_pure_eigenmode', 'basin_probe'); %#ok<AGROW>

    legacy_parab_neg = make_legacy_normalized_parab_neg(B, Mat);
    blend_alphas = [0.25, 0.50, 0.75];
    for i = 1:numel(blend_alphas)
        alpha = blend_alphas(i);
        U = alpha * (0.16 * legacy_parab_neg) + (1 - alpha) * eig1;
        anchors{end+1, 1} = make_anchor( ...
            sprintf('legacy_nonconvex_blend_a%03d', round(100 * alpha)), ...
            U, 'supplementary_basin_probe_legacy_nonconvex_blend', ...
            'basin_probe'); %#ok<AGROW>
    end

    large_blends = { ...
        'large_eig_blend_abslam_m2_eig1_a4000', 2 * abs(lambda) * parab_half + 4.0 * eig1; ...
        'large_eig_blend_abslam_m4_eig3_a4000', 4 * abs(lambda) * parab_half + 4.0 * eig3};
    for i = 1:size(large_blends, 1)
        anchors{end+1, 1} = make_anchor(large_blends{i, 1}, large_blends{i, 2}, ...
            'supplementary_basin_probe_large_eigen_blend', 'basin_probe'); %#ok<AGROW>
    end

    if is_low_amp_profile(cfg.gallery_profile)
        low_blends = { ...
            'lowamp_small_eig_blend_m0250_eig1_a1000', 0.25 * abs(lambda) * parab_half + 1.0 * eig1; ...
            'lowamp_small_eig_blend_m0500_eig1_a1000', 0.50 * abs(lambda) * parab_half + 1.0 * eig1; ...
            'lowamp_small_eig_blend_m0250_eig3_a1000', 0.25 * abs(lambda) * parab_half + 1.0 * eig3; ...
            'lowamp_small_eig_blend_m0500_eig3_a1000', 0.50 * abs(lambda) * parab_half + 1.0 * eig3};
        for i = 1:size(low_blends, 1)
            anchors{end+1, 1} = make_anchor(low_blends{i, 1}, low_blends{i, 2}, ...
                'supplementary_basin_probe_low_amplitude_small_eigen_blend', ...
                'basin_probe'); %#ok<AGROW>
        end
    end

    if is_high_amp_profile(cfg.gallery_profile)
        high_blends = { ...
            'highamp_large_eig_blend_abslam_m8_eig1_a4000', 8 * abs(lambda) * parab_half + 4.0 * eig1; ...
            'highamp_large_eig_blend_abslam_m8_eig3_a4000', 8 * abs(lambda) * parab_half + 4.0 * eig3; ...
            'highamp_large_eig_blend_abslam_m12_eig1_a4000', 12 * abs(lambda) * parab_half + 4.0 * eig1; ...
            'highamp_large_eig_blend_abslam_m12_eig3_a4000', 12 * abs(lambda) * parab_half + 4.0 * eig3; ...
            'highamp_large_eig_blend_abslam_m16_eig1_a4000', 16 * abs(lambda) * parab_half + 4.0 * eig1; ...
            'highamp_large_eig_blend_abslam_m16_eig3_a4000', 16 * abs(lambda) * parab_half + 4.0 * eig3};
        for i = 1:size(high_blends, 1)
            anchors{end+1, 1} = make_anchor(high_blends{i, 1}, high_blends{i, 2}, ...
                'supplementary_basin_probe_high_amplitude_large_eigen_blend', ...
                'basin_probe'); %#ok<AGROW>
        end
    end
end

function [multipliers, low_extra, high_extra] = radial_multipliers_for_profile(profile)
    base = [0.25, 0.5, ...
        0.70, 0.75, 0.80, 0.85, 0.90, 0.95, 1.00, 1.05, ...
        1.25, 1.5, 2, 3, 4, 6, 8, 12, 16, 24];
    if is_low_amp_profile(profile)
        low_extra = [0.05, 0.08, 0.10, 0.12, 0.15, 0.18, ...
            0.20, 0.30, 0.35, 0.40, 0.45, 0.55, 0.60, 0.65];
    else
        low_extra = [];
    end
    if is_high_amp_profile(profile)
        high_extra = [10, 14, 18, 20, 28, 32, 40, 48, 64];
    else
        high_extra = [];
    end
    multipliers = sort(unique([base, low_extra, high_extra], 'stable'));
end

function [multipliers, low_extra, high_extra] = eigen_center_multipliers_for_profile(profile)
    base = [0.75, 1.05, 2, 4, 8];
    if is_low_amp_profile(profile)
        low_extra = [0.10, 0.15, 0.20, 0.30, 0.50, 0.60];
    else
        low_extra = [];
    end
    if is_high_amp_profile(profile)
        high_extra = [12, 16, 24, 32];
    else
        high_extra = [];
    end
    multipliers = sort(unique([base, low_extra, high_extra], 'stable'));
end

function [U_out, raw_min, convexified, alpha, failed] = convexify_seed(U_raw, U_center, Mat, margin)
    raw_cv = disk_convexity_check(U_raw, Mat);
    raw_min = raw_cv.min_eig;
    convexified = false;
    alpha = 0;
    failed = false;
    U_out = U_raw;
    if raw_min >= margin
        return;
    end
    center_cv = disk_convexity_check(U_center, Mat);
    if center_cv.min_eig < margin
        failed = true;
        return;
    end
    lo = 0;
    hi = 1;
    for it = 1:40
        mid = 0.5 * (lo + hi);
        U_mid = (1 - mid) * U_raw + mid * U_center;
        if disk_convexity_check(U_mid, Mat).min_eig >= margin
            hi = mid;
        else
            lo = mid;
        end
    end
    alpha = hi;
    U_out = (1 - alpha) * U_raw + alpha * U_center;
    convexified = true;
    failed = disk_convexity_check(U_out, Mat).min_eig < margin;
end

function U = make_parab_half(B, Mat)
    nr = B.N + 1;
    nt = 4 * B.M + 1;
    target = zeros(nr * nt, 1);
    for i = 1:nr
        row = (i - 1) * nt + (1:nt);
        target(row) = 0.5 * (B.rtx(i)^2 - 1);
    end
    U = Mat.E \ target;
end

function U = make_rhs_poisson_seed(lambda, update_count, B, Mat, source_mode)
    r_dense = linspace(0, 1, 1601).';
    u_ref = zeros(size(r_dense));
    for it = 0:update_count
        source = rhs_poisson_source_from_reference(r_dense, u_ref, lambda, source_mode);
        u_ref = radial_poisson_values_from_source(r_dense, source);
    end
    U = radial_values_to_coefficients(r_dense, u_ref, B, Mat);
end

function source = rhs_poisson_source_from_reference(r_dense, u_ref, lambda, source_mode)
    u_ref_r = gradient(u_ref, r_dense);
    rhs = lambda^2 * exp(-2 * u_ref) .* (1 + u_ref_r.^2).^2;
    if any(~isfinite(rhs) | rhs < 0)
        error('sg_example6_rich_gallery_anchors:badPoissonSource', ...
            'Poisson seed produced invalid RHS values.');
    end
    switch string(source_mode)
        case "amgm_lower"
            source = sqrt(2 * rhs);
        case "isotropic"
            source = 2 * sqrt(rhs);
        otherwise
            error('sg_example6_rich_gallery_anchors:badPoissonSourceMode', ...
                'Unknown Poisson source mode: %s.', source_mode);
    end
end

function u = radial_poisson_values_from_source(r_dense, source)
    inner = cumtrapz(r_dense, r_dense .* source);
    integrand = zeros(size(r_dense));
    integrand(2:end) = inner(2:end) ./ r_dense(2:end);
    integral_from_zero = cumtrapz(r_dense, integrand);
    u = integral_from_zero - integral_from_zero(end);
end

function U = gradient_aware_radial_coefficients(amplitude, slope_power, blend, B, Mat)
    r_src = linspace(0, 1, 1601).';
    parab = 0.5 * (r_src.^2 - 1);
    steep = (r_src.^(2 * slope_power) - 1) / (2 * slope_power);
    raw = (1 - blend) * parab + blend * steep;
    center_scale = 0.5 / max(abs(raw(1)), eps);
    U = radial_values_to_coefficients(r_src, amplitude * center_scale * raw, B, Mat);
end

function U = radial_values_to_coefficients(r_src, u_src, B, Mat)
    nr = B.N + 1;
    nt = 4 * B.M + 1;
    target = zeros(nr * nt, 1);
    vals = interp1(r_src, u_src, B.rtx, 'pchip');
    for i = 1:nr
        target((i - 1) * nt + (1:nt)) = vals(i);
    end
    U = Mat.E \ target;
end

function U = make_legacy_normalized_parab_neg(B, Mat)
    nr = B.N + 1;
    nt = 4 * B.M + 1;
    target = zeros(nr * nt, 1);
    for i = 1:nr
        target((i - 1) * nt + (1:nt)) = -(1 - B.rtx(i)^2);
    end
    U = Mat.E \ target;
    scale = max(abs(Mat.E * U));
    if scale > 0
        U = U / scale;
    end
end

function U = canonicalize_mode(U, Mat)
    grid_vals = Mat.E * U;
    [scale, idx] = max(abs(grid_vals));
    if scale > 0
        U = U / scale;
        grid_vals = grid_vals / scale;
    end
    if grid_vals(idx) > 0
        U = -U;
    end
end

function eps_abs = find_convex_eps(U_base, U_dir, Mat, margin)
    if disk_convexity_check(U_base, Mat).min_eig < margin
        eps_abs = 0;
        return;
    end
    hi = 1.0;
    hi_cap = 8.0;
    while hi < hi_cap
        if disk_convexity_check(U_base + hi * U_dir, Mat).min_eig < margin
            break;
        end
        hi = 2 * hi;
    end
    if hi >= hi_cap
        if disk_convexity_check(U_base + hi_cap * U_dir, Mat).min_eig >= margin
            eps_abs = hi_cap;
            return;
        end
        hi = hi_cap;
    end
    lo = 0;
    for it = 1:30
        mid = 0.5 * (lo + hi);
        if disk_convexity_check(U_base + mid * U_dir, Mat).min_eig >= margin
            lo = mid;
        else
            hi = mid;
        end
    end
    eps_abs = lo;
end

function anchor = make_anchor(label, U0, anchor_family, evidence_role)
    anchor = struct( ...
        'label', char(label), ...
        'source_label', char(label), ...
        'source_root_idx', NaN, ...
        'anchor_family', char(anchor_family), ...
        'evidence_role', char(evidence_role), ...
        'initial_min_hessian_eig_raw', NaN, ...
        'convexified', false, ...
        'convexify_alpha', 0, ...
        'convexify_failed', false, ...
        'U0', U0);
end

function tf = ismember_tol(x, vals)
    tf = any(abs(vals - x) <= 1e-14);
end

function label = sign_label(sgn)
    if sgn > 0
        label = 'pos';
    else
        label = 'neg';
    end
end

function tf = is_low_amp_profile(profile)
    profile = string(profile);
    tf = profile == "low_amp_dense" || profile == "low_high_amp_dense";
end

function tf = is_high_amp_profile(profile)
    profile = string(profile);
    tf = profile == "high_amp_dense" || profile == "low_high_amp_dense";
end
