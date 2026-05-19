function tests = test_sg_disk_framework
    tests = functiontests(localfunctions);
end

function setupOnce(~)
    add_project_paths();
end

function test_residual_returns_galerkin_weak_moments(tc)
    B = disk_basis_build(6, 2);
    Mat = disk_matrices(B);
    dim = coefficient_count(B);
    rng(11);
    U = 0.02 * randn(dim, 1);
    U0 = 0.01 * randn(dim, 1);
    t = 0.35;
    lambda = 0.7;

    [R_sg, R_grid] = sg_disk_ma_residual(U, t, U0, lambda, B, Mat);
    [R_l2, R_grid_l2] = disk_ma_residual(U, t, U0, lambda, B, Mat);

    expected_weak = Mat.E.' * (Mat.quad_weights .* R_grid);
    verifyEqual(tc, R_grid, R_grid_l2, 'AbsTol', 1e-13);
    verifyEqual(tc, R_sg, expected_weak, 'AbsTol', 1e-12);
    verifyEqual(tc, R_sg, Mat.L2_mass * R_l2, 'AbsTol', 1e-11);
end

function test_t1_anchor_level_uses_mass_matrix_not_identity(tc)
    B = disk_basis_build(6, 2);
    Mat = disk_matrices(B);
    dim = coefficient_count(B);
    rng(12);
    U = 0.02 * randn(dim, 1);
    U0 = 0.01 * randn(dim, 1);

    [R_sg, R_grid] = sg_disk_ma_residual(U, 1.0, U0, 2.0, B, Mat);
    J_sg = sg_disk_ma_jacobian(U, 1.0, U0, 2.0, B, Mat);

    verifyEqual(tc, R_grid, Mat.E * (U - U0), 'AbsTol', 1e-13);
    verifyEqual(tc, R_sg, Mat.L2_mass * (U - U0), 'AbsTol', 1e-12);
    verifyEqual(tc, J_sg, Mat.L2_mass, 'AbsTol', 1e-12);
end

function test_jacobian_matches_finite_difference(tc)
    B = disk_basis_build(6, 2);
    Mat = disk_matrices(B);
    dim = coefficient_count(B);
    rng(13);
    U = 0.01 * randn(dim, 1);
    U0 = 0.01 * randn(dim, 1);
    t = 0.4;
    lambda = 1.2;

    J_ana = sg_disk_ma_jacobian(U, t, U0, lambda, B, Mat);
    eps_ = 1e-6;
    J_fd = zeros(dim, dim);
    for k = 1:dim
        e = zeros(dim, 1);
        e(k) = 1;
        Rp = sg_disk_ma_residual(U + eps_ * e, t, U0, lambda, B, Mat);
        Rm = sg_disk_ma_residual(U - eps_ * e, t, U0, lambda, B, Mat);
        J_fd(:, k) = (Rp - Rm) / (2 * eps_);
    end

    denom = max(abs(J_ana(:))) + eps;
    rel = max(abs(J_ana(:) - J_fd(:))) / denom;
    verifyLessThan(tc, rel, 1e-6);
end

function test_transfer_matrix_matches_target_l2_projection(tc)
    B_src = disk_basis_build(4, 1);
    B_tgt = disk_basis_build(6, 2);
    Mat_tgt = disk_matrices(B_tgt);
    rng(14);
    U_src = 0.1 * randn(coefficient_count(B_src), 1);

    T = sg_disk_transfer_matrix(B_src, B_tgt, Mat_tgt);
    U_tgt = T * U_src;

    values_on_target = sg_disk_eval_on_grid(U_src, B_src, B_tgt);
    expected = disk_l2_project_grid_function(values_on_target, Mat_tgt);
    verifyEqual(tc, U_tgt, expected, 'AbsTol', 1e-12);
end

function test_transfer_matrix_is_identity_on_same_space(tc)
    B = disk_basis_build(5, 2);
    Mat = disk_matrices(B);
    T = sg_disk_transfer_matrix(B, B, Mat);

    verifyEqual(tc, T, eye(coefficient_count(B)), 'AbsTol', 1e-11);
end

function test_solver_converges_from_zero_anchor_small_lambda(tc)
    B = disk_basis_build(8, 2);
    Mat = disk_matrices(B);
    dim = coefficient_count(B);
    U0 = zeros(dim, 1);
    opts = struct( ...
        't_start', 1.0, ...
        't_end', 0.0, ...
        'n_steps', 10, ...
        'max_halvings', 6, ...
        'newton', struct('tol', 1e-9, 'max_iter', 25));
    lambda = 0.1;

    result = sg_disk_ma_solver(U0, U0, lambda, B, Mat, opts);
    [R_l2, R_grid] = disk_ma_residual(result.U_final, 0.0, U0, lambda, B, Mat);

    verifyTrue(tc, result.success, ...
        sprintf('solver did not converge: %s', result.reason));
    verifyLessThan(tc, result.residual_history(end), 1e-8);
    verifyLessThan(tc, max(abs(R_l2)), 1e-7);
    verifyLessThan(tc, max(abs(R_grid)), 1e-4);
end

function test_example6_jacobian_matches_finite_difference(tc)
    B = disk_basis_build(5, 2);
    Mat = disk_matrices(B);
    dim = coefficient_count(B);
    rng(21);
    U = -0.05 + 0.005 * randn(dim, 1);
    U0 = -0.03 + 0.005 * randn(dim, 1);
    t = 0.42;
    lambda = 0.5;

    J = sg_example6_jacobian(U, t, U0, lambda, B, Mat);
    dU = randn(dim, 1);
    dU = dU / norm(dU);
    h = 1e-6;
    Rp = sg_example6_residual(U + h * dU, t, U0, lambda, B, Mat);
    Rm = sg_example6_residual(U - h * dU, t, U0, lambda, B, Mat);
    fd = (Rp - Rm) / (2 * h);
    jd = J * dU;

    rel = max(abs(fd - jd)) / max(1, max(abs(jd)));
    verifyLessThan(tc, rel, 1e-7);
end

function test_state_jacobian_matches_finite_difference(tc)
    B = disk_basis_build(5, 2);
    Mat = disk_matrices(B);
    dim = coefficient_count(B);
    rng(31);
    U = -0.08 + 0.004 * randn(dim, 1);
    U0 = -0.04 + 0.004 * randn(dim, 1);
    t = 0.37;
    lambda = 0.9;
    problems = { ...
        struct('equation_id', "u4"), ...
        struct('equation_id', "one_plus_neguq_sq", 'q', 2), ...
        struct('equation_id', "one_plus_neguq_sq", 'q', 3), ...
        struct('equation_id', "exp_neg_u")};

    for i = 1:numel(problems)
        problem = problems{i};
        J = sg_state_jacobian(U, t, U0, lambda, problem, B, Mat);
        dU = randn(dim, 1);
        dU = dU / norm(dU);
        h = 1e-6;
        Rp = sg_state_residual(U + h * dU, t, U0, lambda, problem, B, Mat);
        Rm = sg_state_residual(U - h * dU, t, U0, lambda, problem, B, Mat);
        fd = (Rp - Rm) / (2 * h);
        jd = J * dU;

        rel = max(abs(fd - jd)) / max(1, max(abs(jd)));
        verifyLessThan(tc, rel, 1e-7, ...
            sprintf('finite-difference mismatch for %s', problem.equation_id));
    end
end

function test_state_residual_returns_weak_moments(tc)
    B = disk_basis_build(5, 2);
    Mat = disk_matrices(B);
    dim = coefficient_count(B);
    rng(32);
    U = -0.1 + 0.01 * randn(dim, 1);
    U0 = -0.05 + 0.01 * randn(dim, 1);
    problem = struct('equation_id', "one_plus_neguq_sq", 'q', 2);

    [R_sg, R_grid] = sg_state_residual(U, 0.25, U0, 0.7, problem, B, Mat);
    expected = Mat.E.' * (Mat.quad_weights .* R_grid);

    verifyEqual(tc, R_sg, expected, 'AbsTol', 1e-12);
end

function test_example6_reinjects_ode_roots_at_each_level(tc)
    paths = sg_add_paths();
    spec = struct( ...
        'lambda', 0.5625, ...
        'ode_dir', fullfile(paths.worktree_root, ...
            'output', 'diagnostic_radial_ode_branches', '20260515_201415'), ...
        'root_indices', [1, 2], ...
        'tag', 'test_lam0562500000');

    out = run_sg_example6_prolong_ladder( ...
        'specs', spec, ...
        'N_grid', [6, 8], ...
        'M_grid', [6, 6], ...
        'output_root', fullfile('output', 'disk_sg_example6_reinject_test'));

    level2 = out.case_table(out.case_table.level_idx == 2, :);
    verifyEqual(tc, height(level2), 4);
    verifyEqual(tc, sum(startsWith(level2.anchor, "newfw_ode_root")), 2);
    verifyEqual(tc, sum(startsWith(level2.anchor, "prolong_")), 2);
end

function test_example6_rich_gallery_contains_new_framework_seed_families(tc)
    sg_add_paths();
    B = disk_basis_build(6, 6);
    Mat = disk_matrices(B);

    anchors = sg_example6_rich_gallery_anchors(0.572705078125, B, Mat, ...
        struct('gallery_profile', "base", 'initial_convex_margin', 1e-4));
    labels = string(cellfun(@(a) a.label, anchors, 'UniformOutput', false));
    roles = string(cellfun(@(a) a.evidence_role, anchors, 'UniformOutput', false));

    verifyTrue(tc, any(startsWith(labels, "radial_abslam_")));
    verifyTrue(tc, any(startsWith(labels, "rhs_poisson_amgm_lower_")));
    verifyTrue(tc, any(startsWith(labels, "gradaware_radial_")));
    verifyTrue(tc, any(startsWith(labels, "radial_ode_shoot_")));
    verifyTrue(tc, any(startsWith(labels, "lambda_continuation_")));
    verifyTrue(tc, any(startsWith(labels, "convexeig_abslam_")));
    verifyTrue(tc, any(labels == "pure_eig1"));
    verifyGreaterThan(tc, sum(roles == "basin_probe"), 0);
end

function n = coefficient_count(B)
    n = 2 * B.M * (B.N - 1) + B.N;
end

function add_project_paths()
    this_file = which('test_sg_disk_framework');
    test_dir = fileparts(this_file);
    sg_root = fileparts(test_dir);
    repo_root = fileparts(fileparts(sg_root));
    disk_root = fullfile(repo_root, 'disk_u0_anchor');

    addpath(sg_root);
    addpath(fullfile(disk_root, 'basis'));
    addpath(fullfile(disk_root, 'basis', 'helpers'));
    addpath(fullfile(disk_root, 'monge_ampere'));
    addpath(fullfile(repo_root, 'research_u0_multisolve', 'liwang_reference'));
end
