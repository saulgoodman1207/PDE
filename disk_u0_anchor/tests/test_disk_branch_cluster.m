function tests = test_disk_branch_cluster()
    tests = functiontests(localfunctions);
end

function test_five_identical_anchors_one_cluster(tc)
    N = 10; M = 3;
    B   = disk_basis_build(N, M);
    Mat = disk_matrices(B);
    dim = 2*M*(N-1) + N;
    rng(2);
    U_common = 0.01 * randn(dim, 1);
    anchor_results = arrayfun(@(i) make_result(sprintf('a%d', i), U_common, 1e-12), ...
        1:5, 'UniformOutput', false);
    clusters = disk_branch_cluster(anchor_results, B, Mat, 1e-3);
    verifyEqual(tc, numel(clusters), 1);
    verifyEqual(tc, sort(clusters{1}.member_anchors), sort({'a1','a2','a3','a4','a5'}));
end

function test_mutually_distant_anchors_five_clusters(tc)
    N = 10; M = 3;
    B   = disk_basis_build(N, M);
    Mat = disk_matrices(B);
    dim = 2*M*(N-1) + N;
    anchor_results = cell(1, 5);
    for i = 1:5
        U = zeros(dim, 1);
        U(M*(N-1) + i) = 1.0;
        anchor_results{i} = make_result(sprintf('a%d', i), U, 1e-12);
    end
    clusters = disk_branch_cluster(anchor_results, B, Mat, 1e-3);
    verifyEqual(tc, numel(clusters), 5);
end

function test_single_link_transitive_closure(tc)
    N = 10; M = 3;
    B   = disk_basis_build(N, M);
    Mat = disk_matrices(B);
    dim = 2*M*(N-1) + N;
    base = zeros(dim, 1); base(M*(N-1) + 1) = 1.0;
    delta1 = zeros(dim, 1); delta1(M*(N-1) + 1) = 5e-4;
    delta2 = zeros(dim, 1); delta2(M*(N-1) + 1) = 5e-4;
    U_A = base;
    U_B = base + delta1;
    U_C = base + delta1 + delta2;
    anchor_results = { ...
        make_result('A', U_A, 1e-12), ...
        make_result('B', U_B, 1e-12), ...
        make_result('C', U_C, 1e-12) ...
    };
    clusters = disk_branch_cluster(anchor_results, B, Mat, 1e-3);
    verifyEqual(tc, numel(clusters), 1);
end

function test_accepted_flag_for_convex_low_residual(tc)
    N = 10; M = 3;
    B   = disk_basis_build(N, M);
    Mat = disk_matrices(B);
    dim = 2*M*(N-1) + N;
    U_convex = zeros(dim, 1);
    anchor_results = { make_result('a1', U_convex, 1e-12, 1e-12) };
    clusters = disk_branch_cluster(anchor_results, B, Mat, 1e-3);
    verifyTrue(tc, clusters{1}.accepted);
end

function test_high_grid_residual_is_reported_separately(tc)
    N = 10; M = 3;
    B   = disk_basis_build(N, M);
    Mat = disk_matrices(B);
    dim = 2*M*(N-1) + N;
    U_convex = zeros(dim, 1);
    anchor_results = { make_result('a1', U_convex, 1e-12, 1e-2) };
    clusters = disk_branch_cluster(anchor_results, B, Mat, 1e-3);
    verifyTrue(tc, clusters{1}.accepted);
    verifyFalse(tc, clusters{1}.grid_verified);
end

function test_rejected_flag_for_high_residual(tc)
    N = 10; M = 3;
    B   = disk_basis_build(N, M);
    Mat = disk_matrices(B);
    dim = 2*M*(N-1) + N;
    rng(8);
    U = 0.01 * randn(dim, 1);
    anchor_results = { make_result('a1', U, 1e-3) };
    clusters = disk_branch_cluster(anchor_results, B, Mat, 1e-3);
    verifyFalse(tc, clusters{1}.accepted);
end

function test_failed_anchor_near_successful_anchor_is_rejected_singleton(tc)
    N = 10; M = 3;
    B   = disk_basis_build(N, M);
    Mat = disk_matrices(B);
    dim = 2*M*(N-1) + N;
    U_success = zeros(dim, 1);
    U_failed = U_success;
    U_failed(M*(N-1) + 1) = 1e-6;
    anchor_results = { ...
        make_result('ok', U_success, 1e-12), ...
        make_failed_result('bad', U_failed, 1e-12) ...
    };

    clusters = disk_branch_cluster(anchor_results, B, Mat, 1e-3);

    verifyEqual(tc, numel(clusters), 2);
    bad_idx = find_cluster_with_member(clusters, 'bad');
    verifyEqual(tc, clusters{bad_idx}.member_anchors, {'bad'});
    verifyFalse(tc, clusters{bad_idx}.accepted);
end

function test_representative_is_smallest_final_residual(tc)
    N = 10; M = 3;
    B   = disk_basis_build(N, M);
    Mat = disk_matrices(B);
    dim = 2*M*(N-1) + N;
    U_high = zeros(dim, 1);
    U_low = U_high;
    U_low(M*(N-1) + 1) = 1e-6;
    anchor_results = { ...
        make_result('high', U_high, 1e-6), ...
        make_result('low', U_low, 1e-12) ...
    };

    clusters = disk_branch_cluster(anchor_results, B, Mat, 1e-3);

    verifyEqual(tc, numel(clusters), 1);
    verifyEqual(tc, clusters{1}.representative_U, U_low);
end

function test_cluster_schema_has_task6_fields(tc)
    N = 10; M = 3;
    B   = disk_basis_build(N, M);
    Mat = disk_matrices(B);
    dim = 2*M*(N-1) + N;
    U = zeros(dim, 1);
    anchor_results = { make_result('a1', U, 1e-12) };

    clusters = disk_branch_cluster(anchor_results, B, Mat, 1e-3);

    expected_fields = {'representative_U', 'member_anchors', ...
        'intra_cluster_max_dist', 'convexity', 'l2_norm', 'symmetry', ...
        'grid_residual_inf', 'grid_verified', 'accepted'};
    for i = 1:numel(expected_fields)
        verifyTrue(tc, isfield(clusters{1}, expected_fields{i}), ...
            sprintf('missing field %s', expected_fields{i}));
    end
end

function r = make_result(label, U, residual, grid_residual_inf)
    if nargin < 4
        grid_residual_inf = residual;
    end
    r = struct('label', label, 'U_final', U, 'final_residual', residual, ...
               'grid_residual_inf', grid_residual_inf, 'success', true);
end

function r = make_failed_result(label, U, residual)
    r = struct('label', label, 'U_final', U, 'final_residual', residual, ...
               'grid_residual_inf', residual, 'success', false);
end

function idx = find_cluster_with_member(clusters, label)
    idx = [];
    for i = 1:numel(clusters)
        if any(strcmp(clusters{i}.member_anchors, label))
            idx = i;
            return;
        end
    end
end
