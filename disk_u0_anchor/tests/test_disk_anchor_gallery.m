function tests = test_disk_anchor_gallery()
    tests = functiontests(localfunctions);
end

function test_returns_phase2b_labelled_anchors(tc)
    N = 20; M = 10;
    B   = disk_basis_build(N, M);
    Mat = disk_matrices(B);
    gallery = disk_anchor_gallery(B, Mat);
    verifyEqual(tc, numel(gallery), 6);
    labels = cellfun(@(g) g.label, gallery, 'UniformOutput', false);
    verifyEqual(tc, sort(labels), sort({'flat', 'parab_neg', 'parab_neg_a050', ...
        'parab_pos', 'eig1_neg', 'eig3_neg'}));
end

function test_each_anchor_has_correct_dim(tc)
    N = 20; M = 10;
    B   = disk_basis_build(N, M);
    Mat = disk_matrices(B);
    gallery = disk_anchor_gallery(B, Mat);
    dim = 2*M*(N-1) + N;
    for i = 1:numel(gallery)
        verifyEqual(tc, numel(gallery{i}.U0), dim, ...
            sprintf('anchor %s has wrong dim', gallery{i}.label));
    end
end

function test_flat_anchor_is_zero(tc)
    N = 10; M = 5;
    B   = disk_basis_build(N, M);
    Mat = disk_matrices(B);
    gallery = disk_anchor_gallery(B, Mat);
    flat = pick_anchor(gallery, 'flat');
    verifyEqual(tc, flat.U0, zeros(numel(flat.U0), 1), 'AbsTol', 1e-14);
end

function test_parab_neg_grid_inf_norm_is_one(tc)
    N = 20; M = 10;
    B   = disk_basis_build(N, M);
    Mat = disk_matrices(B);
    gallery = disk_anchor_gallery(B, Mat);
    pn = pick_anchor(gallery, 'parab_neg');
    grid_vals = Mat.E * pn.U0;
    verifyEqual(tc, max(abs(grid_vals)), 1.0, 'RelTol', 1e-6);
    % Should be negative inside the disk (origin) and zero on boundary.
    [~, q_origin] = min(B.rtx);   % smallest r among the Gauss nodes
    nt = 4*M + 1;
    q_idx = (q_origin - 1) * nt + 1;
    verifyLessThan(tc, grid_vals(q_idx), 0);
end

function test_parab_neg_a050_preserves_half_parab_neg_amplitude(tc)
    N = 20; M = 10;
    B   = disk_basis_build(N, M);
    Mat = disk_matrices(B);
    gallery = disk_anchor_gallery(B, Mat);
    pn = pick_anchor(gallery, 'parab_neg');
    pn_half = pick_anchor(gallery, 'parab_neg_a050');

    verifyEqual(tc, pn_half.U0, 0.5 * pn.U0, 'AbsTol', 1e-12);
    verifyEqual(tc, Mat.E * pn_half.U0, 0.5 * (Mat.E * pn.U0), 'AbsTol', 1e-12);
    verifyEqual(tc, max(abs(Mat.E * pn_half.U0)), 0.5, 'AbsTol', 1e-12);
end

function test_parab_pos_is_negative_of_parab_neg(tc)
    N = 20; M = 10;
    B   = disk_basis_build(N, M);
    Mat = disk_matrices(B);
    gallery = disk_anchor_gallery(B, Mat);
    pn = pick_anchor(gallery, 'parab_neg');
    pp = pick_anchor(gallery, 'parab_pos');
    verifyEqual(tc, pp.U0, -pn.U0, 'AbsTol', 1e-12);
end

function test_eigenmode_anchors_are_radial_and_normalized(tc)
    N = 20; M = 10;
    B   = disk_basis_build(N, M);
    Mat = disk_matrices(B);
    gallery = disk_anchor_gallery(B, Mat);
    for label = {'eig1_neg', 'eig3_neg'}
        a = pick_anchor(gallery, label{1});
        % Radial: only phi block has non-zero entries
        sin_end = M*(N-1);
        phi_end = sin_end + N;
        sin_seg = a.U0(1:sin_end);
        cos_seg = a.U0(phi_end+1 : phi_end + M*(N-1));
        verifyLessThan(tc, max(abs(sin_seg)), 1e-12, ...
            sprintf('%s sin segment not zero', label{1}));
        verifyLessThan(tc, max(abs(cos_seg)), 1e-12, ...
            sprintf('%s cos segment not zero', label{1}));
        % Inf-norm 1 on the grid
        grid_vals = Mat.E * a.U0;
        verifyEqual(tc, max(abs(grid_vals)), 1.0, 'RelTol', 1e-6);
        % Negative at origin (smallest r node, k=1)
        [~, i_min] = min(B.rtx);
        nt = 4*M + 1;
        verifyLessThan(tc, grid_vals((i_min - 1)*nt + 1), 0);
    end
end

function test_eigenmodes_are_distinct(tc)
    N = 20; M = 10;
    B   = disk_basis_build(N, M);
    Mat = disk_matrices(B);
    gallery = disk_anchor_gallery(B, Mat);
    e1 = pick_anchor(gallery, 'eig1_neg');
    e3 = pick_anchor(gallery, 'eig3_neg');
    d = disk_l2_distance(e1.U0, e3.U0, B, Mat);
    verifyGreaterThan(tc, d, 1e-2);
end

function a = pick_anchor(gallery, label)
    for i = 1:numel(gallery)
        if strcmp(gallery{i}.label, label)
            a = gallery{i};
            return;
        end
    end
    error('anchor "%s" not found', label);
end
