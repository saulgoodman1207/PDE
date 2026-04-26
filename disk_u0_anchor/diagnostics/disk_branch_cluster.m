function clusters = disk_branch_cluster(anchor_results, B, Mat, threshold)
%DISK_BRANCH_CLUSTER  Single-link clustering of anchor solution results.
%   clusters = DISK_BRANCH_CLUSTER(anchor_results, B, Mat, threshold)
%   clusters successful anchor results by polar-quadrature L2 distance using
%   single-link merging at the given threshold.
%
%   Each result struct must have fields label, U_final, final_residual,
%   grid_residual_inf, and success. Failed results are still reported, but
%   remain singleton clusters with accepted=false.
%
%   Cluster fields:
%       representative_U
%       member_anchors
%       intra_cluster_max_dist
%       convexity
%       l2_norm
%       symmetry
%       grid_residual_inf
%       grid_verified
%       accepted
%
%   accepted means the representative satisfies the coefficient residual,
%   convexity, and solver-success gates. grid_verified reports the stricter
%   pointwise residual gate separately.
%
%   Reference: Phase 2b addendum section F.
    n = numel(anchor_results);
    parent = 1:n;
    dist = zeros(n);

    for i = 1:n
        for j = i+1:n
            dist(i, j) = disk_l2_distance( ...
                anchor_results{i}.U_final, anchor_results{j}.U_final, B, Mat);
            dist(j, i) = dist(i, j);

            if anchor_results{i}.success && anchor_results{j}.success ...
                    && dist(i, j) <= threshold
                parent = uf_union(parent, i, j);
            end
        end
    end

    roots = zeros(1, n);
    for i = 1:n
        roots(i) = uf_find(parent, i);
    end
    unique_roots = unique(roots, 'stable');

    clusters = cell(1, numel(unique_roots));
    for c = 1:numel(unique_roots)
        members_idx = find(roots == unique_roots(c));

        residuals = zeros(1, numel(members_idx));
        for k = 1:numel(members_idx)
            residuals(k) = anchor_results{members_idx(k)}.final_residual;
        end
        [~, rep_local] = min(residuals);
        rep_idx = members_idx(rep_local);

        if numel(members_idx) > 1
            sub_dist = dist(members_idx, members_idx);
            intra_max = max(sub_dist(:));
        else
            intra_max = 0;
        end

        rep = anchor_results{rep_idx};
        cv = disk_convexity_check(rep.U_final, Mat);
        zero_U = zeros(size(rep.U_final));
        l2n = disk_l2_distance(rep.U_final, zero_U, B, Mat);
        sym = disk_symmetry_class(rep.U_final, B);
        grid_residual_inf = get_field_or(rep, 'grid_residual_inf', Inf);
        grid_verified = grid_residual_inf <= 1e-8;
        accepted = cv.min_eig >= -1e-8 ...
            && rep.final_residual <= 1e-8 ...
            && rep.success;

        member_anchors = cell(1, numel(members_idx));
        for k = 1:numel(members_idx)
            member_anchors{k} = anchor_results{members_idx(k)}.label;
        end

        clusters{c} = struct( ...
            'representative_U', rep.U_final, ...
            'member_anchors', {member_anchors}, ...
            'intra_cluster_max_dist', intra_max, ...
            'convexity', cv, ...
            'l2_norm', l2n, ...
            'symmetry', sym, ...
            'grid_residual_inf', grid_residual_inf, ...
            'grid_verified', grid_verified, ...
            'accepted', accepted);
    end
end

function root = uf_find(parent, i)
    root = i;
    while parent(root) ~= root
        root = parent(root);
    end
end

function parent = uf_union(parent, i, j)
    ri = uf_find(parent, i);
    rj = uf_find(parent, j);
    if ri ~= rj
        parent(rj) = ri;
    end
end

function value = get_field_or(s, name, fallback)
    if isstruct(s) && isfield(s, name)
        value = s.(name);
    else
        value = fallback;
    end
end
