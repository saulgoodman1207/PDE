function gallery = disk_anchor_gallery(B, Mat)
%DISK_ANCHOR_GALLERY  Anchor gallery for Phase 2b multi-solve runs.
%   gallery = DISK_ANCHOR_GALLERY(B, Mat) returns a 1x6 cell array of
%   structs {label, U0}. The base non-trivial anchors are rescaled so that
%   max_q |Mat.E * U0| = 1. Amplitude-family anchors preserve their stated
%   scale relative to the normalized base anchor.
%
%   Members:
%     1. 'flat'           - U0 = 0
%     2. 'parab_neg'      - normalized LS fit of -(1 - r^2)
%     3. 'parab_neg_a050' - 0.5 * parab_neg, not renormalized
%     4. 'parab_pos'      - sign-flipped parab_neg
%     5. 'eig1_neg'       - first O(2)-symmetric Dirichlet eigenvector
%                            (sign chosen so origin value is negative)
%     6. 'eig3_neg'       - third O(2)-symmetric Dirichlet eigenvector
%                            (same sign convention)
%
%   Reference: Phase 2b addendum section B.
    N = B.N; M = B.M;
    nr = N + 1;
    nt = 4 * M + 1;
    dim = 2 * M * (N-1) + N;

    gallery = cell(1, 6);

    % 1. flat ============================================================
    gallery{1} = struct('label', 'flat', 'U0', zeros(dim, 1));

    % 2. parab_neg = LS fit of -(1 - r^2) =================================
    target_neg = zeros(nr * nt, 1);
    for i = 1:nr
        r = B.rtx(i);
        for k = 1:nt
            q = (i-1)*nt + k;
            target_neg(q) = -(1 - r^2);
        end
    end
    U_pn = Mat.E \ target_neg;
    U_pn = rescale_grid_inf_norm(U_pn, Mat);
    gallery{2} = struct('label', 'parab_neg', 'U0', U_pn);

    % 3. parab_neg_a050 preserves the 0.5 amplitude from the probe. =======
    gallery{3} = struct('label', 'parab_neg_a050', 'U0', 0.5 * U_pn);

    % 4. parab_pos = sign flip ============================================
    gallery{4} = struct('label', 'parab_pos', 'U0', -U_pn);

    % 5-6. Eigenmode anchors =============================================
    n_eig_request = 2 * (N + 5);   % large enough to find 3 k=0 modes
    n_eig_request = min(n_eig_request, dim);
    [lambdas, vectors] = disk_laplace_eig(B, Mat, n_eig_request); %#ok<ASGLU>
    [k0_indices] = filter_o2_symmetric(vectors, B);
    if numel(k0_indices) < 3
        error('disk_anchor_gallery:tooFewK0Modes', ...
            'Need at least 3 O(2)-symmetric eigenvectors; only %d found.', ...
            numel(k0_indices));
    end
    U_e1 = sign_and_rescale_origin_negative(vectors(:, k0_indices(1)), B, Mat);
    U_e3 = sign_and_rescale_origin_negative(vectors(:, k0_indices(3)), B, Mat);
    gallery{5} = struct('label', 'eig1_neg', 'U0', U_e1);
    gallery{6} = struct('label', 'eig3_neg', 'U0', U_e3);
end

function k0_idx = filter_o2_symmetric(vectors, B)
% Indices of eigenvectors with all sin/cos block entries below a numeric threshold.
    N = B.N; M = B.M;
    sin_end = M * (N - 1);
    phi_end = sin_end + N;
    n_modes = size(vectors, 2);
    k0_idx = false(1, n_modes);
    for i = 1:n_modes
        v = vectors(:, i);
        sin_seg = v(1:sin_end);
        cos_seg = v(phi_end+1 : phi_end + M*(N-1));
        v_inf = max(abs(v));
        if v_inf == 0; continue; end
        if (max(abs(sin_seg)) + max(abs(cos_seg))) / v_inf < 1e-8
            k0_idx(i) = true;
        end
    end
    k0_idx = find(k0_idx);
end

function U = sign_and_rescale_origin_negative(U, B, Mat)
    grid_vals = Mat.E * U;
    nt = 4 * B.M + 1;
    [~, i_min] = min(B.rtx);
    origin_val = grid_vals((i_min - 1) * nt + 1);
    if origin_val > 0
        U = -U;
    end
    U = rescale_grid_inf_norm(U, Mat);
end

function U = rescale_grid_inf_norm(U, Mat)
    grid_vals = Mat.E * U;
    s = max(abs(grid_vals));
    if s > 0
        U = U / s;
    end
end
