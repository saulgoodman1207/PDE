function E = sg_disk_cross_eval_matrix(B_src, B_eval)
%SG_DISK_CROSS_EVAL_MATRIX Evaluate a source basis on an evaluation grid.
%   Rows follow the same polar tensor-grid order as matrix_E: radial index
%   outside, angular index inside.
    N = B_src.N;
    M_src = B_src.M;
    M_eval = B_eval.M;
    r_eval = B_eval.rtx(:);
    theta_eval = B_eval.rty(:);

    nr = numel(r_eval);
    nt = 4 * M_eval + 1;
    dim_src = 2 * M_src * (N - 1) + N;
    E = zeros(nr * nt, dim_src);

    phi_grid = disk_basis_phi(N, r_eval).';
    psi_grid = disk_basis_psi(N, r_eval).';

    for m = 1:M_src
        sinmt = sin(m * theta_eval).';
        col0 = (m - 1) * (N - 1);
        for j = 0:N-2
            vals = psi_grid(:, j+1) * sinmt;
            E(:, col0 + j + 1) = flatten_grid(vals);
        end
    end

    col0 = M_src * (N - 1);
    for j = 0:N-1
        vals = phi_grid(:, j+1) * ones(1, nt);
        E(:, col0 + j + 1) = flatten_grid(vals);
    end

    col0 = M_src * (N - 1) + N;
    for m = 1:M_src
        cosmt = cos(m * theta_eval).';
        inner0 = col0 + (m - 1) * (N - 1);
        for j = 0:N-2
            vals = psi_grid(:, j+1) * cosmt;
            E(:, inner0 + j + 1) = flatten_grid(vals);
        end
    end
end

function v = flatten_grid(vals)
    v = reshape(vals.', [], 1);
end
