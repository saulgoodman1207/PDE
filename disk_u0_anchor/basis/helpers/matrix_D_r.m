function D_r = matrix_D_r(B)
%MATRIX_D_R Radial derivative matrix on the polar tensor grid.
%   D_r maps spectral coefficients U to u_r(r_i, theta_k) in row order
%   q = (i-1) * (4*M+1) + k.
    N = B.N;
    M = B.M;
    nr = N + 1;
    nt = 4 * M + 1;
    Q = nr * nt;
    dim = 2 * M * (N - 1) + N;
    D_r = zeros(Q, dim);

    phi_r_grid = B.phi_r.';
    psi_r_grid = B.psi_r.';

    for m = 1:M
        sinmt = sin(m * B.rty(:)).';
        col0 = (m - 1) * (N - 1);
        for j = 0:N-2
            vals = psi_r_grid(:, j+1) * sinmt;
            D_r(:, col0 + j + 1) = flatten_grid(vals);
        end
    end

    col0 = M * (N - 1);
    for j = 0:N-1
        vals = phi_r_grid(:, j+1) * ones(1, nt);
        D_r(:, col0 + j + 1) = flatten_grid(vals);
    end

    col0 = M * (N - 1) + N;
    for m = 1:M
        cosmt = cos(m * B.rty(:)).';
        inner0 = col0 + (m - 1) * (N - 1);
        for j = 0:N-2
            vals = psi_r_grid(:, j+1) * cosmt;
            D_r(:, inner0 + j + 1) = flatten_grid(vals);
        end
    end
end

function v = flatten_grid(vals)
    v = reshape(vals.', [], 1);
end
