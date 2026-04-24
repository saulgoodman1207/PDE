function D_t = matrix_D_t(B)
%MATRIX_D_T Angular derivative matrix on the polar tensor grid.
%   D_t maps spectral coefficients U to u_theta(r_i, theta_k) in row
%   order q = (i-1) * (4*M+1) + k.
    N = B.N;
    M = B.M;
    nr = N + 1;
    nt = 4 * M + 1;
    Q = nr * nt;
    dim = 2 * M * (N - 1) + N;
    D_t = zeros(Q, dim);

    psi_grid = B.psi.';

    for m = 1:M
        cosmt = cos(m * B.rty(:)).';
        col0 = (m - 1) * (N - 1);
        for j = 0:N-2
            vals = psi_grid(:, j+1) * (m * cosmt);
            D_t(:, col0 + j + 1) = flatten_grid(vals);
        end
    end

    col0 = M * (N - 1) + N;
    for m = 1:M
        sinmt = sin(m * B.rty(:)).';
        inner0 = col0 + (m - 1) * (N - 1);
        for j = 0:N-2
            vals = psi_grid(:, j+1) * (-m * sinmt);
            D_t(:, inner0 + j + 1) = flatten_grid(vals);
        end
    end
end

function v = flatten_grid(vals)
    v = reshape(vals.', [], 1);
end
