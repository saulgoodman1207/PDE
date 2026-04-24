function E = matrix_E(B)
%MATRIX_E Value evaluation matrix on the polar tensor grid.
%   E maps spectral coefficients U to u(r_i, theta_k) in row order
%   q = (i-1) * (4*M+1) + k.
    N = B.N;
    M = B.M;
    nr = N + 1;
    nt = 4 * M + 1;
    Q = nr * nt;
    dim = 2 * M * (N - 1) + N;
    E = zeros(Q, dim);

    phi_grid = B.phi.';
    psi_grid = B.psi.';

    for m = 1:M
        sinmt = sin(m * B.rty(:)).';
        col0 = (m - 1) * (N - 1);
        for j = 0:N-2
            vals = psi_grid(:, j+1) * sinmt;
            E(:, col0 + j + 1) = flatten_grid(vals);
        end
    end

    col0 = M * (N - 1);
    for j = 0:N-1
        vals = phi_grid(:, j+1) * ones(1, nt);
        E(:, col0 + j + 1) = flatten_grid(vals);
    end

    col0 = M * (N - 1) + N;
    for m = 1:M
        cosmt = cos(m * B.rty(:)).';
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
