function [D_xx, D_yy, D_xy] = matrix_D_cart(B)
%MATRIX_D_CART Cartesian Hessian matrices on the polar tensor grid.
%   The output matrices map spectral coefficients U to u_xx, u_yy, and
%   u_xy at rows q = (i-1) * (4*M+1) + k.
    N = B.N;
    M = B.M;
    nr = N + 1;
    nt = 4 * M + 1;
    Q = nr * nt;
    dim = 2 * M * (N - 1) + N;

    D_xx = zeros(Q, dim);
    D_yy = zeros(Q, dim);
    D_xy = zeros(Q, dim);

    theta = B.rty(:).';
    c = cos(theta);
    s = sin(theta);
    c2 = c .^ 2;
    s2 = s .^ 2;
    cs = c .* s;
    c2_minus_s2 = c2 - s2;

    r = B.rtx(:);
    inv_r = 1 ./ r;
    inv_r2 = 1 ./ (r .^ 2);
    ones_nt = ones(1, nt);

    for m = 1:M
        sinmt = sin(m * theta);
        cosmt = cos(m * theta);
        col0 = (m - 1) * (N - 1);
        for j = 0:N-2
            col = col0 + j + 1;
            psi = B.psi(j+1, :).';
            psi_r = B.psi_r(j+1, :).';
            psi_rr = B.psi_rr(j+1, :).';

            u_rr = psi_rr * sinmt;
            u_rt = m * (psi_r * cosmt);
            u_tt = -m^2 * (psi * sinmt);
            u_r = psi_r * sinmt;
            u_t = m * (psi * cosmt);

            [D_xx(:, col), D_yy(:, col), D_xy(:, col)] = ...
                cart_columns(u_r, u_rr, u_t, u_rt, u_tt, ...
                    c2, s2, cs, c2_minus_s2, inv_r, inv_r2);
        end
    end

    col0 = M * (N - 1);
    for j = 0:N-1
        col = col0 + j + 1;
        phi_r = B.phi_r(j+1, :).';
        phi_rr = B.phi_rr(j+1, :).';

        u_rr = phi_rr * ones_nt;
        u_rt = zeros(nr, nt);
        u_tt = zeros(nr, nt);
        u_r = phi_r * ones_nt;
        u_t = zeros(nr, nt);

        [D_xx(:, col), D_yy(:, col), D_xy(:, col)] = ...
            cart_columns(u_r, u_rr, u_t, u_rt, u_tt, ...
                c2, s2, cs, c2_minus_s2, inv_r, inv_r2);
    end

    col0 = M * (N - 1) + N;
    for m = 1:M
        sinmt = sin(m * theta);
        cosmt = cos(m * theta);
        inner0 = col0 + (m - 1) * (N - 1);
        for j = 0:N-2
            col = inner0 + j + 1;
            psi = B.psi(j+1, :).';
            psi_r = B.psi_r(j+1, :).';
            psi_rr = B.psi_rr(j+1, :).';

            u_rr = psi_rr * cosmt;
            u_rt = -m * (psi_r * sinmt);
            u_tt = -m^2 * (psi * cosmt);
            u_r = psi_r * cosmt;
            u_t = -m * (psi * sinmt);

            [D_xx(:, col), D_yy(:, col), D_xy(:, col)] = ...
                cart_columns(u_r, u_rr, u_t, u_rt, u_tt, ...
                    c2, s2, cs, c2_minus_s2, inv_r, inv_r2);
        end
    end
end

function [xx, yy, xy] = cart_columns(u_r, u_rr, u_t, u_rt, u_tt, ...
        c2, s2, cs, c2_minus_s2, inv_r, inv_r2)
    val_xx = c2 .* u_rr ...
           - 2 * (cs .* inv_r) .* u_rt ...
           + (s2 .* inv_r2) .* u_tt ...
           + (s2 .* inv_r) .* u_r ...
           + (2 * cs .* inv_r2) .* u_t;
    val_yy = s2 .* u_rr ...
           + 2 * (cs .* inv_r) .* u_rt ...
           + (c2 .* inv_r2) .* u_tt ...
           + (c2 .* inv_r) .* u_r ...
           - (2 * cs .* inv_r2) .* u_t;
    val_xy = cs .* u_rr ...
           + (c2_minus_s2 .* inv_r) .* u_rt ...
           - (cs .* inv_r2) .* u_tt ...
           - (cs .* inv_r) .* u_r ...
           + (-c2_minus_s2 .* inv_r2) .* u_t;

    xx = flatten_grid(val_xx);
    yy = flatten_grid(val_yy);
    xy = flatten_grid(val_xy);
end

function v = flatten_grid(vals)
    v = reshape(vals.', [], 1);
end
