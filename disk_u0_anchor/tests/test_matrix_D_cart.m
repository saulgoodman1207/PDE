function tests = test_matrix_D_cart
    tests = functiontests(localfunctions);
end

function test_shapes(tc)
    N = 10; M = 4;
    B = disk_basis_build(N, M);
    [D_xx, D_yy, D_xy] = matrix_D_cart(B);
    Q = (N + 1) * (4*M + 1);
    dim = 2 * M * (N - 1) + N;
    verifyEqual(tc, size(D_xx), [Q, dim]);
    verifyEqual(tc, size(D_yy), [Q, dim]);
    verifyEqual(tc, size(D_xy), [Q, dim]);
end

function test_phi_block_column_matches_polar_formula(tc)
    N = 10; M = 3; j0 = 2;
    B = disk_basis_build(N, M);
    [D_xx, D_yy, D_xy] = matrix_D_cart(B);
    col_idx = M * (N - 1) + (j0 + 1);
    [exx, eyy, exy] = expected_column(B, @phi_terms);
    verifyEqual(tc, D_xx(:, col_idx), exx, 'AbsTol', 1e-12);
    verifyEqual(tc, D_yy(:, col_idx), eyy, 'AbsTol', 1e-12);
    verifyEqual(tc, D_xy(:, col_idx), exy, 'AbsTol', 1e-12);

    function [ur, urr, ut, urt, utt] = phi_terms(i, k) %#ok<INUSD>
        ur = B.phi_r(j0+1, i);
        urr = B.phi_rr(j0+1, i);
        ut = 0;
        urt = 0;
        utt = 0;
    end
end

function test_sin_block_column_matches_polar_formula(tc)
    N = 10; M = 3; m = 2; j0 = 1;
    B = disk_basis_build(N, M);
    [D_xx, D_yy, D_xy] = matrix_D_cart(B);
    col_idx = (m - 1) * (N - 1) + (j0 + 1);
    [exx, eyy, exy] = expected_column(B, @sin_terms);
    verifyEqual(tc, D_xx(:, col_idx), exx, 'AbsTol', 1e-12);
    verifyEqual(tc, D_yy(:, col_idx), eyy, 'AbsTol', 1e-12);
    verifyEqual(tc, D_xy(:, col_idx), exy, 'AbsTol', 1e-12);

    function [ur, urr, ut, urt, utt] = sin_terms(i, k)
        th = B.rty(k);
        sinmt = sin(m * th);
        cosmt = cos(m * th);
        ur = B.psi_r(j0+1, i) * sinmt;
        urr = B.psi_rr(j0+1, i) * sinmt;
        ut = m * B.psi(j0+1, i) * cosmt;
        urt = m * B.psi_r(j0+1, i) * cosmt;
        utt = -m^2 * B.psi(j0+1, i) * sinmt;
    end
end

function test_cos_block_column_matches_polar_formula(tc)
    N = 10; M = 3; m = 3; j0 = 0;
    B = disk_basis_build(N, M);
    [D_xx, D_yy, D_xy] = matrix_D_cart(B);
    col_idx = M * (N - 1) + N + (m - 1) * (N - 1) + (j0 + 1);
    [exx, eyy, exy] = expected_column(B, @cos_terms);
    verifyEqual(tc, D_xx(:, col_idx), exx, 'AbsTol', 1e-12);
    verifyEqual(tc, D_yy(:, col_idx), eyy, 'AbsTol', 1e-12);
    verifyEqual(tc, D_xy(:, col_idx), exy, 'AbsTol', 1e-12);

    function [ur, urr, ut, urt, utt] = cos_terms(i, k)
        th = B.rty(k);
        sinmt = sin(m * th);
        cosmt = cos(m * th);
        ur = B.psi_r(j0+1, i) * cosmt;
        urr = B.psi_rr(j0+1, i) * cosmt;
        ut = -m * B.psi(j0+1, i) * sinmt;
        urt = -m * B.psi_r(j0+1, i) * sinmt;
        utt = -m^2 * B.psi(j0+1, i) * cosmt;
    end
end

function test_disk_matrices_wires_phase2_fields(tc)
    B = disk_basis_build(8, 3);
    Mat = disk_matrices(B);
    expected = {'E', 'D_r', 'D_t', 'D_xx', 'D_yy', 'D_xy'};
    for i = 1:numel(expected)
        verifyTrue(tc, isfield(Mat, expected{i}), ...
            sprintf('missing field: %s', expected{i}));
    end
end

function [exx, eyy, exy] = expected_column(B, term_fun)
    nr = B.N + 1;
    nt = 4 * B.M + 1;
    exx = zeros(nr * nt, 1);
    eyy = zeros(nr * nt, 1);
    exy = zeros(nr * nt, 1);
    for i = 1:nr
        r = B.rtx(i);
        inv_r = 1 / r;
        inv_r2 = 1 / (r^2);
        for k = 1:nt
            th = B.rty(k);
            c = cos(th);
            s = sin(th);
            q = (i - 1) * nt + k;
            [ur, urr, ut, urt, utt] = term_fun(i, k);
            exx(q) = c^2 * urr ...
                   - 2 * c * s * inv_r * urt ...
                   + s^2 * inv_r2 * utt ...
                   + s^2 * inv_r * ur ...
                   + 2 * c * s * inv_r2 * ut;
            eyy(q) = s^2 * urr ...
                   + 2 * c * s * inv_r * urt ...
                   + c^2 * inv_r2 * utt ...
                   + c^2 * inv_r * ur ...
                   - 2 * c * s * inv_r2 * ut;
            exy(q) = c * s * urr ...
                   + (c^2 - s^2) * inv_r * urt ...
                   - c * s * inv_r2 * utt ...
                   - c * s * inv_r * ur ...
                   + (s^2 - c^2) * inv_r2 * ut;
        end
    end
end
