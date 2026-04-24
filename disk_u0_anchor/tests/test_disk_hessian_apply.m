function tests = test_disk_hessian_apply
    tests = functiontests(localfunctions);
end

function test_manufactured_u_r2_1mr2sq_cos2t(tc)
    N = 20; M = 20;
    B = disk_basis_build(N, M);
    Mat = disk_matrices(B);
    nr = N + 1;
    nt = 4 * M + 1;
    Q = nr * nt;

    u_grid = zeros(Q, 1);
    uxx_a = zeros(Q, 1);
    uyy_a = zeros(Q, 1);
    uxy_a = zeros(Q, 1);
    for i = 1:nr
        r = B.rtx(i);
        inv_r = 1 / r;
        inv_r2 = 1 / (r^2);
        for k = 1:nt
            th = B.rty(k);
            q = (i - 1) * nt + k;
            c2t = cos(2 * th);
            s2t = sin(2 * th);
            c = cos(th);
            s = sin(th);

            u_grid(q) = r^2 * (1 - r^2)^2 * c2t;
            ur = (2*r - 8*r^3 + 6*r^5) * c2t;
            urr = (2 - 24*r^2 + 30*r^4) * c2t;
            ut = -2 * r^2 * (1 - r^2)^2 * s2t;
            urt = (-4*r + 16*r^3 - 12*r^5) * s2t;
            utt = -4 * r^2 * (1 - r^2)^2 * c2t;

            uxx_a(q) = c^2 * urr ...
                     - 2 * c * s * inv_r * urt ...
                     + s^2 * inv_r2 * utt ...
                     + s^2 * inv_r * ur ...
                     + 2 * c * s * inv_r2 * ut;
            uyy_a(q) = s^2 * urr ...
                     + 2 * c * s * inv_r * urt ...
                     + c^2 * inv_r2 * utt ...
                     + c^2 * inv_r * ur ...
                     - 2 * c * s * inv_r2 * ut;
            uxy_a(q) = c * s * urr ...
                     + (c^2 - s^2) * inv_r * urt ...
                     - c * s * inv_r2 * utt ...
                     - c * s * inv_r * ur ...
                     + (s^2 - c^2) * inv_r2 * ut;
        end
    end

    U = Mat.E \ u_grid;
    fit_err = max(abs(Mat.E * U - u_grid)) / max(abs(u_grid));
    verifyLessThan(tc, fit_err, 1e-11);

    uxx_n = Mat.D_xx * U;
    uyy_n = Mat.D_yy * U;
    uxy_n = Mat.D_xy * U;

    denom = max([max(abs(uxx_a)), max(abs(uyy_a)), max(abs(uxy_a)), eps]);
    err = max([max(abs(uxx_n - uxx_a)), ...
               max(abs(uyy_n - uyy_a)), ...
               max(abs(uxy_n - uxy_a))]) / denom;
    verifyLessThan(tc, err, 1e-8);
end
