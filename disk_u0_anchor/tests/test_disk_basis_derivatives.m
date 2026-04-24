function tests = test_disk_basis_derivatives
    tests = functiontests(localfunctions);
end

function test_phi_r_matches_centered_fd(tc)
    N = 20;
    B = disk_basis_build(N, 5);
    eps_ = 1e-4;
    max_err = 0;
    for q = 1:numel(B.rtx)
        r0 = B.rtx(q);
        if r0 - eps_ < 0 || r0 + eps_ > 1
            continue;
        end
        fd = richardson_first(@(r) disk_basis_phi(N, r), r0, eps_);
        max_err = max(max_err, max(abs(B.phi_r(:, q) - fd)));
    end
    verifyLessThan(tc, max_err, 1e-6);
end

function test_phi_rr_matches_centered_fd(tc)
    N = 20;
    B = disk_basis_build(N, 5);
    eps_ = 1e-4;
    max_err = 0;
    for q = 1:numel(B.rtx)
        r0 = B.rtx(q);
        if r0 - eps_ < 0 || r0 + eps_ > 1
            continue;
        end
        fd = richardson_second(@(r) disk_basis_phi(N, r), r0, eps_);
        max_err = max(max_err, max(abs(B.phi_rr(:, q) - fd)));
    end
    verifyLessThan(tc, max_err, 1e-4);
end

function test_psi_r_matches_centered_fd(tc)
    N = 20;
    B = disk_basis_build(N, 5);
    eps_ = 1e-4;
    max_err = 0;
    for q = 1:numel(B.rtx)
        r0 = B.rtx(q);
        if r0 - eps_ < 0 || r0 + eps_ > 1
            continue;
        end
        fd = richardson_first(@(r) disk_basis_psi(N, r), r0, eps_);
        max_err = max(max_err, max(abs(B.psi_r(:, q) - fd)));
    end
    verifyLessThan(tc, max_err, 1e-6);
end

function test_psi_rr_matches_centered_fd(tc)
    N = 20;
    B = disk_basis_build(N, 5);
    eps_ = 1e-4;
    max_err = 0;
    for q = 1:numel(B.rtx)
        r0 = B.rtx(q);
        if r0 - eps_ < 0 || r0 + eps_ > 1
            continue;
        end
        fd = richardson_second(@(r) disk_basis_psi(N, r), r0, eps_);
        max_err = max(max_err, max(abs(B.psi_rr(:, q) - fd)));
    end
    verifyLessThan(tc, max_err, 1e-4);
end

function fd = richardson_first(fun, r0, h)
    d_h = (fun(r0 + h) - fun(r0 - h)) / (2 * h);
    h2 = h / 2;
    d_h2 = (fun(r0 + h2) - fun(r0 - h2)) / (2 * h2);
    fd = (4 * d_h2 - d_h) / 3;
end

function fd = richardson_second(fun, r0, h)
    f0 = fun(r0);
    d_h = (fun(r0 + h) - 2 * f0 + fun(r0 - h)) / (h^2);
    h2 = h / 2;
    d_h2 = (fun(r0 + h2) - 2 * f0 + fun(r0 - h2)) / (h2^2);
    fd = (4 * d_h2 - d_h) / 3;
end
