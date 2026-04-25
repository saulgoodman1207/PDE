function tests = test_disk_convexity_check()
    tests = functiontests(localfunctions);
end

function test_paraboloid_strictly_convex(tc)
    % Use synthetic Hessian components to avoid basis-span assumptions and
    % test the closed-form eigenvalue helper directly.
    [U, Mat] = synthetic_hessian([1; 1; 1], [1; 1; 1], [0; 0; 0]);

    res = disk_convexity_check(U, Mat);

    verifyEqual(tc, res.min_eig, 1.0, 'AbsTol', 1e-6);
    verifyEqual(tc, res.max_eig, 1.0, 'AbsTol', 1e-6);
    verifyEqual(tc, res.indef_ratio, 0.0, 'AbsTol', 1e-12);
end

function test_xsq_is_psd_with_zero_min(tc)
    % Synthetic Hessian for u = x^2: diag(2, 0).
    [U, Mat] = synthetic_hessian([2; 2; 2; 2], [0; 0; 0; 0], [0; 0; 0; 0]);

    res = disk_convexity_check(U, Mat);

    verifyEqual(tc, res.min_eig, 0.0, 'AbsTol', 1e-6);
    verifyEqual(tc, res.max_eig, 2.0, 'AbsTol', 1e-6);
    verifyLessThan(tc, res.indef_ratio, 1e-6);
end

function test_saddle_is_indefinite_everywhere(tc)
    % Synthetic Hessian for u = x^2 - y^2: diag(2, -2).
    [U, Mat] = synthetic_hessian([2; 2; 2; 2; 2], [-2; -2; -2; -2; -2], zeros(5, 1));

    res = disk_convexity_check(U, Mat);

    verifyEqual(tc, res.min_eig, -2.0, 'AbsTol', 1e-6);
    verifyEqual(tc, res.max_eig,  2.0, 'AbsTol', 1e-6);
    verifyEqual(tc, res.indef_ratio, 1.0, 'AbsTol', 1e-12);
end

function [U, Mat] = synthetic_hessian(uxx, uyy, uxy)
    U = 1;
    Mat.D_xx = uxx(:);
    Mat.D_yy = uyy(:);
    Mat.D_xy = uxy(:);
end
