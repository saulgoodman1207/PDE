function tests = test_disk_hessian_vs_laplace()
    tests = functiontests(localfunctions);
end

function test_hessian_trace_matches_laplace_eigenvalue(tc)
    N = 20; M = 20;
    B = disk_basis_build(N, M);
    Mat = disk_matrices(B);
    [lambdas, vectors] = disk_laplace_eig(B, Mat, 1);
    lambda_1 = lambdas(1);
    u_1 = vectors(:, 1);

    residual = Mat.D_xx * u_1 + Mat.D_yy * u_1 + lambda_1 * (Mat.E * u_1);
    verifyLessThan(tc, max(abs(residual)), 1e-8);
end
