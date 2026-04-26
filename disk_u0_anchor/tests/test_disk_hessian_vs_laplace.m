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

function test_hessian_trace_matches_nonradial_laplace_eigenpairs(tc)
    N = 20; M = 20;
    B = disk_basis_build(N, M);
    Mat = disk_matrices(B);
    [lambdas, vectors] = disk_laplace_eig(B, Mat, 8);

    nonradial_count = 0;
    for k = 1:numel(lambdas)
        u = vectors(:, k);
        if ~is_nonradial_vector(u, N, M)
            continue;
        end

        nonradial_count = nonradial_count + 1;
        trace_grid = Mat.D_xx * u + Mat.D_yy * u;
        u_grid = Mat.E * u;
        residual = trace_grid + lambdas(k) * u_grid;
        scale = max(1, max(abs(lambdas(k) * u_grid)));
        verifyLessThan(tc, max(abs(residual)) / scale, 1e-8);
    end

    verifyGreaterThanOrEqual(tc, nonradial_count, 4);
end

function tf = is_nonradial_vector(U, N, M)
    sin_count = M * (N - 1);
    radial_idx = sin_count + (1:N);
    nonradial = U;
    nonradial(radial_idx) = 0;
    tf = norm(nonradial) > 1e-8 * max(1, norm(U));
end
