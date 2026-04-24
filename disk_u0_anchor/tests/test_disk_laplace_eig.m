function tests = test_disk_laplace_eig
    tests = functiontests(localfunctions);
end

function test_output_shape(tc)
    B   = disk_basis_build(10, 5);
    Mat = disk_matrices(B);
    [lambdas, ~] = disk_laplace_eig(B, Mat, 8);
    verifyEqual(tc, numel(lambdas), 8);
end

function test_first_eigenvalue_matches_paper(tc)
    % Paper caption to Fig. 3.1: lambda_0 = 5.7831859629 (O(2) symmetry).
    % This is the unit-disk first Dirichlet -Delta eigenvalue (j_{0,1}^2,
    % with j_{0,1} ~= 2.4048). Expect relative error < 1e-6 at (N=20, M=30).
    B   = disk_basis_build(20, 30);
    Mat = disk_matrices(B);
    [lambdas, ~] = disk_laplace_eig(B, Mat, 1);
    verifyEqual(tc, lambdas(1), 5.7831859629, 'RelTol', 1e-6);
end

function test_first_five_unique_eigenvalues_match_paper(tc)
    % Figs. 3.1-3.2 captions list symmetry-class representatives:
    %   5.7831859629    O(2)        (non-degenerate, k=0, first radial)
    %   14.6819706421   Gamma_1     (2-fold, k=1)
    %   26.3746164272   Gamma_d     (2-fold, k=2)
    %   30.4712623437   O(2)        (non-degenerate, k=0, second radial)
    %   40.7064658182   D_3         (2-fold, k=3)
    % The algebraic spectrum has 2-fold degeneracy for k>=1 (sin/cos pair),
    % so we dedupe before comparing against the paper's unique list.
    expected = [5.7831859629; 14.6819706421; 26.3746164272; ...
                30.4712623437; 40.7064658182];
    B   = disk_basis_build(20, 30);
    Mat = disk_matrices(B);
    [lambdas, ~] = disk_laplace_eig(B, Mat, 16);
    % Tolerance choice: degenerate sin/cos pairs come out within O(1e-12)
    % from eig(); adjacent distinct eigenvalues differ by >= 8.9 (the gap
    % between 5.78 and 14.68). 1e-6 safely merges the pairs without
    % merging any distinct pair.
    unique_vals = uniquetol(lambdas, 1e-6);
    verifyEqual(tc, unique_vals(1:5), expected, 'RelTol', 1e-6);
end

function test_rejects_invalid_k_requested(tc)
    B   = disk_basis_build(10, 5);
    Mat = disk_matrices(B);
    verifyError(tc, @() disk_laplace_eig(B, Mat, 0), ...
        'disk_laplace_eig:badKRequested');
    verifyError(tc, @() disk_laplace_eig(B, Mat, 1.5), ...
        'disk_laplace_eig:badKRequested');

    dim = 2 * B.M * (B.N - 1) + B.N;
    verifyError(tc, @() disk_laplace_eig(B, Mat, dim + 1), ...
        'disk_laplace_eig:badKRequested');
end

function test_rejects_inconsistent_matrix_dimensions(tc)
    B   = disk_basis_build(10, 5);
    Mat = disk_matrices(B);
    Mat.A = Mat.A(1:end-1, 1:end-1);
    verifyError(tc, @() disk_laplace_eig(B, Mat, 1), ...
        'disk_laplace_eig:badMatrixDimensions');
end
