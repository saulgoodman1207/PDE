function phase1_laplace_eig_demo()
%PHASE1_LAPLACE_EIG_DEMO Reproduce Li-Wang 2013 disk eigenvalues.
%   Runs disk_laplace_eig at (N=20, M=30) and tabulates the first 10
%   UNIQUE Dirichlet -Delta eigenvalues on the unit disk alongside the
%   paper's published values (symmetry-class representatives). Because
%   k>=1 modes are 2-fold degenerate (sin/cos pair), we pull 30
%   algebraic eigenvalues and dedupe via uniquetol to match the paper's
%   unique list.
    addpath(genpath(fullfile(fileparts(mfilename('fullpath')), '..')));
    addpath(genpath(fullfile(fileparts(mfilename('fullpath')), '..', '..', ...
        'research_u0_multisolve', 'liwang_reference')));

    paper_values = [ ...
        5.7831859629;  14.6819706421; 26.3746164272; 30.4712623437; ...
        40.7064658182; 49.2184563217; 57.5829409033; 70.8499989191; ...
        74.8870067907; 76.9389283336];
    paper_symmetries = { ...
        'O(2)', 'Gamma_1', 'Gamma_d', 'O(2)', 'D_3', ...
        'Gamma_1', 'D_4', 'Gamma_d', 'O(2)', 'D_5'};

    N = 20; M = 30;
    fprintf('Assembling disk basis (N=%d, M=%d) ...\n', N, M);
    B = disk_basis_build(N, M);
    Mat = disk_matrices(B);
    fprintf('Computing 30 smallest algebraic eigenvalues ...\n');
    tic;
    lambdas_alg = disk_laplace_eig(B, Mat, 30);
    elapsed = toc;
    fprintf('Done in %.2f seconds.\n', elapsed);

    % Dedupe degenerate sin/cos pairs (see test_disk_laplace_eig comments
    % for the tolerance rationale).
    unique_lambdas = uniquetol(lambdas_alg, 1e-6);
    lambdas = unique_lambdas(1:10);

    rel_err = abs(lambdas(:) - paper_values) ./ paper_values;
    T = table((1:10)', lambdas(:), paper_values, rel_err, paper_symmetries.', ...
        'VariableNames', {'k', 'ours', 'Li_Wang_paper', 'RelErr', 'Symmetry'});
    disp(T);

    out_dir = fullfile('output', 'disk_phase1_laplace_eig');
    if ~exist(out_dir, 'dir'); mkdir(out_dir); end
    writetable(T, fullfile(out_dir, 'eigenvalues.csv'));
    fprintf('\nWrote %s\n', fullfile(out_dir, 'eigenvalues.csv'));

    if max(rel_err) >= 1e-6
        error('phase1_laplace_eig_demo:mismatch', ...
            'Max relative error %.2e exceeds 1e-6 tolerance.', max(rel_err));
    end
    fprintf('\nAll eigenvalues match paper values within RelTol 1e-6.\n');
end
