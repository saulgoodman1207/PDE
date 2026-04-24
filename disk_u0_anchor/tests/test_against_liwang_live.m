function tests = test_against_liwang_live
    tests = functiontests(localfunctions);
end

function test_our_matches_amd_live(tc)
    here = fileparts(mfilename('fullpath'));
    tmp_dir = fullfile(here, '..', '..', 'tmp');
    if isempty(which('amd_eig_only'))
        addpath(tmp_dir);
    end
    liwang_dir = fullfile(here, '..', '..', ...
        'research_u0_multisolve', 'liwang_reference');
    if isempty(which('r_jacobi')) || isempty(which('gauss'))
        addpath(liwang_dir);
    end

    ours_B   = disk_basis_build(20, 30);
    ours_Mat = disk_matrices(ours_B);
    ours     = disk_laplace_eig(ours_B, ours_Mat, 30);

    theirs = amd_eig_only(30);

    % Both sides are sorted ascending; paper Bessel-zero-squared values
    % are the reference. Dedupe ours (k>=1 modes are 2-fold degenerate)
    % so each side is one-per-symmetry-class before comparing.
    ours_unique   = uniquetol(ours,   1e-6);
    theirs_unique = uniquetol(theirs, 1e-6);
    n_compare = 10;
    verifyGreaterThanOrEqual(tc, numel(ours_unique), n_compare);
    verifyGreaterThanOrEqual(tc, numel(theirs_unique), n_compare);

    rel_err = abs(ours_unique(1:n_compare) - theirs_unique(1:n_compare)) ...
              ./ theirs_unique(1:n_compare);
    fprintf('Max relative error vs amd.m live: %.3e\n', max(rel_err));
    verifyLessThan(tc, max(rel_err), 1e-10);
end
