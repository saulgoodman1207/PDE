function results = run_all_tests()
% RUN_ALL_TESTS Execute every MATLAB function test under disk_u0_anchor/tests.
%   results = RUN_ALL_TESTS() calls matlab.unittest.TestRunner on all
%   test_*.m files in this directory. Returns the TestResult array.
%
%   Usage (from MATLAB):
%       >> cd <worktree>/disk_u0_anchor/tests
%       >> run_all_tests
    here  = fileparts(mfilename('fullpath'));
    disk_root = fileparts(here);
    worktree_root = fileparts(disk_root);

    addpath(here);
    addpath(fullfile(disk_root, 'basis'));
    addpath(fullfile(disk_root, 'basis', 'helpers'));
    addpath(fullfile(disk_root, 'laplacian'));
    addpath(fullfile(disk_root, 'monge_ampere'));
    addpath(fullfile(disk_root, 'diagnostics'));
    addpath(fullfile(disk_root, 'anchors'));
    addpath(fullfile(disk_root, 'io'));
    addpath(fullfile(disk_root, 'demos'));
    addpath(fullfile(worktree_root, 'tmp'));

    liwang_dir = fullfile(worktree_root, 'research_u0_multisolve', 'liwang_reference');
    if isfolder(liwang_dir)
        addpath(liwang_dir);
    end

    suite = matlab.unittest.TestSuite.fromFolder(here);
    runner = matlab.unittest.TestRunner.withTextOutput('OutputDetail', 3);
    results = runner.run(suite);
    disp(table(results));
end
