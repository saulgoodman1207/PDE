function paths = sg_add_paths()
%SG_ADD_PATHS Add paths needed by the isolated SG comparison folder.
    sg_root = fileparts(mfilename('fullpath'));
    worktree_root = fileparts(fileparts(sg_root));
    disk_root = fullfile(worktree_root, 'disk_u0_anchor');
    liwang_dir = fullfile(worktree_root, 'research_u0_multisolve', 'liwang_reference');

    addpath(sg_root);
    addpath(fullfile(disk_root, 'basis'));
    addpath(fullfile(disk_root, 'basis', 'helpers'));
    addpath(fullfile(disk_root, 'laplacian'));
    addpath(fullfile(disk_root, 'monge_ampere'));
    addpath(fullfile(disk_root, 'diagnostics'));
    addpath(fullfile(disk_root, 'anchors'));
    if isfolder(liwang_dir)
        addpath(liwang_dir);
    end

    paths = struct( ...
        'sg_root', sg_root, ...
        'worktree_root', worktree_root, ...
        'disk_root', disk_root, ...
        'liwang_dir', liwang_dir);
end
