function tests = test_disk_polar_plot()
    tests = functiontests(localfunctions);
end

function test_creates_nonempty_png(tc)
    N = 10; M = 3;
    B   = disk_basis_build(N, M);
    Mat = disk_matrices(B);
    gallery = disk_anchor_gallery(B, Mat);
    parab = pick_anchor(gallery, 'parab_neg');

    tmp_file = [tempname, '.png'];
    cleanup = onCleanup(@() cleanup_file(tmp_file)); %#ok<NASGU>

    disk_polar_plot(parab.U0, B, Mat, tmp_file);

    verifyTrue(tc, isfile(tmp_file));
    info = dir(tmp_file);
    verifyGreaterThan(tc, info.bytes, 0);
end

function a = pick_anchor(gallery, label)
    for i = 1:numel(gallery)
        if strcmp(gallery{i}.label, label)
            a = gallery{i};
            return;
        end
    end
    error('anchor "%s" not found', label);
end

function cleanup_file(path)
    if isfile(path)
        delete(path);
    end
end
