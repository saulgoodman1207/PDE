function [D_x, D_y] = sg_example6_gradient_matrices(B, Mat)
%SG_EXAMPLE6_GRADIENT_MATRICES Cartesian gradient matrices on the disk grid.
    persistent cache
    if isempty(cache)
        cache = struct('q', {}, 'dim', {}, 'D_x', {}, 'D_y', {});
    end
    q = size(Mat.E, 1);
    dim = size(Mat.E, 2);
    for i = 1:numel(cache)
        if cache(i).q == q && cache(i).dim == dim
            D_x = cache(i).D_x;
            D_y = cache(i).D_y;
            return;
        end
    end

    nr = B.N + 1;
    nt = 4 * B.M + 1;
    theta = B.rty(:).';
    r = B.rtx(:);
    c_grid = reshape(repmat(cos(theta), nr, 1).', [], 1);
    s_grid = reshape(repmat(sin(theta), nr, 1).', [], 1);
    r_grid = reshape(repmat(r, 1, nt).', [], 1);

    D_x = (c_grid .* Mat.D_r) - ((s_grid ./ r_grid) .* Mat.D_t);
    D_y = (s_grid .* Mat.D_r) + ((c_grid ./ r_grid) .* Mat.D_t);
    cache(end+1) = struct('q', q, 'dim', dim, 'D_x', D_x, 'D_y', D_y); %#ok<AGROW>
end
