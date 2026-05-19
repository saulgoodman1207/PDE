function make_sg_solution_shape_figures()
%MAKE_SG_SOLUTION_SHAPE_FIGURES Rebuild paper solution-shape figures from SG data.
%   This keeps the visual construction used by the previous manuscript asset
%   generator, but replaces the input coefficients with the isolated SG run.
    this_dir = fileparts(mfilename('fullpath'));
    worktree_root = fileparts(fileparts(this_dir));
    addpath(genpath(fullfile(worktree_root, 'disk_u0_anchor')));
    addpath(fullfile(worktree_root, 'research_u0_multisolve', ...
        'liwang_reference'));

    sg_dir = fullfile(worktree_root, 'output', ...
        'disk_sg_state_examples_for_paper', '20260519_182537');
    data = load(fullfile(sg_dir, 'solutions.mat'), 'solutions');

    shallow = find_solution(data.solutions, "exp_neg_u", 1.0, 1, 16, 16);
    deep = find_solution(data.solutions, "exp_neg_u", 1.0, 2, 16, 16);
    [X1, Y1, Z1] = surface_from_coefficients(shallow.U, 16, 16);
    [X2, Y2, Z2] = surface_from_coefficients(deep.U, 16, 16);
    [r1, u1] = radial_trace(X1, Y1, Z1);
    [r2, u2] = radial_trace(X2, Y2, Z2);

    fig = figure('Visible', 'off', 'Color', 'w', ...
        'Units', 'centimeters', 'Position', [2, 2, 16.0, 5.3]);
    tiled = tiledlayout(fig, 1, 3, 'Padding', 'compact', ...
        'TileSpacing', 'compact');
    colors = paper_colors();

    ax1 = nexttile(tiled, 1);
    hold(ax1, 'on');
    plot(ax1, r1, u1, '-', 'Color', colors.blue, 'LineWidth', 1.25);
    plot(ax1, r2, u2, '-', 'Color', colors.orange, 'LineWidth', 1.25);
    text(ax1, 0.08, u1(1) + 0.20, 'shallow', ...
        'Color', colors.blue, 'FontName', 'Times New Roman', ...
        'FontSize', 7.4, 'Interpreter', 'tex');
    text(ax1, 0.08, u2(1) + 0.42, 'deep', ...
        'Color', colors.orange, 'FontName', 'Times New Roman', ...
        'FontSize', 7.4, 'Interpreter', 'tex');
    box(ax1, 'off');
    grid(ax1, 'on');
    xlabel(ax1, 'r', 'Interpreter', 'tex');
    ylabel(ax1, 'u_N(r)', 'Interpreter', 'tex');
    title(ax1, 'a  radial profiles', 'Interpreter', 'tex', ...
        'FontWeight', 'normal');
    xlim(ax1, [0, 1]);
    ylim(ax1, [min([u1(:); u2(:)]) * 1.04, 0.25]);
    set(ax1, 'FontName', 'Times New Roman', 'FontSize', 7.6, ...
        'LineWidth', 0.65, 'TickDir', 'out', 'Layer', 'top', ...
        'GridColor', [0.84, 0.84, 0.84], 'GridAlpha', 0.3);

    clim = [min([Z1(:); Z2(:)]), 0];
    ax2 = nexttile(tiled, 2);
    plot_disk_solution_map(ax2, X1, Y1, Z1, clim, ...
        'b  shallow branch');
    ax3 = nexttile(tiled, 3);
    plot_disk_solution_map(ax3, X2, Y2, Z2, clim, ...
        'c  deep branch');
    cb = colorbar(ax3);
    cb.Label.String = 'u_N';
    cb.Label.Interpreter = 'tex';
    cb.FontName = 'Times New Roman';
    cb.FontSize = 7.2;

    stem = fullfile(this_dir, ...
        'example5_exp_neg_u_lambda1_two_convex_solution_shapes_sg');
    % MATLAB's vector PDF export can render text glyphs as filled boxes after
    % inclusion in XeLaTeX on this Windows toolchain. Keep the same plotting
    % pipeline, but rasterize the PDF export so labels are embedded reliably.
    exportgraphics(fig, stem + ".pdf", 'ContentType', 'image', ...
        'Resolution', 600);
    exportgraphics(fig, stem + ".png", 'Resolution', 600);
    close(fig);
end

function sol = find_solution(solutions, equation, lambda, root_idx, N, M)
    for i = 1:numel(solutions)
        if string(solutions(i).equation) == equation ...
                && abs(solutions(i).lambda - lambda) < 1e-12 ...
                && solutions(i).root_idx == root_idx ...
                && solutions(i).N == N ...
                && solutions(i).M == M
            sol = solutions(i);
            return;
        end
    end
    error('sgSolutionFigure:missingSolution', ...
        'Missing solution %s lambda %.12g root %d N=%d M=%d.', ...
        equation, lambda, root_idx, N, M);
end

function [X, Y, Z] = surface_from_coefficients(U, N, M)
    B = disk_basis_build(N, M);
    Mat = disk_matrices(B);
    vals = Mat.E * U;
    nt = 4 * B.M + 1;
    Z = reshape(vals, nt, B.N + 1).';
    [Theta, R] = meshgrid(B.theta_nodes, B.r_nodes);
    X = R .* cos(Theta);
    Y = R .* sin(Theta);
end

function plot_disk_solution_map(ax, X, Y, Z, clim, title_text)
    levels = linspace(clim(1), clim(2), 24);
    q = linspace(-1, 1, 260);
    [Xq, Yq] = meshgrid(q, q);
    Rq = hypot(Xq, Yq);
    [r, u] = radial_trace(X, Y, Z);
    Zq = interp1(r, u, min(Rq, 1), 'pchip');
    Zq(Rq > 1) = NaN;
    contourf(ax, Xq, Yq, Zq, levels, 'LineStyle', 'none');
    hold(ax, 'on');
    theta = linspace(0, 2*pi, 240);
    plot(ax, cos(theta), sin(theta), 'Color', [0.20, 0.20, 0.20], ...
        'LineWidth', 0.55);
    hold(ax, 'off');
    axis(ax, 'equal');
    xlim(ax, [-1.03, 1.03]);
    ylim(ax, [-1.03, 1.03]);
    box(ax, 'off');
    grid(ax, 'off');
    caxis(ax, clim);
    colormap(ax, surface_colormap(128));
    xlabel(ax, 'x', 'Interpreter', 'tex');
    ylabel(ax, 'y', 'Interpreter', 'tex');
    title(ax, title_text, 'Interpreter', 'tex', 'FontWeight', 'normal');
    set(ax, 'FontName', 'Times New Roman', 'FontSize', 7.6, ...
        'LineWidth', 0.55, 'TickDir', 'out', 'Layer', 'top');
end

function [r, u] = radial_trace(X, Y, Z)
    r = sqrt(X(:, 1).^2 + Y(:, 1).^2);
    u = Z(:, 1);
    [r, idx] = sort(r(:));
    u = u(idx);
end

function colors = paper_colors()
    colors = struct();
    colors.blue = [15, 77, 146] ./ 255;
    colors.orange = [190, 97, 36] ./ 255;
end

function cmap = surface_colormap(n)
    anchors = [ ...
        38, 74, 120; ...
        58, 132, 150; ...
        143, 190, 151; ...
        241, 210, 134] ./ 255;
    cmap = interpolate_colormap(anchors, n);
end

function cmap = interpolate_colormap(anchors, n)
    x = linspace(0, 1, size(anchors, 1));
    xi = linspace(0, 1, n);
    cmap = [interp1(x, anchors(:, 1), xi, 'pchip').', ...
        interp1(x, anchors(:, 2), xi, 'pchip').', ...
        interp1(x, anchors(:, 3), xi, 'pchip').'];
    cmap = min(max(cmap, 0), 1);
end
