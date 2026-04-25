function disk_polar_plot(U, B, Mat, output_path)
%DISK_POLAR_PLOT Render a disk polar-grid solution as a masked PNG surface.
%   disk_polar_plot(U, B, Mat, output_path) evaluates U on the basis grid,
%   interpolates it to a Cartesian mesh over [-1,1]^2, masks points outside
%   the unit disk, and writes an invisible 3-D surface plot to output_path.
    nr = B.N + 1;
    nt = 4 * B.M + 1;

    grid_vals = reshape(Mat.E * U, nt, nr).';
    theta = B.rty(:).';
    r = B.rtx(:);

    theta_loop = [theta, theta(1) + 2*pi];
    grid_loop = [grid_vals, grid_vals(:, 1)];
    [Theta, R] = meshgrid(theta_loop, r);
    Xp = R .* cos(Theta);
    Yp = R .* sin(Theta);

    x = linspace(-1, 1, 100);
    y = linspace(-1, 1, 100);
    [X, Y] = meshgrid(x, y);
    old_warning = warning('off', 'MATLAB:griddata:DuplicateDataPoints');
    warning_cleanup = onCleanup(@() warning(old_warning)); %#ok<NASGU>
    Z = griddata(Xp(:), Yp(:), grid_loop(:), X, Y, 'cubic');
    Z(X.^2 + Y.^2 > 1) = NaN;

    fig = figure('Visible', 'off');
    cleanup = onCleanup(@() close(fig)); %#ok<NASGU>
    surf(X, Y, Z, 'EdgeColor', 'none');
    view(3);
    axis tight;
    xlabel('x');
    ylabel('y');
    zlabel('u');
    shading interp;
    print(fig, output_path, '-dpng', '-r150');
end
