function tests = test_disk_measure_quadrature()
    tests = functiontests(localfunctions);
end

function test_polar_jacobian_integrates_area_and_radial_moments(tc)
    B = disk_basis_build(12, 4);

    verifyEqual(tc, disk_integral(B, @(r, theta) 1 + 0*r + 0*theta), ...
        pi, 'AbsTol', 1e-13);
    verifyEqual(tc, disk_integral(B, @(r, theta) r.^2 + 0*theta), ...
        pi / 2, 'AbsTol', 1e-13);
    verifyEqual(tc, disk_integral(B, @(r, theta) r.^4 + 0*theta), ...
        pi / 3, 'AbsTol', 1e-13);
end

function test_polar_jacobian_integrates_cartesian_second_moments(tc)
    B = disk_basis_build(12, 4);

    x2 = disk_integral(B, @(r, theta) (r .* cos(theta)).^2);
    y2 = disk_integral(B, @(r, theta) (r .* sin(theta)).^2);
    xy = disk_integral(B, @(r, theta) (r .* cos(theta)) .* (r .* sin(theta)));

    verifyEqual(tc, x2, pi / 4, 'AbsTol', 1e-13);
    verifyEqual(tc, y2, pi / 4, 'AbsTol', 1e-13);
    verifyEqual(tc, xy, 0, 'AbsTol', 1e-13);
end

function value = disk_integral(B, f)
    value = 0;
    nr = B.N + 1;
    nt = 4 * B.M + 1;
    for i = 1:nr
        r = B.rtx(i);
        for k = 1:nt
            theta = B.rty(k);
            value = value + B.wtx(i) * B.wty * r * f(r, theta);
        end
    end
end
