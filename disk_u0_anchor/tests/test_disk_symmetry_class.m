function tests = test_disk_symmetry_class()
    tests = functiontests(localfunctions);
end

function test_pure_phi_is_radial(tc)
    N = 10; M = 5;
    B = disk_basis_build(N, M);
    dim = 2*M*(N-1) + N;
    U = zeros(dim, 1);
    % Drop unit weight in phi block (k=0)
    U(M*(N-1) + 3) = 1;
    verifyEqual(tc, disk_symmetry_class(U, B), 'radial');
end

function test_pure_cos2_is_non_radial(tc)
    N = 10; M = 5; m = 2;
    B = disk_basis_build(N, M);
    dim = 2*M*(N-1) + N;
    U = zeros(dim, 1);
    % cos block, mode m=2, j=1
    col = M*(N-1) + N + (m-1)*(N-1) + 2;
    U(col) = 1;
    verifyEqual(tc, disk_symmetry_class(U, B), 'non_radial');
end

function test_tiny_pure_cos_is_non_radial(tc)
    N = 10; M = 5; m = 2;
    B = disk_basis_build(N, M);
    dim = 2*M*(N-1) + N;
    U = zeros(dim, 1);
    col = M*(N-1) + N + (m-1)*(N-1) + 2;
    U(col) = 1e-200;
    verifyEqual(tc, disk_symmetry_class(U, B), 'non_radial');
end

function test_dominant_phi_with_small_perturbation_above_threshold(tc)
    N = 10; M = 5;
    B = disk_basis_build(N, M);
    dim = 2*M*(N-1) + N;
    U = zeros(dim, 1);
    U(M*(N-1) + 1) = 1.0;            % phi block
    U(M*(N-1) + N + 1) = 1e-2;       % cos block (energy ratio = 1e-4 > 1e-6)
    verifyEqual(tc, disk_symmetry_class(U, B), 'non_radial');
end

function test_dominant_phi_with_noise_below_threshold(tc)
    N = 10; M = 5;
    B = disk_basis_build(N, M);
    dim = 2*M*(N-1) + N;
    U = zeros(dim, 1);
    U(M*(N-1) + 1) = 1.0;            % phi block
    U(M*(N-1) + N + 1) = 1e-4;       % cos block (energy ratio = 1e-8 < 1e-6)
    verifyEqual(tc, disk_symmetry_class(U, B), 'radial');
end

function test_zero_vector_is_radial(tc)
    N = 8; M = 3;
    B = disk_basis_build(N, M);
    dim = 2*M*(N-1) + N;
    U = zeros(dim, 1);
    verifyEqual(tc, disk_symmetry_class(U, B), 'radial');
end

function test_extra_long_vector_errors(tc)
    N = 8; M = 3;
    B = disk_basis_build(N, M);
    dim = 2*M*(N-1) + N;
    U = zeros(dim + 1, 1);
    verifyError(tc, @() disk_symmetry_class(U, B), ...
        'disk_symmetry_class:badCoefficientShape');
end

function test_matrix_input_errors(tc)
    N = 8; M = 3;
    B = disk_basis_build(N, M);
    U = zeros(2, 2);
    verifyError(tc, @() disk_symmetry_class(U, B), ...
        'disk_symmetry_class:badCoefficientShape');
end
