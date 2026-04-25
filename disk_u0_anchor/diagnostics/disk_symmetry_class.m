function class_str = disk_symmetry_class(U, B)
%DISK_SYMMETRY_CLASS  Minimal radial / non_radial classifier.
%   class_str = DISK_SYMMETRY_CLASS(U, B) returns 'radial' iff the energy
%   in the sin and cos segments combined is below a 1e-6 fraction of the
%   total coefficient energy. Otherwise returns 'non_radial'.
%
%   Coefficient layout (addendum section B):
%     [ sin segment (length M(N-1)) | phi segment (length N) | cos segment (length M(N-1)) ]
%
%   Reference: Phase 2b addendum section G.
    N = B.N; M = B.M;
    sin_end = M * (N - 1);
    phi_end = sin_end + N;
    dim = 2 * M * (N - 1) + N;

    if ~isvector(U) || numel(U) ~= dim
        error('disk_symmetry_class:badCoefficientShape', ...
            'U must be a coefficient vector with length 2*M*(N-1)+N.');
    end

    sin_segment = U(1 : sin_end);
    cos_segment = U(phi_end + 1 : phi_end + M*(N-1));

    norm_total      = norm(U);
    norm_nonradial  = hypot(norm(sin_segment), norm(cos_segment));

    if norm_total == 0 || (norm_nonradial / norm_total)^2 < 1e-6
        class_str = 'radial';
    else
        class_str = 'non_radial';
    end
end
