function weak = sg_disk_weak_moments(grid_values, Mat)
%SG_DISK_WEAK_MOMENTS Compute discrete Galerkin moments E' * W * f.
    weak = Mat.E.' * (Mat.quad_weights .* grid_values);
end
