function coeffs = disk_l2_project_coefficients(weak_coeffs, Mat)
%DISK_L2_PROJECT_COEFFICIENTS Convert weak moments E'WF to L2 coefficients.
%   coeffs solves (E'WE) coeffs = weak_coeffs using the cached Cholesky
%   factor produced by disk_matrices.
    coeffs = Mat.L2_mass_chol.' \ (Mat.L2_mass_chol \ weak_coeffs);
end
