function res = disk_convexity_check(U, Mat)
%DISK_CONVEXITY_CHECK  Hessian min/max eigenvalues on the Gauss tensor grid.
%   res = DISK_CONVEXITY_CHECK(U, Mat) returns a struct with fields:
%       res.min_eig      - min over q of lambda_min(H(q))
%       res.max_eig      - max over q of lambda_max(H(q))
%       res.indef_ratio  - fraction of grid nodes where H(q) is indefinite
%                          (lambda_min < -1e-8 AND lambda_max > 1e-8)
%
%   Closed-form 2x2 eigenvalues:
%       trace(q) = u_xx(q) + u_yy(q)
%       disc(q)  = sqrt((u_xx - u_yy)^2 + 4 u_xy^2)
%       lambda_min(q) = (trace - disc) / 2
%       lambda_max(q) = (trace + disc) / 2
%
%   Reference: Phase 2b addendum section E.
    uxx = Mat.D_xx * U;
    uyy = Mat.D_yy * U;
    uxy = Mat.D_xy * U;

    trace_q = uxx + uyy;
    disc_q  = sqrt((uxx - uyy).^2 + 4 * uxy.^2);
    lam_min = (trace_q - disc_q) / 2;
    lam_max = (trace_q + disc_q) / 2;

    res.min_eig     = min(lam_min);
    res.max_eig     = max(lam_max);
    res.indef_ratio = sum(lam_min < -1e-8 & lam_max > 1e-8) / numel(lam_min);
end
