function T = sg_disk_transfer_matrix(B_src, B_tgt, Mat_tgt)
%SG_DISK_TRANSFER_MATRIX L2 transfer from source coefficients to target.
%   T maps U_src to target coefficients by evaluating the source expansion
%   on the target polar grid and applying the target discrete L2 projection:
%       T = G_t^{-1} E_t' W_t E_{src->tgt}.
    E_cross = sg_disk_cross_eval_matrix(B_src, B_tgt);
    weak = Mat_tgt.E.' * (Mat_tgt.quad_weights .* E_cross);
    T = Mat_tgt.L2_mass_chol.' \ (Mat_tgt.L2_mass_chol \ weak);
end
