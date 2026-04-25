function d = disk_l2_distance(U_A, U_B, B, Mat)
%DISK_L2_DISTANCE  Polar-Jacobian L2 distance between two coefficient vectors.
%   d = DISK_L2_DISTANCE(U_A, U_B, B, Mat) returns
%
%       d = sqrt( sum_q w_quad(q) * ((Mat.E * (U_A - U_B))_q)^2 )
%
%   with polar-Jacobian weights w_quad(q) = B.wtx(i) * B.wty * B.rtx(i)
%   for q = (i-1)*(4M+1) + k. Same weight formula as disk_ma_residual.
%
%   Reference: Phase 2b addendum section D.
    N = B.N; M = B.M;
    nr = N + 1;
    nt = 4 * M + 1;

    diff_grid = Mat.E * (U_A - U_B);

    w_quad = zeros(nr * nt, 1);
    for i = 1:nr
        base = (i - 1) * nt;
        w_quad(base + 1 : base + nt) = B.wtx(i) * B.wty * B.rtx(i);
    end

    d = sqrt(sum(w_quad .* diff_grid.^2));
end
