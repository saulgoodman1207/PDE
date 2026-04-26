function w_quad = disk_quadrature_weights(B)
%DISK_QUADRATURE_WEIGHTS Polar-Jacobian quadrature weights on disk grid.
%   w_quad(q) = w_r(i) * w_theta * r_i for q = (i-1)*(4*M+1)+k.
    nr = B.N + 1;
    nt = 4 * B.M + 1;
    w_quad = zeros(nr * nt, 1);
    for i = 1:nr
        row = (i - 1) * nt + (1:nt);
        w_quad(row) = B.wtx(i) * B.wty * B.rtx(i);
    end
end
