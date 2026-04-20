function L = legendre_at_nodes(nmax, x)
%LEGENDRE_AT_NODES Shifted Legendre polynomials on [0,1] at given nodes.
%   L = LEGENDRE_AT_NODES(nmax, x) returns an (nmax+1) x numel(x) matrix
%   whose (j+1)-th row is L_j(x(:)), where
%
%       L_0(x)  = 1
%       L_1(x)  = 2x - 1
%       L_{j+1} = ((2j+1)(2x-1) L_j - j L_{j-1}) / (j+1)
%
%   These are Li-Wang / paper §3.2 "shifted Legendre". Orthogonal on
%   [0,1] with weight 1 and norm 1/(2n+1).
    if nmax < 0 || nmax ~= round(nmax)
        error('legendre_at_nodes:badNmax', 'nmax must be a non-negative integer.');
    end
    xr = x(:).';                         % row vector
    L  = zeros(nmax+1, numel(xr));
    L(1, :) = 1;
    if nmax >= 1
        L(2, :) = 2*xr - 1;
    end
    for j = 1:nmax-1
        L(j+2, :) = ((2*j+1) * (2*xr-1) .* L(j+1, :) - j * L(j, :)) / (j+1);
    end
end
