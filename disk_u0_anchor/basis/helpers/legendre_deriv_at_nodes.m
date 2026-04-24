function [Ld, Ldd] = legendre_deriv_at_nodes(nmax, x)
%LEGENDRE_DERIV_AT_NODES Derivatives of shifted Legendre polynomials.
%   [Ld, Ldd] = LEGENDRE_DERIV_AT_NODES(nmax, x) returns two
%   (nmax+1)-by-numel(x) tables. Row j+1 contains L_j'(x) or L_j''(x),
%   where L_j is the shifted Legendre polynomial on [0, 1].
    if ~isnumeric(nmax) || ~isscalar(nmax) || ~isfinite(nmax) || ...
            nmax < 0 || nmax ~= round(nmax)
        error('legendre_deriv_at_nodes:badNmax', ...
            'nmax must be a non-negative integer scalar.');
    end

    xr = x(:).';
    L = legendre_at_nodes(nmax, xr);
    Ld = zeros(nmax + 1, numel(xr));
    Ldd = zeros(nmax + 1, numel(xr));

    if nmax >= 1
        Ld(2, :) = 2;
    end

    for j = 1:nmax-1
        z = 2 * xr - 1;
        Ld(j+2, :) = ((2*j + 1) .* (2 * L(j+1, :) + z .* Ld(j+1, :)) ...
                     - j * Ld(j, :)) / (j + 1);
        Ldd(j+2, :) = ((2*j + 1) .* (4 * Ld(j+1, :) + z .* Ldd(j+1, :)) ...
                      - j * Ldd(j, :)) / (j + 1);
    end
end
