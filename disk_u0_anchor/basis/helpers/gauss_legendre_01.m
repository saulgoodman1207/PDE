function [x, w] = gauss_legendre_01(N)
%GAUSS_LEGENDRE_01 N-point Gauss-Legendre quadrature shifted to [0,1].
%   [x, w] = GAUSS_LEGENDRE_01(N) returns column vectors of N nodes x
%   in (0,1) and N weights w such that
%
%       int_0^1 f(t) dt  ≈  sum(w .* f(x))
%
%   is exact for polynomials of degree ≤ 2N-1.
%
%   Internally delegates to Li-Wang's r_jacobi + gauss routines and then
%   maps [-1,1] → [0,1] via the affine change of variable t = (ξ+1)/2.
%
%   See also:  research_u0_multisolve/liwang_reference/{r_jacobi,gauss}.m
    if N < 1 || N ~= round(N)
        error('gauss_legendre_01:badN', 'N must be a positive integer.');
    end
    ab = r_jacobi(N, 0, 0);      % Legendre recurrence on [-1,1]
    xw = gauss(N, ab);
    xi = xw(:, 1);
    wi = xw(:, 2);
    x = 0.5 * (xi + 1);          % shift nodes to [0,1]
    w = 0.5 * wi;                % jacobian of the 1/2 stretch
end
