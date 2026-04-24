function lambdas = amd_eig_only(k_requested)
%AMD_EIG_ONLY Extract from amd.m (Li-Wang 2013 ref) for cross-checking.
%   Returns the requested smallest Dirichlet -Delta eigenvalues on the unit disk
%   computed via amd.m's OWN matrix assembly (lines 22-106 and 165-178 of
%   research_u0_multisolve/liwang_reference/amd.m), using the generalized
%   eigenvalue problem 4 * eig(fja, fj3). The intermediate homotopy-setup
%   code (amd.m lines 107-164) is intentionally omitted because it does
%   not contribute to the eigenvalue computation.
    if nargin < 1
        k_requested = 30;
    end
    format long
    n = 20;
    m = 30;
    % --- amd.m lines 8-21: quadrature + Legendre tableau -------------
    ab = r_jacobi(n+1, 0, 0);
    zd = gauss(n+1, ab);
    rtx = zd(:, 1);
    wtx = zd(:, 2); %#ok<NASGU>
    le = [];
    le(1, :) = ones(n+1, 1);
    le(2, :) = rtx;
    for j = 3:n+1
        le(j, :) = ((2*(j-1)-1)*le(2,:).*le(j-1,:) - (j-2)*le(j-2,:)) / (j-1);
    end
    % --- amd.m lines 22-40: m=0 block (A1, C1) -----------------------
    for j = 1:n-1
        psi1(j, :) = le(j, :) - le(j+1, :); %#ok<AGROW>
    end
    A1 = zeros(n-1); C1 = zeros(n-1);
    for i = 1:n-1
        A1(i, i) = 2*(i-1) + 2;
    end
    for i = 1:n-1
        C1(i, i) = 4*i / ((2*(i-1)+1) * (2*(i-1)+3));
        if i < n-1
            C1(i, i+1) = 4 / ((2*(i-1)+1)*(2*(i-1)+3)*(2*(i-1)+5));
            C1(i+1, i) = C1(i, i+1);
        end
        if i < n-2
            C1(i, i+2) = -2*(i+1) / ((2*(i-1)+3)*(2*(i-1)+5));
            C1(i+2, i) = C1(i, i+2);
        end
    end
    % --- amd.m lines 42-76: m>=1 block (A, B, C) ---------------------
    for j = 1:n-1
        psi(j, :) = le(j, :) - le(j+2, :); %#ok<AGROW>
    end
    A = zeros(n-1); B = zeros(n-1); C = zeros(n-1);
    for i = 1:n-1
        A(i, i) = 4*(i-1) + 6;
        if i < n-1
            A(i, i+1) = 2*(i-1) + 4;
            A(i+1, i) = A(i, i+1);
        end
    end
    for i = 1:n-1
        B(i, i) = 2*(2*(i-1)+3) / (i*(i+1));
        if i < n-1
            B(i, i+1) = -2 / (i+1);
            B(i+1, i) = B(i, i+1);
        end
    end
    for i = 1:n-1
        C(i, i) = 2/(2*(i-1)+1) + 2/(2*(i-1)+5);
        if i < n-1
            C(i, i+1) = 2/((2*(i-1)+1)*(2*(i-1)+5)) ...
                      + 2*(i+2)/((2*(i-1)+5)*(2*(i-1)+7));
            C(i+1, i) = C(i, i+1);
        end
        if i < n-2
            C(i, i+2) = -2/(2*(i-1)+5);
            C(i+2, i) = C(i, i+2);
        end
        if i < n-3
            C(i, i+3) = -2*(i+2) / ((2*(i-1)+5)*(2*(i-1)+7));
            C(i+3, i) = C(i, i+3);
        end
    end
    % --- amd.m lines 77-106: stiffness assembly fja ------------------
    AA = zeros(n-1, (2*m+1)*(n-1), 2*m+1);
    for i = 1:m
        AA(:, :, i) = [zeros(n-1, (i-1)*(n-1)) A zeros(n-1, (2*m+1-i)*(n-1))];
    end
    AA(:, :, m+1) = [zeros(n-1, m*(n-1)) A1 zeros(n-1, m*(n-1))];
    for i = m+2:2*m+1
        AA(:, :, i) = [zeros(n-1, (i-1)*(n-1)) A zeros(n-1, (2*m+1-i)*(n-1))];
    end
    fj1 = [];
    for i = 1:2*m+1
        fj1 = [fj1; AA(:, :, i)]; %#ok<AGROW>
    end
    BB = zeros(n-1, (2*m+1)*(n-1), 2*m+1);
    for i = 1:m
        BB(:, :, i) = [zeros(n-1, (i-1)*(n-1)) i^2*B zeros(n-1, (2*m+1-i)*(n-1))];
    end
    for i = m+2:2*m+1
        BB(:, :, i) = [zeros(n-1, (i-1)*(n-1)) (i-m-1)^2*B zeros(n-1, (2*m+1-i)*(n-1))];
    end
    fj2 = [];
    for i = 1:2*m+1
        fj2 = [fj2; BB(:, :, i)]; %#ok<AGROW>
    end
    fja = fj1 + fj2;
    % --- amd.m lines 165-178: mass assembly fj3 ----------------------
    CC = zeros(n-1, (2*m+1)*(n-1), 2*m+1);
    for i = 1:m
        CC(:, :, i) = [zeros(n-1, (i-1)*(n-1)) C zeros(n-1, (2*m+1-i)*(n-1))];
    end
    CC(:, :, m+1) = [zeros(n-1, m*(n-1)) C1 zeros(n-1, m*(n-1))];
    for i = m+2:2*m+1
        CC(:, :, i) = [zeros(n-1, (i-1)*(n-1)) C zeros(n-1, (2*m+1-i)*(n-1))];
    end
    fj3 = [];
    for i = 1:2*m+1
        fj3 = [fj3; CC(:, :, i)]; %#ok<AGROW>
    end
    % --- generalized eigenvalue problem + 1/4 radial Jacobian --------
    d = eig(fja, fj3);
    d_sorted = sort(real(d));
    lambdas = 4 * d_sorted(1:k_requested);
end
