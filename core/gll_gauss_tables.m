function ref = gll_gauss_tables(p, quad_extra)
%GLL_GAUSS_TABLES 1D reference GLL nodes, differentiation matrix, and common Gauss rule.
% Uses nq = 3*p + 1 + quad_extra Gauss-Legendre points per direction so that
% polynomial mass (2p), quartic well (4p), quintic latent heat (5p), and
% sextic stabilizer / coupling h'(phi)*v*z (6p) are ALL integrated EXACTLY.
%
% Copyright (c) 2026 Minghui Li, Zixian Liu, and Shipeng Xu
% School of Mathematical Sciences, Jiangxi Science and Technology Normal University,
% Nanchang 330038, China. Contact: minghuili_xmu@163.com
% License: MIT (see LICENSE in repository root).
% Citation: If you use this code or method in your work, please cite:
%   M. Li, Z. Liu, and S. Xu, "A Second-Order Original-Energy-Dissipative Convex
%   Splitting and Balanced-Tree hp Spectral-Element Method for Thermodynamically
%   Consistent Anisotropic Dendritic Solidification" (2026).
%   https://github.com/minghuili123456789/anisotropic-dendrite-csrk-hp

if nargin < 2, quad_extra = 0; end
xi = gll_nodes(p);
D = gll_diff_matrix(xi);

nq = 3 * p + 1 + quad_extra;
[xq, wq] = gauss_legendre(nq);

V = bary_interp_matrix(xi, xq);
G = V * D;

% Exact 1D mass and stiffness on [-1, 1]
M1 = V' * (wq .* V);
M1 = 0.5 * (M1 + M1');
K1 = G' * (wq .* G);
K1 = 0.5 * (K1 + K1');

% 1D child restriction matrices (parent [-1,1] -> left [-1,0] and right [0,1])
R_left  = bary_interp_matrix(xi, 0.5 * (xi - 1));
R_right = bary_interp_matrix(xi, 0.5 * (xi + 1));

ref = struct('p', p, 'n', p + 1, 'nq', nq, ...
    'xi', xi, 'D', D, 'xq', xq, 'wq', wq, ...
    'V', V, 'G', G, 'M1', M1, 'K1', K1, ...
    'R_left', R_left, 'R_right', R_right);
end

function xi = gll_nodes(p)
if p == 1
    xi = [-1; 1];
    return;
end
% Chebyshev initial guess + Newton-Raphson on P'_p(x) = 0
k = (0:p)';
xi = -cos(pi * k / p);
xi(1) = -1; xi(end) = 1;
for it = 1:30
    P = zeros(p + 1, p + 1);
    P(:, 1) = 1;
    P(:, 2) = xi;
    for j = 2:p
        P(:, j+1) = ((2*j - 1) .* xi .* P(:, j) - (j - 1) .* P(:, j-1)) / j;
    end
    % P'_p(x) = p*(x*P_p - P_{p-1}) / (x^2 - 1)
    % Newton update for (1-x^2) P'_p(x) = 0:
    % d/dx [(1-x^2) P'_p] = -p(p+1) P_p
    % So dx = -(x*P_p - P_{p-1}) / ((p+1)*P_p)
    dx = (xi .* P(:, p+1) - P(:, p)) ./ ((p + 1) * P(:, p+1));
    dx(1) = 0; dx(end) = 0;
    xi = xi - dx;
    if max(abs(dx)) < 1e-15
        break;
    end
end
xi(1) = -1; xi(end) = 1;
end

function [x, w] = gauss_legendre(n)
% Golub-Welsch symmetric tridiagonal Jacobi matrix
if n == 1
    x = 0; w = 2; return;
end
i = (1:n-1)';
beta = i ./ sqrt(4*i.^2 - 1);
J = diag(beta, 1) + diag(beta, -1);
[V, D] = eig(J);
[x, idx] = sort(diag(D));
w = 2 * (V(1, idx)').^2;
end

function D = gll_diff_matrix(xi)
n = numel(xi);
% Barycentric weights
w = ones(n, 1);
for i = 1:n
    diff_ij = xi(i) - xi([1:i-1, i+1:n]);
    w(i) = 1.0 / prod(diff_ij);
end
D = zeros(n, n);
for i = 1:n
    for j = 1:n
        if i ~= j
            D(i, j) = (w(j) / w(i)) / (xi(i) - xi(j));
        end
    end
    D(i, i) = -sum(D(i, :));
end
end

function M = bary_interp_matrix(x_src, x_dst)
ns = numel(x_src);
nd = numel(x_dst);
w = ones(ns, 1);
for i = 1:ns
    w(i) = 1.0 / prod(x_src(i) - x_src([1:i-1, i+1:ns]));
end
M = zeros(nd, ns);
for i = 1:nd
    d = x_dst(i) - x_src;
    [min_d, idx] = min(abs(d));
    if min_d < 1e-14
        M(i, idx) = 1.0;
    else
        tmp = w ./ d;
        M(i, :) = (tmp / sum(tmp))';
    end
end
end
