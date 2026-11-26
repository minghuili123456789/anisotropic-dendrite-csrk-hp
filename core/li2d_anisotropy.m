function [A, fx, fy, hxx, hxy, hyy, muA] = li2d_anisotropy(gx, gy, m, sigma, theta0)
%LI2D_ANISOTROPY Vectorized 2D m-fold anisotropy density A(g), flux, Hessian, and convex shift mu_A.
% A(g) = 0.5 * |g|^2 * b(theta)^2,  b(theta) = 1 + sigma * cos(m * (theta - theta0)).
% Global convex stabilization constant: mu_A = (1 + |sigma|) * max(0, (m^2 - 1)*|sigma| - 1).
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

muA = (1.0 + abs(sigma)) * max(0.0, (m^2 - 1.0) * abs(sigma) - 1.0);

r2 = gx.^2 + gy.^2;
% Smooth mask away from g = 0
nz = r2 > 1e-28;

A = zeros(size(gx));
fx = zeros(size(gx));
fy = zeros(size(gx));
if nargout > 3
    % At g = 0, use isotropic positive-definite tangent Hessian = I so Newton stays well-conditioned
    hxx = ones(size(gx));
    hxy = zeros(size(gx));
    hyy = ones(size(gx));
end

if any(nz, 'all')
    ux = gx(nz);
    uy = gy(nz);
    r2_nz = r2(nz);
    r = sqrt(r2_nz);
    th = atan2(uy, ux);
    ang = m * (th - theta0);
    c = cos(ang);
    s = sin(ang);

    b  = 1.0 + sigma * c;
    bp = -m * sigma * s;

    A(nz) = 0.5 * r2_nz .* (b.^2);

    % Flux: grad_g A = b^2 * g + b * bp * g_perp, where g_perp = (-gy, gx)
    b2 = b.^2;
    bbp = b .* bp;
    fx(nz) = b2 .* ux - bbp .* uy;
    fy(nz) = b2 .* uy + bbp .* ux;

    if nargout > 3
        % Radial-tangential Hessian:
        % H = (b*er + bp*et)*(b*er + bp*et)^T + b*(b + bpp)*et*et^T
        % where er = (ux, uy)/r, et = (-uy, ux)/r, bpp = -m^2 * sigma * c.
        bpp = -(m^2) * sigma * c;
        erx = ux ./ r;
        ery = uy ./ r;
        etx = -ery;
        ety = erx;

        vx = b .* erx + bp .* etx;
        vy = b .* ery + bp .* ety;
        coef_t = b .* (b + bpp);

        hxx(nz) = vx.^2 + coef_t .* (etx.^2);
        hxy(nz) = vx .* vy + coef_t .* (etx .* ety);
        hyy(nz) = vy.^2 + coef_t .* (ety.^2);
    end
end
end
