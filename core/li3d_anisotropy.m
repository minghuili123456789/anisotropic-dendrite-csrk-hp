function [A, fx, fy, fz, Hxx, Hxy, Hxz, Hyy, Hyz, Hzz, muA] = li3d_anisotropy(gx, gy, gz, delta)
%LI3D_ANISOTROPY Vectorized 3D cubic anisotropy density A(g), flux, 3x3 Hessian, and convex shift mu_A.
% A(g) = 0.5 * |g|^2 * b(n)^2,  b(n) = 1 - 3*delta + 4*delta*(nx^4 + ny^4 + nz^4).
% Global convex shift: mu_A = (1 + delta) * max(0, 15*delta - 1) for 0 <= delta < 3/5.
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

muA = (1.0 + delta) * max(0.0, 15.0 * delta - 1.0);

r2 = gx.^2 + gy.^2 + gz.^2;
nz = r2 > 1e-28;

sz = size(gx);
A  = zeros(sz);
fx = zeros(sz); fy = zeros(sz); fz = zeros(sz);

need_h = nargout > 4;
if need_h
    Hxx = ones(sz); Hyy = ones(sz); Hzz = ones(sz);
    Hxy = zeros(sz); Hxz = zeros(sz); Hyz = zeros(sz);
end

if any(nz, 'all')
    ux = gx(nz); uy = gy(nz); uz = gz(nz);
    r = sqrt(r2(nz));
    nx = ux ./ r; ny = uy ./ r; nz_v = uz ./ r;

    nx2 = nx.^2; ny2 = ny.^2; nz2 = nz_v.^2;
    s4 = nx2.^2 + ny2.^2 + nz2.^2;
    al = 1.0 - 3.0*delta + 4.0*delta*s4;

    dax = 16.0*delta * (nx .* nx2 - s4 .* nx);
    day = 16.0*delta * (ny .* ny2 - s4 .* ny);
    daz = 16.0*delta * (nz_v .* nz2 - s4 .* nz_v);

    al2 = al.^2;
    A(nz)  = 0.5 * (r .* al).^2;
    fx(nz) = r .* (al2 .* nx + al .* dax);
    fy(nz) = r .* (al2 .* ny + al .* day);
    fz(nz) = r .* (al2 .* nz_v + al .* daz);

    if need_h
        c16 = 16.0 * delta;
        n3x = nx .* nx2; n3y = ny .* ny2; n3z = nz_v .* nz2;
        d2xx = c16 * ((3.0*nx2 - s4) - 8.0*n3x.*nx + 6.0*s4.*nx2);
        d2yy = c16 * ((3.0*ny2 - s4) - 8.0*n3y.*ny + 6.0*s4.*ny2);
        d2zz = c16 * ((3.0*nz2 - s4) - 8.0*n3z.*nz_v + 6.0*s4.*nz2);
        d2xy = c16 * (-4.0*(n3x.*ny + nx.*n3y) + 6.0*s4.*nx.*ny);
        d2xz = c16 * (-4.0*(n3x.*nz_v + nx.*n3z) + 6.0*s4.*nx.*nz_v);
        d2yz = c16 * (-4.0*(n3y.*nz_v + ny.*n3z) + 6.0*s4.*ny.*nz_v);

        Hxx(nz) = al2 + 4.0*al.*nx.*dax + dax.^2 + al.*d2xx;
        Hyy(nz) = al2 + 4.0*al.*ny.*day + day.^2 + al.*d2yy;
        Hzz(nz) = al2 + 4.0*al.*nz_v.*daz + daz.^2 + al.*d2zz;
        Hxy(nz) = 2.0*al.*(nx.*day + dax.*ny) + dax.*day + al.*d2xy;
        Hxz(nz) = 2.0*al.*(nx.*daz + dax.*nz_v) + dax.*daz + al.*d2xz;
        Hyz(nz) = 2.0*al.*(ny.*daz + day.*nz_v) + day.*daz + al.*d2yz;
    end
end
end
