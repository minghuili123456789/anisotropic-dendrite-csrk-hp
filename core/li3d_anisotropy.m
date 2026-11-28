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
% Exact analytical energy and flux for every nonzero gradient;
% use isotropic positive-definite tangent Hessian = I when |g|^2 <= 1e-28 so Newton stays well-conditioned.
nz_val  = (gx ~= 0) | (gy ~= 0) | (gz ~= 0);
nz_hess = r2 > 1e-28;

sz = size(gx);
A  = zeros(sz);
fx = zeros(sz); fy = zeros(sz); fz = zeros(sz);

need_h = nargout > 4;
if need_h
    Hxx = ones(sz); Hyy = ones(sz); Hzz = ones(sz);
    Hxy = zeros(sz); Hxz = zeros(sz); Hyz = zeros(sz);
end

if any(nz_val, 'all')
    ux = gx(nz_val); uy = gy(nz_val); uz = gz(nz_val);
    r = sqrt(r2(nz_val));
    under = (r == 0);
    if any(under)
        rm = max(max(abs(ux(under)), abs(uy(under))), abs(uz(under)));
        su_x = ux(under) ./ rm; su_y = uy(under) ./ rm; su_z = uz(under) ./ rm;
        r_s = sqrt(su_x.^2 + su_y.^2 + su_z.^2);
        r(under) = rm .* r_s;
        nx = ux ./ r; ny = uy ./ r; nz_v = uz ./ r;
        nx(under) = su_x ./ r_s; ny(under) = su_y ./ r_s; nz_v(under) = su_z ./ r_s;
    else
        nx = ux ./ r; ny = uy ./ r; nz_v = uz ./ r;
    end

    nx2 = nx.^2; ny2 = ny.^2; nz2 = nz_v.^2;
    s4 = nx2.^2 + ny2.^2 + nz2.^2;
    al = 1.0 - 3.0*delta + 4.0*delta*s4;

    dax = 16.0*delta * (nx .* nx2 - s4 .* nx);
    day = 16.0*delta * (ny .* ny2 - s4 .* ny);
    daz = 16.0*delta * (nz_v .* nz2 - s4 .* nz_v);

    al2 = al.^2;
    A(nz_val)  = 0.5 * (r .* al).^2;
    fx(nz_val) = r .* (al2 .* nx + al .* dax);
    fy(nz_val) = r .* (al2 .* ny + al .* day);
    fz(nz_val) = r .* (al2 .* nz_v + al .* daz);

    if need_h && any(nz_hess, 'all')
        sub_h = nz_hess(nz_val);
        nx_h = nx(sub_h); ny_h = ny(sub_h); nz_h = nz_v(sub_h);
        nx2_h = nx2(sub_h); ny2_h = ny2(sub_h); nz2_h = nz2(sub_h);
        s4_h = s4(sub_h); al_h = al(sub_h); al2_h = al2(sub_h);
        dax_h = dax(sub_h); day_h = day(sub_h); daz_h = daz(sub_h);

        c16 = 16.0 * delta;
        n3x = nx_h .* nx2_h; n3y = ny_h .* ny2_h; n3z = nz_h .* nz2_h;
        d2xx = c16 * ((3.0*nx2_h - s4_h) - 8.0*n3x.*nx_h + 6.0*s4_h.*nx2_h);
        d2yy = c16 * ((3.0*ny2_h - s4_h) - 8.0*n3y.*ny_h + 6.0*s4_h.*ny2_h);
        d2zz = c16 * ((3.0*nz2_h - s4_h) - 8.0*n3z.*nz_h + 6.0*s4_h.*nz2_h);
        d2xy = c16 * (-4.0*(n3x.*ny_h + nx_h.*n3y) + 6.0*s4_h.*nx_h.*ny_h);
        d2xz = c16 * (-4.0*(n3x.*nz_h + nx_h.*n3z) + 6.0*s4_h.*nx_h.*nz_h);
        d2yz = c16 * (-4.0*(n3y.*nz_h + ny_h.*n3z) + 6.0*s4_h.*ny_h.*nz_h);

        Hxx(nz_hess) = al2_h + 4.0*al_h.*nx_h.*dax_h + dax_h.^2 + al_h.*d2xx;
        Hyy(nz_hess) = al2_h + 4.0*al_h.*ny_h.*day_h + day_h.^2 + al_h.*d2yy;
        Hzz(nz_hess) = al2_h + 4.0*al_h.*nz_h.*daz_h + daz_h.^2 + al_h.*d2zz;
        Hxy(nz_hess) = 2.0*al_h.*(nx_h.*day_h + dax_h.*ny_h) + dax_h.*day_h + al_h.*d2xy;
        Hxz(nz_hess) = 2.0*al_h.*(nx_h.*daz_h + dax_h.*nz_h) + dax_h.*daz_h + al_h.*d2xz;
        Hyz(nz_hess) = 2.0*al_h.*(ny_h.*daz_h + day_h.*nz_h) + day_h.*daz_h + al_h.*d2yz;
    end
end
end
