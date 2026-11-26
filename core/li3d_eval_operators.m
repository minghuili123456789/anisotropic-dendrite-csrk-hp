function out = li3d_eval_operators(sp, a, b, Hbar, par, mode)
%LI3D_EVAL_OPERATORS Matrix-free sum-factorized 3D common-quadrature evaluation of
% energies, weak loads, Hessian action, and coupling action on a 2:1-balanced hp octree.
% mode: 'energy' (energies + weak gradients), 'full' (+ cached Gauss Hessian for matrix-free matvec),
%       'coupling' (cached Gauss h'(phi) for matrix-free Bc matvec).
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

if nargin < 6, mode = 'energy'; end

cT = par.lam / (par.eps * par.K);
inv_eps2 = 1.0 / (par.eps^2);
muA = (1.0 + par.delta) * max(0.0, 15.0 * par.delta - 1.0);

phi_b = sp.J * a;
ng = numel(sp.groups);

if strcmp(mode, 'coupling')
    w_hp_groups = cell(ng, 1);
    for g = 1:ng
        gr = sp.groups{g};
        V = gr.ref.V;
        Phi_loc = reshape(phi_b(gr.dofs), gr.np, gr.np, gr.np, gr.nc);
        Phi_q = tensor3_apply(Phi_loc, V, V, V);
        w_hp_groups{g} = gr.W3 .* ((1.0 - Phi_q.^2).^2);
    end
    out = @(v) apply_Bc_3d(sp, w_hp_groups, v);
    return;
end

need_hess = strcmp(mode, 'full');
cache = cell(ng, 1);
h_int = 0.0; G_int = 0.0; E_grad = 0.0; E_well = 0.0;

for g = 1:ng
    gr = sp.groups{g};
    V = gr.ref.V; G = gr.ref.G; W3 = gr.W3;
    Phi_loc = reshape(phi_b(gr.dofs), gr.np, gr.np, gr.np, gr.nc);
    Phi_q = tensor3_apply(Phi_loc, V, V, V);
    Gx_q  = (1.0 / gr.Jx) * tensor3_apply(Phi_loc, G, V, V);
    Gy_q  = (1.0 / gr.Jy) * tensor3_apply(Phi_loc, V, G, V);
    Gz_q  = (1.0 / gr.Jz) * tensor3_apply(Phi_loc, V, V, G);

    p2 = Phi_q.^2; p4 = p2.^2;
    h_q  = Phi_q .* (1.0 + p2 .* (-2.0/3.0 + p2 / 5.0));
    hp_q = (1.0 - p2).^2;
    G_q  = 0.5 + p2 + 0.2 * (p4 .* p2);
    Gp_q = 2.0 * Phi_q + 1.2 * (p4 .* Phi_q);

    if need_hess
        [A_q, fx_q, fy_q, fz_q, Hxx, Hxy, Hxz, Hyy, Hyz, Hzz] = li3d_anisotropy(Gx_q, Gy_q, Gz_q, par.delta);
        hpp_q = 4.0 * Phi_q .* (p2 - 1.0);
        Gpp_q = 2.0 + 6.0 * p4;
    else
        [A_q, fx_q, fy_q, fz_q] = li3d_anisotropy(Gx_q, Gy_q, Gz_q, par.delta);
        Hxx=[]; Hxy=[]; Hxz=[]; Hyy=[]; Hyz=[]; Hzz=[]; hpp_q=[]; Gpp_q=[];
    end

    F_q = 0.25 * (p2 - 1.0).^2;
    h_int  = h_int  + sum(W3 .* h_q, 'all');
    G_int  = G_int  + sum(W3 .* G_q, 'all');
    E_grad = E_grad + sum(W3 .* A_q, 'all');
    E_well = E_well + inv_eps2 * sum(W3 .* F_q, 'all');

    cache{g} = struct('Phi_q', Phi_q, 'p2', p2, 'Gx_q', Gx_q, 'Gy_q', Gy_q, 'Gz_q', Gz_q, ...
        'hp_q', hp_q, 'Gp_q', Gp_q, 'fx_q', fx_q, 'fy_q', fy_q, 'fz_q', fz_q, ...
        'Hxx', Hxx, 'Hxy', Hxy, 'Hxz', Hxz, 'Hyy', Hyy, 'Hyz', Hyz, 'Hzz', Hzz, ...
        'hpp_q', hpp_q, 'Gpp_q', Gpp_q);
end

h_avg = h_int / sp.vol;
G_avg = G_int / sp.vol;
M_T = Hbar + par.K * h_avg;
eta = abs(Hbar) + par.K * G_avg;

E_therm = 0.5 * cT * (b' * (sp.Mc * b) + sp.vol * M_T^2);
E_I = E_grad + E_well + E_therm;
E_e = 0.5 * muA * (a' * (sp.Sc * a)) + 0.5 * inv_eps2 * (a' * (sp.Mc * a)) ...
    + 0.5 * cT * sp.vol * eta^2;
E_c = E_I + E_e;

load_Ec_b = zeros(sp.nbroken, 1);
g_h_b = zeros(sp.nbroken, 1);
g_G_b = zeros(sp.nbroken, 1);
hess_groups = cell(ng, 1);
react_sum = 0.0;

for g = 1:ng
    gr = sp.groups{g};
    ca = cache{g};
    V = gr.ref.V; G = gr.ref.G; W3 = gr.W3;

    r_c = inv_eps2 * (ca.Phi_q .* ca.p2) + cT * par.K * (M_T * ca.hp_q + eta * ca.Gp_q);
    fxc = ca.fx_q + muA * ca.Gx_q;
    fyc = ca.fy_q + muA * ca.Gy_q;
    fzc = ca.fz_q + muA * ca.Gz_q;

    lc = tensor3_apply(W3 .* r_c, V', V', V') ...
       + (1.0 / gr.Jx) * tensor3_apply(W3 .* fxc, G', V', V') ...
       + (1.0 / gr.Jy) * tensor3_apply(W3 .* fyc, V', G', V') ...
       + (1.0 / gr.Jz) * tensor3_apply(W3 .* fzc, V', V', G');
    load_Ec_b(gr.dofs) = reshape(lc, gr.np^3, gr.nc);

    lG = tensor3_apply(W3 .* ca.Gp_q, V', V', V');
    g_G_b(gr.dofs) = reshape(lG, gr.np^3, gr.nc);

    lh = tensor3_apply(W3 .* ca.hp_q, V', V', V');
    g_h_b(gr.dofs) = reshape(lh, gr.np^3, gr.nc);

    if need_hess
        c_react = inv_eps2 * (3.0 * ca.p2) + cT * par.K * (M_T * ca.hpp_q + eta * ca.Gpp_q);
        react_sum = react_sum + sum(W3 .* c_react, 'all');
        hess_groups{g} = struct( ...
            'wr',  W3 .* c_react, ...
            'wxx', W3 .* (ca.Hxx + muA), 'wxy', W3 .* ca.Hxy, 'wxz', W3 .* ca.Hxz, ...
            'wyy', W3 .* (ca.Hyy + muA), 'wyz', W3 .* ca.Hyz, 'wzz', W3 .* (ca.Hzz + muA));
    end
end

g_G = sp.J' * g_G_b;
g_h = sp.J' * g_h_b;
grad_Ec = sp.J' * load_Ec_b;
grad_Ee = muA * (sp.Sc * a) + inv_eps2 * (sp.Mc * a) + cT * par.K * eta * g_G;

out = struct('E_I', E_I, 'E_c', E_c, 'E_e', E_e, 'M_T', M_T, 'eta', eta, ...
    'h_int', h_int, 'H_total', sp.vol * Hbar, ...
    'grad_Ec', grad_Ec, 'grad_Ee', grad_Ee, 'g_h', g_h, 'g_G', g_G, 'muA', muA);

if need_hess
    out.apply_H_loc = @(v) apply_H_loc_3d(sp, hess_groups, v);
    out.c_react_avg = react_sum / sp.vol;
end
end

function y = apply_Bc_3d(sp, w_hp_groups, v)
vb = sp.J * v;
yb = zeros(sp.nbroken, 1);
for g = 1:numel(sp.groups)
    gr = sp.groups{g};
    V = gr.ref.V;
    V_loc = reshape(vb(gr.dofs), gr.np, gr.np, gr.np, gr.nc);
    Vq = tensor3_apply(V_loc, V, V, V);
    res = tensor3_apply(w_hp_groups{g} .* Vq, V', V', V');
    yb(gr.dofs) = reshape(res, gr.np^3, gr.nc);
end
y = sp.J' * yb;
end

function y = apply_H_loc_3d(sp, hess_groups, v)
vb = sp.J * v;
yb = zeros(sp.nbroken, 1);
for g = 1:numel(sp.groups)
    gr = sp.groups{g};
    hg = hess_groups{g};
    V = gr.ref.V; G = gr.ref.G;
    V_loc = reshape(vb(gr.dofs), gr.np, gr.np, gr.np, gr.nc);
    Vq  = tensor3_apply(V_loc, V, V, V);
    Vx  = (1.0 / gr.Jx) * tensor3_apply(V_loc, G, V, V);
    Vy  = (1.0 / gr.Jy) * tensor3_apply(V_loc, V, G, V);
    Vz  = (1.0 / gr.Jz) * tensor3_apply(V_loc, V, V, G);

    qx = hg.wxx .* Vx + hg.wxy .* Vy + hg.wxz .* Vz;
    qy = hg.wxy .* Vx + hg.wyy .* Vy + hg.wyz .* Vz;
    qz = hg.wxz .* Vx + hg.wyz .* Vy + hg.wzz .* Vz;

    res = tensor3_apply(hg.wr .* Vq, V', V', V') ...
        + (1.0 / gr.Jx) * tensor3_apply(qx, G', V', V') ...
        + (1.0 / gr.Jy) * tensor3_apply(qy, V', G', V') ...
        + (1.0 / gr.Jz) * tensor3_apply(qz, V', V', G');
    yb(gr.dofs) = reshape(res, gr.np^3, gr.nc);
end
y = sp.J' * yb;
end

function Y = tensor3_apply(X, Ax, Ay, Az)
% Apply (Az kron Ay kron Ax) to 4D array X of shape (nx, ny, nz, nc) via 3 BLAS calls
[nx, ny, nz, nc] = size(X);
mx = size(Ax, 1); my = size(Ay, 1); mz = size(Az, 1);
% 1. Along x
T1 = reshape(Ax * reshape(X, nx, ny * nz * nc), mx, ny, nz, nc);
% 2. Along y
T1p = permute(T1, [2, 1, 3, 4]);
T2p = reshape(Ay * reshape(T1p, ny, mx * nz * nc), my, mx, nz, nc);
T2  = permute(T2p, [2, 1, 3, 4]);
% 3. Along z
Y = reshape(pagemtimes(reshape(T2, mx * my, nz, nc), Az'), mx, my, mz, nc);
end
