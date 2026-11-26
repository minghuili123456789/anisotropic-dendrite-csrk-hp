function out = li2d_eval_operators(sp, a, b, Hbar, par, mode)
%LI2D_EVAL_OPERATORS Batched common-quadrature evaluation of energies, weak loads, Hessian, and coupling.
% mode: 'energy' (energies + gradients only), 'full' (+ local Hessian + rank-2), 'coupling' (B_c only).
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
muA = (1.0 + abs(par.sigma)) * max(0.0, (par.m^2 - 1.0) * abs(par.sigma) - 1.0);

phi_b = sp.J * a;
ng = numel(sp.groups);

% First pass: evaluate fields at Gauss points & compute global averages (h_avg, G_avg, E_grad, E_well)
if strcmp(mode, 'coupling')
    BI = cell(ng, 1); BJ = cell(ng, 1); BV = cell(ng, 1);
    for g = 1:ng
        gr = sp.groups{g};
        Phi_loc = reshape(phi_b(gr.dofs), gr.np, gr.np, gr.nc);
        Phi_q = pagemtimes(pagemtimes(gr.ref.V, Phi_loc), gr.ref.V');
        hp_q = (1.0 - Phi_q.^2).^2;
        W_hp = reshape(gr.W2 .* hp_q, gr.nq^2, 1, gr.nc);
        Phi2D = kron(gr.ref.V, gr.ref.V); % nq^2 x n2
        Be = pagemtimes(Phi2D', W_hp .* Phi2D); % n2 x n2 x nc
        n2 = gr.np^2;
        [ii, jj] = ndgrid(1:n2, 1:n2);
        gi = gr.dofs(ii(:), :);
        gj = gr.dofs(jj(:), :);
        BI{g} = gi(:); BJ{g} = gj(:); BV{g} = Be(:);
    end
    Bb = sparse(vertcat(BI{:}), vertcat(BJ{:}), vertcat(BV{:}), sp.nbroken, sp.nbroken);
    Bc = sp.J' * Bb * sp.J;
    out = 0.5 * (Bc + Bc');
    return;
end

need_hess = strcmp(mode, 'full');
cache = cell(ng, 1);
h_int = 0.0;
G_int = 0.0;
E_grad = 0.0;
E_well = 0.0;

for g = 1:ng
    gr = sp.groups{g};
    V = gr.ref.V; G = gr.ref.G; W2 = gr.W2;
    Phi_loc = reshape(phi_b(gr.dofs), gr.np, gr.np, gr.nc);
    Phi_q = pagemtimes(pagemtimes(V, Phi_loc), V');
    Gx_q  = (1.0 / gr.Jx) * pagemtimes(pagemtimes(G, Phi_loc), V');
    Gy_q  = (1.0 / gr.Jy) * pagemtimes(pagemtimes(V, Phi_loc), G');

    p2 = Phi_q.^2;
    p4 = p2.^2;
    h_q = Phi_q .* (1.0 + p2 .* (-2.0/3.0 + p2 / 5.0));
    hp_q = (1.0 - p2).^2;
    G_q = 0.5 + p2 + 0.2 * (p4 .* p2);
    Gp_q = 2.0 * Phi_q + 1.2 * (p4 .* Phi_q);

    if need_hess
        [A_q, fx_q, fy_q, hxx_q, hxy_q, hyy_q] = li2d_anisotropy(Gx_q, Gy_q, par.m, par.sigma, par.theta0);
        hpp_q = 4.0 * Phi_q .* (p2 - 1.0);
        Gpp_q = 2.0 + 6.0 * p4;
    else
        [A_q, fx_q, fy_q] = li2d_anisotropy(Gx_q, Gy_q, par.m, par.sigma, par.theta0);
        hxx_q = []; hxy_q = []; hyy_q = []; hpp_q = []; Gpp_q = [];
    end

    F_q = 0.25 * (p2 - 1.0).^2;
    h_int  = h_int  + sum(W2 .* h_q, 'all');
    G_int  = G_int  + sum(W2 .* G_q, 'all');
    E_grad = E_grad + sum(W2 .* A_q, 'all');
    E_well = E_well + inv_eps2 * sum(W2 .* F_q, 'all');

    cache{g} = struct('Phi_q', Phi_q, 'p2', p2, 'Gx_q', Gx_q, 'Gy_q', Gy_q, ...
        'hp_q', hp_q, 'Gp_q', Gp_q, 'fx_q', fx_q, 'fy_q', fy_q, ...
        'hxx_q', hxx_q, 'hxy_q', hxy_q, 'hyy_q', hyy_q, 'hpp_q', hpp_q, 'Gpp_q', Gpp_q);
end

h_avg = h_int / sp.vol;
G_avg = G_int / sp.vol;
M_T = Hbar + par.K * h_avg;
eta = abs(Hbar) + par.K * G_avg;

% Energies
E_therm = 0.5 * cT * (b' * (sp.Mc * b) + sp.vol * M_T^2);
E_I = E_grad + E_well + E_therm;
E_e = 0.5 * muA * (a' * (sp.Sc * a)) + 0.5 * inv_eps2 * (a' * (sp.Mc * a)) ...
    + 0.5 * cT * sp.vol * eta^2;
E_c = E_I + E_e;

% Second pass: assemble weak loads (and sparse local Hessian if needed)
load_Ec_b = zeros(sp.nbroken, 1);
load_Ee_b = zeros(sp.nbroken, 1);
g_h_b = zeros(sp.nbroken, 1);
g_G_b = zeros(sp.nbroken, 1);

if need_hess
    HI = cell(ng, 1); HJ = cell(ng, 1); HV = cell(ng, 1);
end

for g = 1:ng
    gr = sp.groups{g};
    ca = cache{g};
    V = gr.ref.V; G = gr.ref.G; W2 = gr.W2;

    % Stabilized reaction for E_c: F'(phi) + phi = phi^3
    r_c = inv_eps2 * (ca.Phi_q .* ca.p2) + cT * par.K * (M_T * ca.hp_q + eta * ca.Gp_q);
    fxc = ca.fx_q + muA * ca.Gx_q;
    fyc = ca.fy_q + muA * ca.Gy_q;

    lc = pagemtimes(pagemtimes(V', W2 .* r_c), V) ...
       + (1.0 / gr.Jx) * pagemtimes(pagemtimes(G', W2 .* fxc), V) ...
       + (1.0 / gr.Jy) * pagemtimes(pagemtimes(V', W2 .* fyc), G);
    load_Ec_b(gr.dofs) = reshape(lc, gr.np^2, gr.nc);

    lG = pagemtimes(pagemtimes(V', W2 .* ca.Gp_q), V);
    g_G_b(gr.dofs) = reshape(lG, gr.np^2, gr.nc);

    lh = pagemtimes(pagemtimes(V', W2 .* ca.hp_q), V);
    g_h_b(gr.dofs) = reshape(lh, gr.np^2, gr.nc);

    if need_hess
        n2 = gr.np^2;
        nq2 = gr.nq^2;
        Phi2D = kron(V, V);
        Dx2D  = (1.0 / gr.Jx) * kron(V, G);
        Dy2D  = (1.0 / gr.Jy) * kron(G, V);

        c_react = inv_eps2 * (3.0 * ca.p2) + cT * par.K * (M_T * ca.hpp_q + eta * ca.Gpp_q);
        w_r   = reshape(W2 .* c_react, nq2, 1, gr.nc);
        w_xx  = reshape(W2 .* (ca.hxx_q + muA), nq2, 1, gr.nc);
        w_xy  = reshape(W2 .* ca.hxy_q, nq2, 1, gr.nc);
        w_yy  = reshape(W2 .* (ca.hyy_q + muA), nq2, 1, gr.nc);

        He = pagemtimes(Phi2D', w_r .* Phi2D) ...
           + pagemtimes(Dx2D',  w_xx .* Dx2D + w_xy .* Dy2D) ...
           + pagemtimes(Dy2D',  w_xy .* Dx2D + w_yy .* Dy2D);

        [ii, jj] = ndgrid(1:n2, 1:n2);
        gi = gr.dofs(ii(:), :);
        gj = gr.dofs(jj(:), :);
        HI{g} = gi(:); HJ{g} = gj(:); HV{g} = He(:);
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
    Hb = sparse(vertcat(HI{:}), vertcat(HJ{:}), vertcat(HV{:}), sp.nbroken, sp.nbroken);
    H_loc = sp.J' * Hb * sp.J;
    out.H_loc = 0.5 * (H_loc + H_loc');
end
end
