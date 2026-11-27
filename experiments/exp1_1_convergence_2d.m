function res = exp1_1_convergence_2d(out_dir)
%EXP1_1_CONVERGENCE_2D Example 1: Complete 2D temporal and spatial (h- and p-) accuracy verification.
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
repo_root = fileparts(fileparts(mfilename('fullpath'))); run(fullfile(repo_root, 'setup_paths.m'));
if nargin < 1 || isempty(out_dir), out_dir = fullfile(repo_root, 'results', 'exp1_convergence'); end
if ~exist(out_dir, 'dir'), mkdir(out_dir); end

tab = csrk_tableau();
fprintf('=== Example 1: 2D Spatial & Temporal Accuracy Verification ===\n');

%% Part A: Temporal 2nd-order convergence on a nonmatching 2:1-balanced mixed-degree hp quadtree
cells_hp = [1, 0, 0, 3;
            1, 1, 0, 4;
            1, 0, 1, 3;
            2, 2, 2, 2;
            2, 3, 2, 3;
            2, 2, 3, 3;
            2, 3, 3, 2];
sp_hp = quadtree_build_space(cells_hp, [-1, 1, -1, 1], 0, true);
fprintf('[Part A] Mixed hp quadtree: nc=%d, nbroken=%d, nconf=%d, max_jump=%.2e\n', ...
    sp_hp.nc, sp_hp.nbroken, sp_hp.nconf, sp_hp.max_jump);

phi_init = @(x,y) 0.12 - 0.38*x - 0.27*y + 0.06*x.*y;
T_init   = @(x,y) -0.08 + 0.03*x - 0.02*y;

Tf = 0.008;
dts = [0.004, 0.002, 0.001, 0.0005, 0.00025];
dt_ref = 0.00003125; % 256 steps reference (8x finer than smallest dt)

time_results = struct();
for m_val = [4, 6]
    par = struct('rho', 1000.0, 'eps', 0.015, 'sigma', 0.02, 'm', m_val, 'theta0', 0.0, ...
                 'lam', 400.0, 'D', 0.0025, 'K', 0.9);
    [a0, b0, Hbar] = project_analytic_2d(sp_hp, phi_init, T_init, par);

    % Compute fine reference trajectory
    nref = round(Tf / dt_ref);
    ar = a0; br = b0; cache_r = struct();
    for s = 1:nref
        [ar, br, ~, cache_r] = li2d_csrk_step(sp_hp, ar, br, Hbar, dt_ref, par, tab, cache_r);
    end
    ev_r = li2d_eval_operators(sp_hp, ar, br, Hbar, par, 'energy');
    Tr = br + ev_r.M_T * sp_hp.one_c;

    nt = numel(dts);
    err_phi = zeros(nt, 1); err_T = zeros(nt, 1); err_H = zeros(nt, 1);
    ord_phi = nan(nt, 1);   ord_T = nan(nt, 1);   ord_H = nan(nt, 1);
    max_H_err = zeros(nt, 1); max_dE = zeros(nt, 1); max_res = zeros(nt, 1);
    E_hist_finest = [];

    for j = 1:nt
        dt = dts(j);
        nsteps = round(Tf / dt);
        a = a0; b = b0; cache = struct();
        mH = 0; mdE = -inf; mR = 0;
        if j == nt, E_hist_finest = zeros(nsteps + 1, 1); end
        ev_init = li2d_eval_operators(sp_hp, a, b, Hbar, par, 'energy');
        if j == nt, E_hist_finest(1) = ev_init.E_I; end
        for s = 1:nsteps
            [a, b, info, cache] = li2d_csrk_step(sp_hp, a, b, Hbar, dt, par, tab, cache);
            mH  = max(mH, info.H_err);
            mdE = max(mdE, info.dE);
            mR  = max(mR, info.max_stage_res);
            if j == nt, E_hist_finest(s+1) = info.E1; end
        end
        ev_j = li2d_eval_operators(sp_hp, a, b, Hbar, par, 'energy');
        Tj = b + ev_j.M_T * sp_hp.one_c;

        da = a - ar; dT = Tj - Tr;
        err_phi(j) = sqrt(da' * (sp_hp.Mc * da));
        err_T(j)   = sqrt(dT' * (sp_hp.Mc * dT));
        err_H(j)   = compute_enthalpy_l2_diff(sp_hp, a, Tj, ar, Tr, par.K);
        max_H_err(j) = mH; max_dE(j) = mdE; max_res(j) = mR;
        if j > 1
            ord_phi(j) = log2(err_phi(j-1) / err_phi(j));
            ord_T(j)   = log2(err_T(j-1)   / err_T(j));
            ord_H(j)   = log2(err_H(j-1)   / err_H(j));
        end
    end

    fprintf('\n[Part A] Temporal convergence (m=%d, Tf=%.4f):\n', m_val, Tf);
    for j = 1:nt
        fprintf('  dt=%.5f | phi=%.4e (%.3f) | T=%.4e (%.3f) | H=%.4e (%.3f) | max_dE=%.2e | H_err=%.2e\n', ...
            dts(j), err_phi(j), ord_phi(j), err_T(j), ord_T(j), err_H(j), ord_H(j), max_dE(j), max_H_err(j));
    end
    fld = sprintf('m%d', m_val);
    time_results.(fld) = struct('m', m_val, 'dts', dts, 'err_phi', err_phi, 'err_T', err_T, 'err_H', err_H, ...
        'ord_phi', ord_phi, 'ord_T', ord_T, 'ord_H', ord_H, ...
        'max_H_err', max_H_err, 'max_dE', max_dE, 'max_res', max_res, 'E_hist', E_hist_finest);
end

%% Part B: Spatial h-refinement and p-refinement accuracy (manufactured smooth Neumann solution)
% phi*(x,y) = 0.72 + 0.08*sin(pi*x/2) + 0.06*sin(pi*y/2)
%   => phi* in [0.58, 0.86] so F''(phi*) = 3*phi*^2 - 1 > 0 (strictly elliptic!),
%      |grad phi*| > 0 everywhere in (-1,1)^2, and d_n phi* = 0 on boundary!
% T*(x,y) = 0.12*sin(pi*x/2).*sin(3*pi*y/2) + 0.08*sin(3*pi*x/2).*sin(pi*y/2)
%   => exact d_n T* = 0 on boundary, exact zero mean on [-1,1]^2, balanced even/odd cell modes!
par_s = struct('rho', 1.0, 'eps', 0.25, 'sigma', 0.03, 'm', 4, 'theta0', 0.0, ...
               'lam', 2.0, 'D', 0.5, 'K', 0.8);
cT_s = par_s.lam / (par_s.eps * par_s.K);

phi_ex  = @(x,y) 0.72 + 0.08*sin(0.5*pi*x) + 0.06*sin(0.5*pi*y);
phix_ex = @(x,y) 0.04*pi*cos(0.5*pi*x);
phiy_ex = @(x,y) 0.03*pi*cos(0.5*pi*y);
T_ex    = @(x,y) 0.12*sin(0.5*pi*x).*sin(1.5*pi*y) + 0.08*sin(1.5*pi*x).*sin(0.5*pi*y);
Tx_ex   = @(x,y) 0.06*pi*cos(0.5*pi*x).*sin(1.5*pi*y) + 0.12*pi*cos(1.5*pi*x).*sin(0.5*pi*y);
Ty_ex   = @(x,y) 0.18*pi*sin(0.5*pi*x).*cos(1.5*pi*y) + 0.04*pi*sin(1.5*pi*x).*cos(0.5*pi*y);

% Stationary coupled system:
%   -div(grad_g A(grad phi)) + eps^-2 F'(phi) + cT*K*h'(phi)*T = f_phi
%   -D*Delta T = f_T   (with zero mean)
% Weak form of f_phi integrated by parts using exact flux and reaction at high Gauss order:
%   (f_phi, v) = (grad_g A(grad phi*), grad v) + (eps^-2 F'(phi*) + cT*K*h'(phi*)*T*, v)
%   (f_T, z)   = D*(grad T*, grad z)

% B1: Spectral p-refinement on 2x2 mesh (p = 2..8)
ps = 2:8;
p_err_phi = zeros(numel(ps), 1);
p_err_T   = zeros(numel(ps), 1);
p_ndof    = zeros(numel(ps), 1);
fprintf('\n[Part B1] Spatial p-refinement (2x2 elements, p = 2..8):\n');
for idx = 1:numel(ps)
    p = ps(idx);
    cells_u = [1, 0, 0, p; 1, 1, 0, p; 1, 0, 1, p; 1, 1, 1, p];
    sp_u = quadtree_build_space(cells_u, [-1, 1, -1, 1], 4, false);
    [e_phi, e_T] = solve_mms_stationary_2d(sp_u, par_s, cT_s, phi_ex, phix_ex, phiy_ex, T_ex, Tx_ex, Ty_ex);
    p_err_phi(idx) = e_phi;
    p_err_T(idx)   = e_T;
    p_ndof(idx)    = sp_u.nconf;
    fprintf('  p=%d (N=%4d) | ||phi_h - phi*||_L2 = %.4e | ||T_h - T*||_L2 = %.4e\n', ...
        p, sp_u.nconf, e_phi, e_T);
end

% B2: Spatial h-refinement for Q2 and Q3 (levels 1, 2, 3, 4 => 2^2, 4^2, 8^2, 16^2 cells)
h_results = struct();
for p_val = [2, 3]
    levs = [1, 2, 3, 4];
    nl = numel(levs);
    hs = 2.0 ./ (2.^levs);
    he_phi = zeros(nl, 1); he_T = zeros(nl, 1);
    ho_phi = nan(nl, 1);   ho_T = nan(nl, 1);
    h_ndof = zeros(nl, 1);
    fprintf('\n[Part B2] Spatial h-refinement (Q_%d):\n', p_val);
    for idx = 1:nl
        lv = levs(idx);
        n1 = 2^lv;
        [ix, iy] = ndgrid(0:n1-1, 0:n1-1);
        cells_u = [repmat(lv, n1^2, 1), ix(:), iy(:), repmat(p_val, n1^2, 1)];
        sp_u = quadtree_build_space(cells_u, [-1, 1, -1, 1], 4, false);
        [e_phi, e_T] = solve_mms_stationary_2d(sp_u, par_s, cT_s, phi_ex, phix_ex, phiy_ex, T_ex, Tx_ex, Ty_ex);
        he_phi(idx) = e_phi; he_T(idx) = e_T; h_ndof(idx) = sp_u.nconf;
        if idx > 1
            ho_phi(idx) = log2(he_phi(idx-1) / he_phi(idx));
            ho_T(idx)   = log2(he_T(idx-1)   / he_T(idx));
        end
        fprintf('  lev=%d (h=%.4f, N=%5d) | phi=%.4e (%.3f) | T=%.4e (%.3f)\n', ...
            lv, hs(idx), sp_u.nconf, he_phi(idx), ho_phi(idx), he_T(idx), ho_T(idx));
    end
    h_results.(sprintf('Q%d', p_val)) = struct('p', p_val, 'levs', levs, 'hs', hs, 'ndof', h_ndof, ...
        'err_phi', he_phi, 'err_T', he_T, 'ord_phi', ho_phi, 'ord_T', ho_T);
end

res = struct('time', time_results, ...
    'p_ref', struct('ps', ps, 'ndof', p_ndof, 'err_phi', p_err_phi, 'err_T', p_err_T), ...
    'h_ref', h_results);
save(fullfile(out_dir, 'exp1_accuracy_2d.mat'), 'res');
fid = fopen(fullfile(out_dir, 'exp1_accuracy_2d.json'), 'w');
fprintf(fid, '%s\n', jsonencode(res));
fclose(fid);
fprintf('\nSaved Example 1 results to %s\n', out_dir);
end

function [e_phi, e_T] = solve_mms_stationary_2d(sp, par, cT, phi_ex, phix_ex, phiy_ex, T_ex, Tx_ex, Ty_ex)
% Solve stationary coupled MMS system using Newton's method
rhs_phi_b = zeros(sp.nbroken, 1);
rhs_T_b   = zeros(sp.nbroken, 1);
inv_eps2 = 1.0 / par.eps^2;

% High-order quadrature for exact MMS source assembly & error evaluation (nq_hi = 24)
i = (1:23)'; beta = i ./ sqrt(4*i.^2 - 1);
[Vev, Dev] = eig(diag(beta, 1) + diag(beta, -1));
[xhi, idx] = sort(diag(Dev)); whi = 2 * (Vev(1, idx)').^2;

for g = 1:numel(sp.groups)
    gr = sp.groups{g};
    Vhi = bary_mat_m(gr.ref.xi, xhi);
    Ghi = Vhi * gr.ref.D;
    W2hi = (gr.Jx * gr.Jy) * (whi * whi');
    for k = 1:gr.nc
        x = gr.xc0(k) + gr.Jx * (xhi + 1.0);
        y = gr.yc0(k) + gr.Jy * (xhi + 1.0);
        [XX, YY] = ndgrid(x, y);
        pe = phi_ex(XX, YY); gx = phix_ex(XX, YY); gy = phiy_ex(XX, YY);
        Te = T_ex(XX, YY);   tx = Tx_ex(XX, YY);   ty = Ty_ex(XX, YY);
        [~, fx, fy] = li2d_anisotropy(gx, gy, par.m, par.sigma, par.theta0);
        r_p = inv_eps2 * pe .* (pe.^2 - 1.0) + cT * par.K * ((1.0 - pe.^2).^2) .* Te;
        lp = Vhi' * (W2hi .* r_p) * Vhi ...
           + (1.0/gr.Jx) * Ghi' * (W2hi .* fx) * Vhi ...
           + (1.0/gr.Jy) * Vhi' * (W2hi .* fy) * Ghi;
        lT = par.D * ((1.0/gr.Jx) * Ghi' * (W2hi .* tx) * Vhi ...
                    + (1.0/gr.Jy) * Vhi' * (W2hi .* ty) * Ghi);
        rhs_phi_b(gr.dofs(:, k)) = lp(:);
        rhs_T_b(gr.dofs(:, k))   = lT(:);
    end
end
f_phi = sp.J' * rhs_phi_b;
f_T   = sp.J' * rhs_T_b;
f_T   = f_T - ((sp.one_c' * f_T) / sp.vol) * sp.m_vec;

% Solve linear thermal Neumann problem D * S_c * T_h = f_T with zero mean (pin + project)
A_T = par.D * sp.Sc;
A_T(1, :) = 0; A_T(:, 1) = 0; A_T(1, 1) = 1.0;
rhs_T_pin = f_T; rhs_T_pin(1) = 0;
T_h = A_T \ rhs_T_pin;
T_h = T_h - ((sp.m_vec' * T_h) / sp.vol) * sp.one_c;

% Solve nonlinear stationary phase equation:
%   (grad_g A(grad phi_h), grad v) + (eps^-2 F'(phi_h) + cT*K*h'(phi_h)*T_h, v) = f_phi
% Initial guess: L2 projection of phi_ex
a = project_single_2d(sp, phi_ex);
T_b = sp.J * T_h;

for it = 1:25
    phi_b = sp.J * a;
    res_b = zeros(sp.nbroken, 1);
    ng = numel(sp.groups);
    HI = cell(ng, 1); HJ = cell(ng, 1); HV = cell(ng, 1);
    for g = 1:ng
        gr = sp.groups{g};
        V = gr.ref.V; G = gr.ref.G; W2 = gr.W2;
        Phi_loc = reshape(phi_b(gr.dofs), gr.np, gr.np, gr.nc);
        T_loc   = reshape(T_b(gr.dofs),   gr.np, gr.np, gr.nc);
        Phi_q = pagemtimes(pagemtimes(V, Phi_loc), V');
        T_q   = pagemtimes(pagemtimes(V, T_loc),   V');
        Gx_q  = (1.0/gr.Jx) * pagemtimes(pagemtimes(G, Phi_loc), V');
        Gy_q  = (1.0/gr.Jy) * pagemtimes(pagemtimes(V, Phi_loc), G');
        [~, fx, fy, hxx, hxy, hyy] = li2d_anisotropy(Gx_q, Gy_q, par.m, par.sigma, par.theta0);
        p2 = Phi_q.^2;
        r_q = inv_eps2 * Phi_q .* (p2 - 1.0) + cT * par.K * ((1.0 - p2).^2) .* T_q;
        dr_q = inv_eps2 * (3.0*p2 - 1.0) + cT * par.K * (4.0*Phi_q.*(p2 - 1.0)) .* T_q;

        lc = pagemtimes(pagemtimes(V', W2 .* r_q), V) ...
           + (1.0/gr.Jx) * pagemtimes(pagemtimes(G', W2 .* fx), V) ...
           + (1.0/gr.Jy) * pagemtimes(pagemtimes(V', W2 .* fy), G);
        res_b(gr.dofs) = reshape(lc, gr.np^2, gr.nc);

        Phi2D = kron(V, V);
        Dx2D  = (1.0/gr.Jx) * kron(V, G);
        Dy2D  = (1.0/gr.Jy) * kron(G, V);
        nq2 = gr.nq^2; n2 = gr.np^2;
        He = pagemtimes(Phi2D', reshape(W2 .* dr_q, nq2, 1, gr.nc) .* Phi2D) ...
           + pagemtimes(Dx2D',  reshape(W2 .* hxx, nq2, 1, gr.nc) .* Dx2D + reshape(W2 .* hxy, nq2, 1, gr.nc) .* Dy2D) ...
           + pagemtimes(Dy2D',  reshape(W2 .* hxy, nq2, 1, gr.nc) .* Dx2D + reshape(W2 .* hyy, nq2, 1, gr.nc) .* Dy2D);
        [ii, jj] = ndgrid(1:n2, 1:n2);
        gi = gr.dofs(ii(:), :); gj = gr.dofs(jj(:), :);
        HI{g} = gi(:); HJ{g} = gj(:); HV{g} = He(:);
    end
    R = sp.J' * res_b - f_phi;
    if norm(R, inf) < 1e-13
        break;
    end
    H = sp.J' * sparse(vertcat(HI{:}), vertcat(HJ{:}), vertcat(HV{:}), sp.nbroken, sp.nbroken) * sp.J;
    a = a - (H \ R);
end

% Evaluate exact L2 errors at 24x24 Gauss points per cell
phi_b = sp.J * a;
e2_p = 0.0; e2_T = 0.0;
for g = 1:numel(sp.groups)
    gr = sp.groups{g};
    Vhi = bary_mat_m(gr.ref.xi, xhi);
    W2hi = (gr.Jx * gr.Jy) * (whi * whi');
    for k = 1:gr.nc
        x = gr.xc0(k) + gr.Jx * (xhi + 1.0);
        y = gr.yc0(k) + gr.Jy * (xhi + 1.0);
        [XX, YY] = ndgrid(x, y);
        Phi_loc = reshape(phi_b(gr.dofs(:, k)), gr.np, gr.np);
        T_loc   = reshape(T_b(gr.dofs(:, k)),   gr.np, gr.np);
        dp = Vhi * Phi_loc * Vhi' - phi_ex(XX, YY);
        dT = Vhi * T_loc   * Vhi' - T_ex(XX, YY);
        e2_p = e2_p + sum(W2hi .* (dp.^2), 'all');
        e2_T = e2_T + sum(W2hi .* (dT.^2), 'all');
    end
end
e_phi = sqrt(e2_p);
e_T   = sqrt(e2_T);
end

function a = project_single_2d(sp, fn)
rhs_b = zeros(sp.nbroken, 1);
for g = 1:numel(sp.groups)
    gr = sp.groups{g};
    V = gr.ref.V; W2 = gr.W2; xq = gr.ref.xq;
    for k = 1:gr.nc
        x = gr.xc0(k) + gr.Jx * (xq + 1.0);
        y = gr.yc0(k) + gr.Jy * (xq + 1.0);
        [XX, YY] = ndgrid(x, y);
        lp = V' * (W2 .* fn(XX, YY)) * V;
        rhs_b(gr.dofs(:, k)) = lp(:);
    end
end
a = sp.Mc_chol \ (sp.J' * rhs_b);
end

function [a, b, Hbar] = project_analytic_2d(sp, phi_fn, T_fn, par)
a   = project_single_2d(sp, phi_fn);
T_c = project_single_2d(sp, T_fn);
T_mean = (sp.m_vec' * T_c) / sp.vol;
b = T_c - T_mean * sp.one_c;
ev = li2d_eval_operators(sp, a, b, 0.0, par, 'energy');
Hbar = T_mean - par.K * (ev.h_int / sp.vol);
end

function eH = compute_enthalpy_l2_diff(sp, a1, T1, a2, T2, K)
% Exact L2 norm of H1 - H2 using >= 5*p + 1 Gauss-Legendre points per direction
% (integrating degree <= 10*p polynomials (H1 - H2)^2 exactly).
p1_b = sp.J * a1; T1_b = sp.J * T1;
p2_b = sp.J * a2; T2_b = sp.J * T2;
e2 = 0.0;
for g = 1:numel(sp.groups)
    gr = sp.groups{g};
    p = gr.p;
    ref_hi = gll_gauss_tables(p, 5 * p + 1);
    V = ref_hi.V;
    W2 = (gr.Jx * gr.Jy) * (ref_hi.wq * ref_hi.wq');
    P1 = pagemtimes(pagemtimes(V, reshape(p1_b(gr.dofs), gr.np, gr.np, gr.nc)), V');
    P2 = pagemtimes(pagemtimes(V, reshape(p2_b(gr.dofs), gr.np, gr.np, gr.nc)), V');
    U1 = pagemtimes(pagemtimes(V, reshape(T1_b(gr.dofs), gr.np, gr.np, gr.nc)), V');
    U2 = pagemtimes(pagemtimes(V, reshape(T2_b(gr.dofs), gr.np, gr.np, gr.nc)), V');
    H1 = U1 - K * P1 .* (1 + P1.^2 .* (-2/3 + P1.^2 / 5));
    H2 = U2 - K * P2 .* (1 + P2.^2 .* (-2/3 + P2.^2 / 5));
    e2 = e2 + sum(W2 .* ((H1 - H2).^2), 'all');
end
eH = sqrt(e2);
end

function M = bary_mat_m(x_src, x_dst)
ns = numel(x_src); nd = numel(x_dst);
bw = ones(1, ns);
for i = 1:ns
    bw(i) = 1.0 / prod(x_src(i) - x_src([1:i-1, i+1:ns]));
end
M = zeros(nd, ns);
for i = 1:nd
    d = x_dst(i) - x_src';
    [md, idx] = min(abs(d));
    if md < 1e-14, M(i, idx) = 1.0;
    else, t = bw ./ d; M(i, :) = t / sum(t);
    end
end
end
