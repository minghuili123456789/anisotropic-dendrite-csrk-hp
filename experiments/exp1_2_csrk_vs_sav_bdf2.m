function out = exp1_2_csrk_vs_sav_bdf2(replot_only)
%EXP1_2_CSRK_VS_SAV_BDF2 Direct same-mesh temporal comparison between:
%  (1) Proposed 2nd-order 5-stage CSRK (original-energy dissipative, exact enthalpy, parameter-free)
%  (2) Unconditionally modified-energy-stable SAV-BDF2 with S1=S2=0 (unstabilized),
%      S1=S2=2 (moderate stabilization), and S1=S2=4 (strong stabilization).
%
% Fixed 2:1-balanced hp quadtree on [0,1]^2 covering the full growth zone over t in [0, 1.6],
% isolating pure temporal accuracy, original-energy monotonicity, physical enthalpy conservation,
% and cost-structure trade-offs without spatial adaptation confounding.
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
if nargin < 1, replot_only = false; end
out_dir = fullfile(repo_root, 'results');
fig_dir = fullfile(repo_root, 'figures', 'output');
if ~exist(out_dir, 'dir'), mkdir(out_dir); end
if ~exist(fig_dir, 'dir'), mkdir(fig_dir); end
if replot_only
    S = load(fullfile(out_dir, 'csrk_vs_sav_2d.mat'));
    out = S.out;
    plot_csrk_vs_sav_fig(S.out, S.ref, S.csrk_res, S.sav0_res, S.sav2_res, S.sav4_res, fullfile(fig_dir, 'fig_csrk_vs_sav.pdf'));
    fprintf('Replotted fig_csrk_vs_sav.pdf from saved mat.\n');
    return;
end

par = struct('rho', 1000.0, 'eps', 0.015, 'sigma', 0.10, 'm', 4, 'theta0', 0.0, ...
    'lam', 400.0, 'D', 2.5e-3, 'K', 1.0);
cT = par.lam / (par.eps * par.K);
dom = [0, 1, 0, 1];
R0 = 0.04; w0 = par.eps; T0_val = -0.60;
seed_phi = @(x,y) tanh((R0 - sqrt(x.^2 + y.^2)) / (sqrt(2.0) * w0));
seed_T   = @(x,y) T0_val * 0.5 * (1.0 - seed_phi(x, y));

sp = build_fixed_zone_mesh(dom, 2, 5, 0.24, 1, 2, 3, 2);
[a0, b0, Hbar] = project_analytic_loc(sp, seed_phi, seed_T, par);
ev0 = li2d_eval_operators(sp, a0, b0, Hbar, par, 'energy');
T0_c = b0 + ev0.M_T * sp.one_c;
fprintf('Fixed mesh: nc=%d, nconf=%d, max_jump=%.2e, E0=%.6f\n', ...
    sp.nc, sp.nconf, sp.max_jump, ev0.E_I);

T_end = 1.6;
dts = [0.005, 0.01, 0.025, 0.05, 0.10, 0.20, 0.40];
dt_ref = 0.001; % 1600 steps (5x finer than smallest tested dt)
tab = csrk_tableau();

fprintf('Running temporal reference (CSRK dt=%.4f, %d steps)...\n', dt_ref, round(T_end/dt_ref));
ref = run_csrk_fixed(sp, a0, b0, Hbar, dt_ref, round(T_end/dt_ref), par, tab, 1e-12);
fprintf('  Ref done in %.2f s: E_end=%.6f, r_tip=%.5f\n', ref.wall_s, ref.E_end, ref.r_tip);

csrk_res = cell(numel(dts), 1);
sav0_res = cell(numel(dts), 1);
sav2_res = cell(numel(dts), 1);
sav4_res = cell(numel(dts), 1);

for i = 1:numel(dts)
    dt = dts(i); nsteps = round(T_end / dt);
    r = run_csrk_fixed(sp, a0, b0, Hbar, dt, nsteps, par, tab, 1e-10);
    r = add_errors(r, ref, sp); csrk_res{i} = r;
    fprintf('  [CSRK  dt=%.3f] wall=%6.2fs | phi=%.3e T=%.3e | max_dE=%+.3e (inc=%d) | H=%.2e\n', ...
        dt, r.wall_s, r.err_phi_l2, r.err_T_l2, r.max_step_dE, r.n_orig_E_inc, r.max_H_err);

    r0 = run_sav_bdf2_fixed(sp, a0, T0_c, Hbar, dt, nsteps, par, cT, 0.0, 0.0, 25000.0);
    r0 = add_errors(r0, ref, sp); sav0_res{i} = r0;
    fprintf('  [SAV-0 dt=%.3f] wall=%6.2fs | phi=%.3e T=%.3e | max_dE=%+.3e (inc=%d) | H=%.2e\n', ...
        dt, r0.wall_s, r0.err_phi_l2, r0.err_T_l2, r0.max_step_dE, r0.n_orig_E_inc, r0.max_H_err);

    r2 = run_sav_bdf2_fixed(sp, a0, T0_c, Hbar, dt, nsteps, par, cT, 2.0, 2.0, 25000.0);
    r2 = add_errors(r2, ref, sp); sav2_res{i} = r2;
    fprintf('  [SAV-2 dt=%.3f] wall=%6.2fs | phi=%.3e T=%.3e | max_dE=%+.3e (inc=%d) | H=%.2e\n', ...
        dt, r2.wall_s, r2.err_phi_l2, r2.err_T_l2, r2.max_step_dE, r2.n_orig_E_inc, r2.max_H_err);

    r4 = run_sav_bdf2_fixed(sp, a0, T0_c, Hbar, dt, nsteps, par, cT, 4.0, 4.0, 25000.0);
    r4 = add_errors(r4, ref, sp); sav4_res{i} = r4;
    fprintf('  [SAV-4 dt=%.3f] wall=%6.2fs | phi=%.3e T=%.3e | max_dE=%+.3e (inc=%d) | H=%.2e\n', ...
        dt, r4.wall_s, r4.err_phi_l2, r4.err_T_l2, r4.max_step_dE, r4.n_orig_E_inc, r4.max_H_err);
end

out = struct('T_end', T_end, 'dts', dts, 'dt_ref', dt_ref, ...
    'nc', sp.nc, 'nconf', sp.nconf, 'E0', ev0.E_I, 'ref_E_end', ref.E_end, 'ref_rtip', ref.r_tip, ...
    'csrk',   {cellfun(@strip_fields, csrk_res, 'UniformOutput', false)}, ...
    'sav_S0', {cellfun(@strip_fields, sav0_res, 'UniformOutput', false)}, ...
    'sav_S2', {cellfun(@strip_fields, sav2_res, 'UniformOutput', false)}, ...
    'sav_S4', {cellfun(@strip_fields, sav4_res, 'UniformOutput', false)});

save(fullfile(out_dir, 'csrk_vs_sav_2d.mat'), 'out', 'ref', 'csrk_res', 'sav0_res', 'sav2_res', 'sav4_res', '-v7.3');
fid = fopen(fullfile(out_dir, 'csrk_vs_sav_2d.json'), 'w');
fwrite(fid, jsonencode(out, 'PrettyPrint', true), 'char');
fclose(fid);

plot_csrk_vs_sav_fig(out, ref, csrk_res, sav0_res, sav2_res, sav4_res, fullfile(fig_dir, 'fig_csrk_vs_sav.pdf'));
fprintf('Saved CSRK vs SAV results and figure to %s\n', fig_dir);
end

function r = strip_fields(s)
r = rmfield(s, {'a_end', 'T_end_vec'});
end

function r = add_errors(r, ref, sp)
da = r.a_end - ref.a_end;
dT = r.T_end_vec - ref.T_end_vec;
r.err_phi_l2 = sqrt(max(0.0, da' * (sp.Mc * da)));
r.err_T_l2   = sqrt(max(0.0, dT' * (sp.Mc * dT)));
r.err_E_rel  = abs(r.E_end - ref.E_end) / abs(ref.E_end);
r.err_rtip   = abs(r.r_tip - ref.r_tip);
end

function res = run_csrk_fixed(sp, a0, b0, Hbar, dt, nsteps, par, tab, tol)
a = a0; b = b0;
cache = struct();
opts = struct('tol', tol, 'max_newton', 25, 'pcg_tol', 1e-11, 'pcg_maxit', 80);
ev = li2d_eval_operators(sp, a, b, Hbar, par, 'energy');
E_hist = zeros(nsteps+1, 1); E_hist(1) = ev.E_I;
t_hist = (0:nsteps)' * dt;
max_H_err = 0.0; max_step_dE = -inf; n_inc = 0; total_newt = 0;

t0 = tic;
for s = 1:nsteps
    [a, b, info, cache] = li2d_csrk_step(sp, a, b, Hbar, dt, par, tab, cache, opts);
    E_hist(s+1) = info.E1;
    max_H_err = max(max_H_err, info.H_err);
    max_step_dE = max(max_step_dE, info.dE);
    if info.dE > 1e-11, n_inc = n_inc + 1; end
    total_newt = total_newt + info.pred_it + sum(info.stage_its);
end
wall_s = toc(t0);
ev_end = li2d_eval_operators(sp, a, b, Hbar, par, 'energy');
T_end_vec = b + ev_end.M_T * sp.one_c;
r_tip = measure_tip_ray(sp, sp.J * a, 0.0);

res = struct('method', 'CSRK', 'dt', dt, 'nsteps', nsteps, 'wall_s', wall_s, ...
    'E_end', ev_end.E_I, 'E_hist', E_hist, 't_hist', t_hist, ...
    'max_step_dE', max_step_dE, 'n_orig_E_inc', n_inc, 'max_H_err', max_H_err, ...
    'avg_newton_per_step', total_newt / nsteps, 'r_tip', r_tip, ...
    'a_end', a, 'T_end_vec', T_end_vec);
end

function res = run_sav_bdf2_fixed(sp, a0, T0_c, Hbar, dt, nsteps, par, cT, S1, S2, C0)
inv_eps2 = 1.0 / (par.eps^2);
Mc = sp.Mc; Sc = sp.Sc;
N = sp.nconf;

a_prev = a0; T_prev = T0_c;
[E1_0, ~, ev0] = eval_E1_sav(sp, a0, T0_c, Hbar, par, S1, S2);
r_prev = sqrt(E1_0 + C0);

E_orig_hist = zeros(nsteps+1, 1); E_orig_hist(1) = ev0.E_I_true;
E_mod_hist  = zeros(nsteps+1, 1);
E_mod_hist(1) = 0.5*S1*(a0'*(Sc*a0)) + 0.5*S2*inv_eps2*(a0'*(Mc*a0)) + 0.5*cT*(T0_c'*(Mc*T0_c)) + r_prev^2 - C0;
t_hist = (0:nsteps)' * dt;

max_H_err = 0.0; max_step_dE = -inf; n_inc = 0;
H0_total = sp.vol * Hbar;
failed = false;

t0 = tic;
Aphi_1 = (par.rho / dt) * Mc + S1 * Sc + (S2 * inv_eps2) * Mc;
AT_1   = (1.0 / dt) * Mc + par.D * Sc;
Aphi_2 = (1.5 * par.rho / dt) * Mc + S1 * Sc + (S2 * inv_eps2) * Mc;
AT_2   = (1.5 / dt) * Mc + par.D * Sc;

a_cur = a_prev; T_cur = T_prev; r_cur = r_prev;

for s = 1:nsteps
    if s == 1
        alpha = 1.0;
        a_bar = a_cur; T_bar = T_cur; r_bar = r_cur;
        a_star = a_cur;
        Aphi = Aphi_1; AT = AT_1;
    else
        alpha = 1.5;
        a_bar = 2.0 * a_cur - 0.5 * a_prev;
        T_bar = 2.0 * T_cur - 0.5 * T_prev;
        r_bar = 2.0 * r_cur - 0.5 * r_prev;
        a_star = 2.0 * a_cur - a_prev;
        Aphi = Aphi_2; AT = AT_2;
    end

    [E1_st, g1_st, ~] = eval_E1_sav(sp, a_star, T_cur, Hbar, par, S1, S2);
    if ~isfinite(E1_st) || E1_st + C0 <= 1e-12
        failed = true;
        E_orig_hist(s+1:end) = NaN;
        E_mod_hist(s+1:end) = NaN;
        break;
    end
    b_sav = g1_st / sqrt(E1_st + C0);
    Bc = li2d_eval_operators(sp, a_star, zeros(N,1), Hbar, par, 'coupling');

    rhs_phi = (par.rho / dt) * (Mc * a_bar) - ((r_bar / alpha) - 0.5 * (b_sav' * (a_bar / alpha))) * b_sav;
    rhs_T   = (1.0 / dt) * (Mc * T_bar) - (par.K / dt) * (Bc * a_bar);

    Z = [Aphi, (cT * par.K) * Bc; -(alpha * par.K / dt) * Bc, AT];
    RHS = [rhs_phi, b_sav; rhs_T, zeros(N, 1)];
    SOL = Z \ RHS;
    u1 = SOL(1:N, 1); u2 = SOL(1:N, 2);
    v1 = SOL(N+1:2*N, 1); v2 = SOL(N+1:2*N, 2);
    denom = 1.0 + 0.5 * (b_sav' * u2);
    coeff = 0.5 * (b_sav' * u1) / denom;
    a_next = u1 - coeff * u2;
    T_next = v1 - coeff * v2;
    r_next = (r_bar / alpha) + 0.5 * (b_sav' * (a_next - a_bar / alpha));

    [~, ~, ev_n] = eval_E1_sav(sp, a_next, T_next, Hbar, par, S1, S2);
    E_orig_hist(s+1) = ev_n.E_I_true;
    E_mod_hist(s+1)  = 0.5*S1*(a_next'*(Sc*a_next)) + 0.5*S2*inv_eps2*(a_next'*(Mc*a_next)) ...
                     + 0.5*cT*(T_next'*(Mc*T_next)) + r_next^2 - C0;
    dE_orig = E_orig_hist(s+1) - E_orig_hist(s);
    max_step_dE = max(max_step_dE, dE_orig);
    if dE_orig > 1e-11, n_inc = n_inc + 1; end

    H_now = sp.m_vec' * T_next - par.K * ev_n.h_int;
    max_H_err = max(max_H_err, abs(H_now - H0_total));

    a_prev = a_cur; T_prev = T_cur; r_prev = r_cur;
    a_cur = a_next; T_cur = T_next; r_cur = r_next;
end
wall_s = toc(t0);
if failed
    r_tip = NaN;
else
    r_tip = measure_tip_ray(sp, sp.J * a_cur, 0.0);
end

res = struct('method', sprintf('SAV-BDF2(S=%.0f)', S1), 'dt', dt, 'nsteps', nsteps, 'wall_s', wall_s, ...
    'S1', S1, 'S2', S2, 'C0', C0, 'failed', failed, ...
    'E_end', E_orig_hist(end), 'E_mod_end', E_mod_hist(end), ...
    'E_hist', E_orig_hist, 'E_mod_hist', E_mod_hist, 't_hist', t_hist, ...
    'max_step_dE', max_step_dE, 'n_orig_E_inc', n_inc, 'max_H_err', max_H_err, ...
    'r_tip', r_tip, 'a_end', a_cur, 'T_end_vec', T_cur);
end

function [E1, g1, ev] = eval_E1_sav(sp, a, T_c, Hbar, par, S1, S2)
cT = par.lam / (par.eps * par.K);
inv_eps2 = 1.0 / (par.eps^2);
ev = li2d_eval_operators(sp, a, zeros(sp.nconf, 1), Hbar, par, 'energy');
E_phase_raw = ev.E_I - 0.5 * cT * sp.vol * ev.M_T^2;
E_T_true = 0.5 * cT * (T_c' * (sp.Mc * T_c));
ev.E_I_true = E_phase_raw + E_T_true;

E1 = E_phase_raw - 0.5 * S1 * (a' * (sp.Sc * a)) - 0.5 * S2 * inv_eps2 * (a' * (sp.Mc * a));
g_phase_raw = ev.grad_Ec - ev.grad_Ee - (cT * par.K * ev.M_T) * ev.g_h;
g1 = g_phase_raw - S1 * (sp.Sc * a) - (S2 * inv_eps2) * (sp.Mc * a);
end

function sp = build_fixed_zone_mesh(dom, Lmin, Lmax, r_zone, p_low, p_mid, p_high, quad_extra)
n0 = 2^Lmin;
[ix, iy] = ndgrid(0:n0-1, 0:n0-1);
cells = [repmat(Lmin, n0^2, 1), ix(:), iy(:), repmat(p_low, n0^2, 1)];
Lx = dom(2) - dom(1); Ly = dom(4) - dom(3);
for lv = Lmin:(Lmax-1)
    nc = size(cells, 1); ref = false(nc, 1);
    for c = 1:nc
        if cells(c,1) ~= lv, continue; end
        h = 1 / 2^lv;
        x0 = dom(1) + cells(c,2)*h*Lx; x1 = x0 + h*Lx;
        y0 = dom(3) + cells(c,3)*h*Ly; y1 = y0 + h*Ly;
        dx = max(0, max(x0, -x1)); dy = max(0, max(y0, -y1));
        if hypot(dx, dy) <= r_zone, ref(c) = true; end
    end
    if ~any(ref), break; end
    new_cells = cells(~ref, :); idx_r = find(ref);
    kids = zeros(4*numel(idx_r), 4); k = 0;
    for ii = 1:numel(idx_r)
        c = idx_r(ii); lv1 = cells(c,1)+1; ix1 = 2*cells(c,2); iy1 = 2*cells(c,3);
        kids(k+1,:) = [lv1, ix1,   iy1,   p_low];
        kids(k+2,:) = [lv1, ix1+1, iy1,   p_low];
        kids(k+3,:) = [lv1, ix1,   iy1+1, p_low];
        kids(k+4,:) = [lv1, ix1+1, iy1+1, p_low];
        k = k + 4;
    end
    cells = [new_cells; kids]; %#ok<AGROW>
end
while true
    nc = size(cells, 1); ref = false(nc, 1);
    for c = 1:nc
        lv = cells(c,1); h = 1/2^lv; x0 = cells(c,2)*h; y0 = cells(c,3)*h;
        hi = find(cells(:,1) >= lv + 2);
        for jj = 1:numel(hi)
            c2 = hi(jj); h2 = 1/2^cells(c2,1); u0 = cells(c2,2)*h2; v0 = cells(c2,3)*h2;
            if max(x0, u0) <= min(x0+h, u0+h2)+1e-12 && max(y0, v0) <= min(y0+h, v0+h2)+1e-12
                ref(c) = true; break;
            end
        end
    end
    if ~any(ref), break; end
    new_cells = cells(~ref, :); idx_r = find(ref);
    kids = zeros(4*numel(idx_r), 4); k = 0;
    for ii = 1:numel(idx_r)
        c = idx_r(ii); lv1 = cells(c,1)+1; ix1 = 2*cells(c,2); iy1 = 2*cells(c,3);
        kids(k+1,:) = [lv1, ix1,   iy1,   p_low];
        kids(k+2,:) = [lv1, ix1+1, iy1,   p_low];
        kids(k+3,:) = [lv1, ix1,   iy1+1, p_low];
        kids(k+4,:) = [lv1, ix1+1, iy1+1, p_low];
        k = k + 4;
    end
    cells = [new_cells; kids]; %#ok<AGROW>
end
for c = 1:size(cells, 1)
    if cells(c,1) == Lmax, cells(c,4) = p_high;
    elseif cells(c,1) == Lmax - 1, cells(c,4) = p_mid;
    else, cells(c,4) = p_low; end
end
sp = quadtree_build_space(cells, dom, quad_extra, true);
end

function [a, b, Hbar] = project_analytic_loc(sp, f_phi, f_T, par)
rhs_phi = zeros(sp.nbroken, 1);
rhs_T   = zeros(sp.nbroken, 1);
for g = 1:numel(sp.groups)
    gr = sp.groups{g};
    V = gr.ref.V; W2 = gr.W2; xq = gr.ref.xq;
    for k = 1:gr.nc
        X = gr.xc0(k) + gr.Jx * (xq + 1.0);
        Y = gr.yc0(k) + gr.Jy * (xq + 1.0);
        [XX, YY] = ndgrid(X, Y);
        rhs_phi(gr.dofs(:,k)) = reshape(V' * (W2 .* f_phi(XX, YY)) * V, [], 1);
        rhs_T(gr.dofs(:,k))   = reshape(V' * (W2 .* f_T(XX, YY)) * V, [], 1);
    end
end
Mc_chol = decomposition(sp.Mc, 'chol');
a = Mc_chol \ (sp.J' * rhs_phi);
T_c = Mc_chol \ (sp.J' * rhs_T);
T_mean = (sp.m_vec' * T_c) / sp.vol;
b = T_c - T_mean * sp.one_c;
ev = li2d_eval_operators(sp, a, b, 0.0, par, 'energy');
Hbar = T_mean - par.K * (ev.h_int / sp.vol);
end

function r0 = measure_tip_ray(sp, phi_b, ang)
dom = sp.domain; L = dom(2);
Lx = dom(2) - dom(1); Ly = dom(4) - dom(3);
cells = sp.cells;
hx = Lx ./ (2.^cells(:,1)); hy = Ly ./ (2.^cells(:,1));
cx0 = dom(1) + cells(:,2).*hx; cx1 = cx0 + hx;
cy0 = dom(3) + cells(:,3).*hy; cy1 = cy0 + hy;

rs = linspace(0.0, L * 0.999, 500)';
xs = rs * cos(ang); ys = rs * sin(ang);
vals = zeros(numel(rs), 1);
for c = 1:sp.nc
    in = (xs >= cx0(c)-1e-12) & (xs <= cx1(c)+1e-12) & (ys >= cy0(c)-1e-12) & (ys <= cy1(c)+1e-12);
    if ~any(in), continue; end
    p = cells(c, 4);
    xi = 2*(xs(in)-cx0(c))/hx(c) - 1;
    et = 2*(ys(in)-cy0(c))/hy(c) - 1;
    lx = lagrange_eval_1d_loc(sp.refs{p}.xi, xi);
    ly = lagrange_eval_1d_loc(sp.refs{p}.xi, et);
    u_loc = reshape(phi_b(sp.offsets(c)+1:sp.offsets(c+1)), p+1, p+1);
    vals(in) = sum((lx * u_loc) .* ly, 2);
end
idx = find(vals(1:end-1) > 0 & vals(2:end) <= 0, 1, 'last');
if isempty(idx), r0 = 0.0; return; end
r0 = rs(idx) + (rs(idx+1)-rs(idx)) * vals(idx) / (vals(idx) - vals(idx+1));
end

function Lmat = lagrange_eval_1d_loc(nodes, xeval)
n = numel(nodes); m = numel(xeval);
w = ones(n, 1);
for j = 1:n
    for k = 1:n
        if k ~= j, w(j) = w(j) / (nodes(j) - nodes(k)); end
    end
end
Lmat = zeros(m, n);
for i = 1:m
    d = xeval(i) - nodes;
    hit = find(abs(d) < 1e-14, 1);
    if ~isempty(hit), Lmat(i, hit) = 1.0;
    else, t = w ./ d; Lmat(i, :) = (t / sum(t))'; end
end
end

function plot_csrk_vs_sav_fig(out, ref, csrk_res, sav0_res, sav2_res, sav4_res, out_pdf)
fig = figure('Visible', 'off', 'Color', 'w', 'Units', 'inches', 'Position', [1, 1, 12.4, 3.9]);
tl = tiledlayout(1, 3, 'TileSpacing', 'compact', 'Padding', 'compact');

c_csrk = [0.00, 0.45, 0.74];
c_sav0 = [0.70, 0.12, 0.45];
c_sav2 = [0.85, 0.33, 0.10];
c_sav4 = [0.47, 0.67, 0.19];

% Panel (a): Original energy E_I(t) at k = 0.05 (scaled by 1e4 to avoid overlapping axis exponent)
ax1 = nexttile(tl, 1); hold(ax1, 'on');
idx_k = find(abs(out.dts - 0.05) < 1e-9, 1);
plot(ax1, ref.t_hist, ref.E_hist / 1e4, 'k-', 'LineWidth', 1.6, 'DisplayName', 'Ref.\ ($k=0.001$)');
plot(ax1, csrk_res{idx_k}.t_hist, csrk_res{idx_k}.E_hist / 1e4, '-o', 'Color', c_csrk, 'LineWidth', 1.5, 'MarkerSize', 3.5, 'MarkerIndices', 1:3:numel(csrk_res{idx_k}.t_hist), 'DisplayName', 'CSRK');
plot(ax1, sav0_res{idx_k}.t_hist, sav0_res{idx_k}.E_hist / 1e4, '-d', 'Color', c_sav0, 'LineWidth', 1.4, 'MarkerSize', 3.5, 'MarkerIndices', 1:3:numel(sav0_res{idx_k}.t_hist), 'DisplayName', 'SAV ($S=0$)');
plot(ax1, sav2_res{idx_k}.t_hist, sav2_res{idx_k}.E_hist / 1e4, '--s', 'Color', c_sav2, 'LineWidth', 1.4, 'MarkerSize', 3.5, 'MarkerIndices', 1:3:numel(sav2_res{idx_k}.t_hist), 'DisplayName', 'SAV ($S=2$)');
plot(ax1, sav4_res{idx_k}.t_hist, sav4_res{idx_k}.E_hist / 1e4, '-.^', 'Color', c_sav4, 'LineWidth', 1.4, 'MarkerSize', 3.5, 'MarkerIndices', 1:3:numel(sav4_res{idx_k}.t_hist), 'DisplayName', 'SAV ($S=4$)');
grid(ax1, 'on'); box(ax1, 'on');
xlim(ax1, [0, out.T_end]);
ylim(ax1, [0.35, 2.95]);
xlabel(ax1, {'Time $t$', '(a) Original energy evolution ($k=0.05$)'}, 'Interpreter', 'latex', 'FontSize', 10);
ylabel(ax1, 'Original energy $\mathcal{E}_I(t)\ (\times 10^4)$', 'Interpreter', 'latex', 'FontSize', 10);
leg1 = legend(ax1, 'Interpreter', 'latex', 'Location', 'east', 'FontSize', 7.5);

% Panel (b): Phase L2 error vs step size k
ax2 = nexttile(tl, 2); hold(ax2, 'on');
dts = out.dts;
e_csrk = cellfun(@(s) s.err_phi_l2, csrk_res);
e_sav0 = cellfun(@(s) s.err_phi_l2, sav0_res);
e_sav2 = cellfun(@(s) s.err_phi_l2, sav2_res);
e_sav4 = cellfun(@(s) s.err_phi_l2, sav4_res);
loglog(ax2, dts, e_csrk, '-o', 'Color', c_csrk, 'LineWidth', 1.7, 'MarkerSize', 5.0, 'MarkerFaceColor', c_csrk, 'DisplayName', 'CSRK');
loglog(ax2, dts, e_sav0, '-d', 'Color', c_sav0, 'LineWidth', 1.5, 'MarkerSize', 5.0, 'DisplayName', 'SAV ($S=0$)');
loglog(ax2, dts, e_sav2, '--s', 'Color', c_sav2, 'LineWidth', 1.5, 'MarkerSize', 5.0, 'DisplayName', 'SAV ($S=2$)');
loglog(ax2, dts, e_sav4, '-.^', 'Color', c_sav4, 'LineWidth', 1.5, 'MarkerSize', 5.0, 'DisplayName', 'SAV ($S=4$)');
k_line = [0.005, 0.05];
loglog(ax2, k_line, 0.45 * e_sav2(1) * (k_line / dts(1)).^2, 'k:', 'LineWidth', 1.2, 'DisplayName', '$O(k^2)$');
set(ax2, 'XScale', 'log', 'YScale', 'log');
xlim(ax2, [0.004, 0.5]);
grid(ax2, 'on'); box(ax2, 'on');
xlabel(ax2, {'Time step $k$', '(b) Phase $L^2$ error vs.\ step size'}, 'Interpreter', 'latex', 'FontSize', 10);
ylabel(ax2, '$\|\phi - \phi_{\mathrm{ref}}\|_{L^2}$ at $t=1.6$', 'Interpreter', 'latex', 'FontSize', 10);
legend(ax2, 'Interpreter', 'latex', 'Location', 'southeast', 'FontSize', 7.5);

% Panel (c): Physical enthalpy conservation defect max |Delta H| vs k
ax3 = nexttile(tl, 3); hold(ax3, 'on');
h_csrk = max(1e-16, cellfun(@(s) s.max_H_err, csrk_res));
h_sav0 = max(1e-16, cellfun(@(s) s.max_H_err, sav0_res));
h_sav2 = max(1e-16, cellfun(@(s) s.max_H_err, sav2_res));
h_sav4 = max(1e-16, cellfun(@(s) s.max_H_err, sav4_res));
loglog(ax3, dts, h_csrk, '-o', 'Color', c_csrk, 'LineWidth', 1.7, 'MarkerSize', 5.0, 'MarkerFaceColor', c_csrk, 'DisplayName', 'CSRK ($\sim 10^{-16}$)');
loglog(ax3, dts, h_sav0, '-d', 'Color', c_sav0, 'LineWidth', 1.5, 'MarkerSize', 5.0, 'DisplayName', 'SAV ($S=0$)');
loglog(ax3, dts, h_sav2, '--s', 'Color', c_sav2, 'LineWidth', 1.5, 'MarkerSize', 5.0, 'DisplayName', 'SAV ($S=2$)');
loglog(ax3, dts, h_sav4, '-.^', 'Color', c_sav4, 'LineWidth', 1.5, 'MarkerSize', 5.0, 'DisplayName', 'SAV ($S=4$)');
set(ax3, 'XScale', 'log', 'YScale', 'log');
xlim(ax3, [0.004, 0.5]);
ylim(ax3, [1e-17, 1e5]);
grid(ax3, 'on'); box(ax3, 'on');
xlabel(ax3, {'Time step $k$', '(c) Physical enthalpy conservation'}, 'Interpreter', 'latex', 'FontSize', 10);
ylabel(ax3, '$\max_n |\mathcal{H}(t_n)-\mathcal{H}(0)|$', 'Interpreter', 'latex', 'FontSize', 10);
leg3 = legend(ax3, 'Interpreter', 'latex', 'Location', 'east', 'FontSize', 7.5);
drawnow;
p1 = ax1.Position; l1 = leg1.Position;
leg1.Position = [p1(1) + 0.55*p1(3) - 0.5*l1(3), p1(2) + 0.25*p1(4), l1(3), l1(4)];
p3 = ax3.Position; l3 = leg3.Position;
leg3.Position = [p3(1) + 0.52*p3(3) - 0.5*l3(3), p3(2) + 0.17*p3(4), l3(3), l3(4)];

exportgraphics(fig, out_pdf, 'ContentType', 'vector');
close(fig);
end
