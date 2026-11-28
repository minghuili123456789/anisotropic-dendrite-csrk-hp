function summary = exp2_3_asymmetric_rotated_multinuclei_2d(replot_only)
%EXP2_3_ASYMMETRIC_ROTATED_MULTINUCLEI_2D Full-domain [-1,1]^2 asymmetric 2D dendritic growth benchmarks
% under homogeneous Neumann natural BCs (NO quadrant symmetry reduction):
%   Case A: Rotated fourfold crystal (theta0 = pi/8 = 22.5 deg, m=4, sigma=0.10, K=1.0)
%           verifying rotational invariance & natural BC handling on 2:1-balanced hp quadtree.
%   Case B: Three asymmetrically placed rotated nuclei (theta0 = pi/8, m=4, sigma=0.10, K=0.8)
%           demonstrating competitive thermal interaction & multi-front dynamic hp adaptivity.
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
base_dir = repo_root;
out_dir  = fullfile(base_dir, 'results');
fig_dir  = fullfile(base_dir, 'figures', 'output');
if ~exist(out_dir, 'dir'), mkdir(out_dir); end
if ~exist(fig_dir, 'dir'), mkdir(fig_dir); end
if replot_only
    S = load(fullfile(out_dir, 'asymmetric_2d_results.mat'));
    summary = S.summary;
    plot_asymmetric_fig(S.resA, S.resB, S.summary, fullfile(fig_dir, 'fig_exp2_asymmetric.pdf'));
    fprintf('Replotted fig_exp2_asymmetric.pdf from saved mat.\n');
    return;
end

dom = [-1, 1, -1, 1];
Lmin = 2; Lmax = 7; % h_min = 2/128 = 1/64, matching Example 2 L6 on [0,1]^2
p_low = 1; p_mid = 2; p_high = 3;
n_unif_full = (p_high * 2^Lmax + 1)^2; % 148,225 DOFs on [-1,1]^2

%% Case A: Rotated fourfold crystal (theta0 = pi/8, K = 1.0) on full [-1,1]^2
parA = struct('rho', 1000.0, 'eps', 0.015, 'sigma', 0.10, 'm', 4, 'theta0', pi/8, ...
    'lam', 400.0, 'D', 2.5e-3, 'K', 1.0);
seed_phiA = @(x,y) tanh((0.04 - hypot(x, y)) / (sqrt(2.0) * parA.eps));
seed_TA   = @(x,y) -0.60 * 0.5 * (1.0 - seed_phiA(x, y));

cfgA = struct('dom', dom, 'Lmin', Lmin, 'Lmax', Lmax, 'p_low', p_low, 'p_mid', p_mid, 'p_high', p_high, ...
    'halo_rings', 1, 'quad_extra', 2, 'dt', 0.05, 'nsteps', 300, 'adapt_every', 6, 'tol', 1e-10);
fprintf('=== Running Asymmetric Case A: Rotated theta0=pi/8 (K=1.0, t_end=15.0) ===\n');
resA = run_full_domain_case('rotated_pi8', parA, seed_phiA, seed_TA, cfgA, n_unif_full);

% Measure all 4 rotated arm tips (pi/8 + j*pi/2) and 4 valleys (3*pi/8 + j*pi/2)
phiA_end = resA.snap_end.phi_b;
spA_end  = resA.sp_end;
tipsA = zeros(4, 1); valsA = zeros(4, 1);
for j = 0:3
    tipsA(j+1) = ray_zero_full(spA_end, phiA_end, 0.0, 0.0, parA.theta0 + j*pi/2);
    valsA(j+1) = ray_zero_full(spA_end, phiA_end, 0.0, 0.0, parA.theta0 + pi/4 + j*pi/2);
end
resA.arm_tips = tipsA;
resA.arm_vals = valsA;
resA.tip_mean = mean(tipsA);
resA.tip_spread = max(tipsA) - min(tipsA);
resA.val_mean = mean(valsA);
fprintf('  [Case A] 4 rotated tips: [%.5f, %.5f, %.5f, %.5f] (mean=%.5f, spread=%.2e), val_mean=%.5f\n', ...
    tipsA(1), tipsA(2), tipsA(3), tipsA(4), resA.tip_mean, resA.tip_spread, resA.val_mean);

% Check axis-aligned reference at t=15.0 if available (or run quick matching quadrant check at dt=0.05)
parA0 = parA; parA0.theta0 = 0.0;
cfgA0 = cfgA; cfgA0.dom = [0, 1, 0, 1]; cfgA0.Lmax = 6; % identical h_min=1/64
fprintf('=== Running Axis-Aligned Reference (theta0=0, dt=0.05, t_end=15.0) for rotational invariance check ===\n');
resA0 = run_full_domain_case('aligned_ref', parA0, seed_phiA, seed_TA, cfgA0, (p_high*2^6+1)^2);
r_tip_aligned = ray_zero_full(resA0.sp_end, resA0.snap_end.phi_b, 0.0, 0.0, 0.0);
r_val_aligned = ray_zero_full(resA0.sp_end, resA0.snap_end.phi_b, 0.0, 0.0, pi/4);
rot_tip_rel_diff = abs(resA.tip_mean - r_tip_aligned) / r_tip_aligned;
rot_val_rel_diff = abs(resA.val_mean - r_val_aligned) / r_val_aligned;
fprintf('  [Rotational invariance] aligned r_tip=%.5f vs rotated mean=%.5f (rel diff=%.3f%%); val=%.5f vs %.5f (%.3f%%)\n', ...
    r_tip_aligned, resA.tip_mean, 100*rot_tip_rel_diff, r_val_aligned, resA.val_mean, 100*rot_val_rel_diff);

%% Case B: Three asymmetrically placed rotated nuclei (theta0 = pi/8, K = 0.8) on full [-1,1]^2
parB = struct('rho', 1000.0, 'eps', 0.015, 'sigma', 0.10, 'm', 4, 'theta0', pi/8, ...
    'lam', 400.0, 'D', 2.5e-3, 'K', 0.8);
seeds = [-0.36, -0.30, 0.045;
          0.40, -0.18, 0.040;
         -0.06,  0.38, 0.042];
seed_phiB = @(x,y) multi_seed_phi(x, y, seeds, parB.eps);
seed_TB   = @(x,y) -0.60 * 0.5 * (1.0 - seed_phiB(x, y));

cfgB = struct('dom', dom, 'Lmin', Lmin, 'Lmax', Lmax, 'p_low', p_low, 'p_mid', p_mid, 'p_high', p_high, ...
    'halo_rings', 1, 'quad_extra', 2, 'dt', 0.05, 'nsteps', 260, 'adapt_every', 6, 'tol', 1e-10);
fprintf('=== Running Asymmetric Case B: Three-nuclei competitive growth (theta0=pi/8, K=0.8, t_end=13.0) ===\n');
resB = run_full_domain_case('three_nuclei', parB, seed_phiB, seed_TB, cfgB, n_unif_full);

% Save summary JSON & MAT
summary = struct();
summary.n_unif_full = n_unif_full;
summary.caseA_rotated = pack_json_summary(resA);
summary.caseA_rotated.arm_tips = tipsA;
summary.caseA_rotated.arm_vals = valsA;
summary.caseA_rotated.tip_mean = resA.tip_mean;
summary.caseA_rotated.tip_spread = resA.tip_spread;
summary.caseA_rotated.val_mean = resA.val_mean;
summary.caseA_rotated.aligned_r_tip = r_tip_aligned;
summary.caseA_rotated.aligned_r_val = r_val_aligned;
summary.caseA_rotated.rot_tip_rel_diff = rot_tip_rel_diff;
summary.caseA_rotated.rot_val_rel_diff = rot_val_rel_diff;

summary.caseB_three_nuclei = pack_json_summary(resB);
summary.caseB_three_nuclei.seeds = seeds;

save(fullfile(out_dir, 'asymmetric_2d_results.mat'), 'summary', 'resA', 'resA0', 'resB', '-v7.3');
fid = fopen(fullfile(out_dir, 'asymmetric_2d_summary.json'), 'w');
fwrite(fid, jsonencode(summary, 'PrettyPrint', true), 'char');
fclose(fid);

% Generate crisp 2x3 figure
plot_asymmetric_fig(resA, resB, summary, fullfile(fig_dir, 'fig_exp2_asymmetric.pdf'));
fprintf('Saved asymmetric 2D results and figure to %s\n', fig_dir);
end

function val = multi_seed_phi(x, y, seeds, eps_val)
% Smooth union of well-separated circular nuclei in [-1, 1]
acc = zeros(size(x));
for j = 1:size(seeds, 1)
    r = hypot(x - seeds(j, 1), y - seeds(j, 2));
    acc = acc + 0.5 * (1.0 + tanh((seeds(j, 3) - r) / (sqrt(2.0) * eps_val)));
end
val = min(1.0, max(-1.0, -1.0 + 2.0 * acc));
end

function s = pack_json_summary(r)
h = r.hist;
E_prev   = h.E(1:end-1);
dE_fixed = h.dE(2:end);
dE_tr_s  = h.dE_tr(2:end);
dE_macro = diff(h.E);
E_pre_tr = E_prev + dE_fixed;
tol_step = 1e-13 * max(1.0, abs(E_prev));
tol_tr   = 1e-13 * max(1.0, abs(E_pre_tr));
step_mono  = all(dE_fixed <= tol_step);
tr_mono    = all(dE_tr_s  <= tol_tr);
macro_mono = all(dE_macro <= tol_step + tol_tr);
s = struct('case_name', r.case_name, 'nsteps', r.nsteps, 'dt', r.dt, 't_end', r.t_end, ...
    'nc_init', h.nc(1), 'nc_end', h.nc(end), ...
    'nconf_init', h.nconf(1), 'nconf_avg', mean(h.nconf), 'nconf_end', h.nconf(end), ...
    'n_unif_dofs', r.n_unif_dofs, 'dof_ratio_init', r.n_unif_dofs / h.nconf(1), ...
    'dof_ratio_avg', r.n_unif_dofs / mean(h.nconf), 'dof_ratio_end', r.n_unif_dofs / h.nconf(end), ...
    'E0', h.E(1), 'E_end', h.E(end), ...
    'max_step_dE', max(dE_fixed), 'max_dE_tr', max(dE_tr_s), 'max_macro_dE', max(dE_macro), ...
    'step_monotone', step_mono, 'transfer_monotone', tr_mono, 'macro_monotone', macro_mono, ...
    'monotone_energy', step_mono && tr_mono && macro_mono, ...
    'max_H_err', max(h.H_err), 'max_step_H_err', max(h.H_err), 'max_H_err_tr', max(h.H_err_tr), ...
    'max_res', max(h.max_res), 'max_th_res', max(h.max_th_res), ...
    'n_step_retried', sum(h.step_retried), 'n_adapt_events', sum(h.adapted), 'n_adapt_rejected', sum(h.adapt_rejected), ...
    'min_alpha_T', min(h.alpha_T), ...
    'total_wall_s', r.total_wall_s, 'adapt_wall_s', r.adapt_wall_s, ...
    'avg_sec_per_step', r.total_wall_s / r.nsteps, 'max_jump_init', r.max_jump_init);
end

function res = run_full_domain_case(case_name, par, seed_phi, seed_T, cfg, n_unif_dofs)
tab = csrk_tableau();
n0 = 2^cfg.Lmin;
[ix, iy] = ndgrid(0:n0-1, 0:n0-1);
cells0 = [repmat(cfg.Lmin, n0^2, 1), ix(:), iy(:), repmat(cfg.p_low, n0^2, 1)];
sp = quadtree_build_space(cells0, cfg.dom, cfg.quad_extra, false);
[a, b, Hbar] = project_analytic_asym(sp, seed_phi, seed_T, par);

adapt_cfg = struct('Lmin', cfg.Lmin, 'Lmax', cfg.Lmax, ...
    'p_low', cfg.p_low, 'p_mid', cfg.p_mid, 'p_high', cfg.p_high, ...
    'band', [-0.98, 0.98], 'halo_rings', cfg.halo_rings, 'quad_extra', cfg.quad_extra);

for rep = 1:(cfg.Lmax - cfg.Lmin + 3)
    [sp_try, ~, ~, tr] = quadtree_adapt_hp(sp, a, b, Hbar, par, adapt_cfg);
    if ~tr.changed, break; end
    sp = sp_try;
    [a, b, Hbar] = project_analytic_asym(sp, seed_phi, seed_T, par);
end
sp = quadtree_build_space(sp.cells, cfg.dom, cfg.quad_extra, true);
[a, b, Hbar] = project_analytic_asym(sp, seed_phi, seed_T, par);
ev0 = li2d_eval_operators(sp, a, b, Hbar, par, 'energy');
fprintf('  [%s] Init: nc=%d, nconf=%d (%.1fx vs %d unif), E0=%.4f, max_jump=%.2e\n', ...
    case_name, sp.nc, sp.nconf, n_unif_dofs/sp.nconf, n_unif_dofs, ev0.E_I, sp.max_jump);

nsteps = cfg.nsteps; dt = cfg.dt;
hist = struct('t', zeros(nsteps+1,1), 'E', zeros(nsteps+1,1), 'dE', zeros(nsteps+1,1), ...
    'H_err', zeros(nsteps+1,1), 'max_res', zeros(nsteps+1,1), ...
    'max_th_res', zeros(nsteps+1,1), 'H_err_tr', zeros(nsteps+1,1), ...
    'nc', zeros(nsteps+1,1), 'nconf', zeros(nsteps+1,1), ...
    'diag_logged', true(nsteps+1,1), 'step_retried', zeros(nsteps+1,1), ...
    'adapted', false(nsteps+1,1), 'adapt_rejected', zeros(nsteps+1,1), ...
    'dE_tr', zeros(nsteps+1,1), 'alpha_T', ones(nsteps+1,1));
hist.t(1) = 0; hist.E(1) = ev0.E_I; hist.nc(1) = sp.nc; hist.nconf(1) = sp.nconf;
max_jump_init = sp.max_jump;

cache = struct();
opts = struct('tol', cfg.tol, 'max_newton', 20, 'pcg_tol', 1e-10, 'pcg_maxit', 80);
t0 = tic; t_adapt = 0.0;
mid_step = round(nsteps / 2);
snap_mid = [];

for s = 1:nsteps
    [a, b, info, cache] = li2d_csrk_step(sp, a, b, Hbar, dt, par, tab, cache, opts);
    assert(info.step_accepted, '2D asymmetric CSRK step %d failed acceptance gate.', s);
    did_adapt = false; adapt_rej = false; dE_tr = 0.0; alpha_T = 1.0; H_err_tr = 0.0;
    if cfg.adapt_every > 0 && mod(s, cfg.adapt_every) == 0 && s < nsteps
        ta = tic;
        [sp_new, a_new, b_new, tr] = quadtree_adapt_hp(sp, a, b, Hbar, par, adapt_cfg);
        t_adapt = t_adapt + toc(ta);
        adapt_rej = isfield(tr, 'rejected') && tr.rejected;
        if tr.changed
            sp = sp_new; a = a_new; b = b_new;
            cache = struct(); did_adapt = true; dE_tr = tr.dE_final; alpha_T = tr.alpha_T; H_err_tr = tr.H_err;
        end
    end
    ev_c = li2d_eval_operators(sp, a, b, Hbar, par, 'energy');
    idx = s + 1;
    hist.t(idx) = s * dt; hist.E(idx) = ev_c.E_I; hist.dE(idx) = info.dE;
    hist.H_err(idx) = info.H_err; hist.max_res(idx) = info.max_stage_res;
    if isfield(info, 'max_th_res'), hist.max_th_res(idx) = info.max_th_res; end
    hist.step_retried(idx) = double(isfield(info, 'retried') && info.retried);
    hist.nc(idx) = sp.nc; hist.nconf(idx) = sp.nconf;
    hist.adapted(idx) = did_adapt; hist.adapt_rejected(idx) = double(adapt_rej);
    hist.dE_tr(idx) = dE_tr; hist.alpha_T(idx) = alpha_T; hist.H_err_tr(idx) = H_err_tr;

    if s == mid_step
        T_c = b + ev_c.M_T * sp.one_c;
        snap_mid = struct('t', s*dt, 'cells', sp.cells, 'domain', sp.domain, 'nconf', sp.nconf, ...
            'phi_b', sp.J*a, 'T_b', sp.J*T_c, 'offsets', sp.offsets);
    end
    if mod(s, 50) == 0 || s == nsteps
        fprintf('  [%s] step %3d/%d t=%.2f | E=%.2f (dE=%.2e) | H=%.1e | N=%5d (%.1fx) | res=%.1e\n', ...
            case_name, s, nsteps, s*dt, ev_c.E_I, info.dE, info.H_err, sp.nconf, n_unif_dofs/sp.nconf, info.max_stage_res);
    end
end
wall_s = toc(t0);
ev_end = li2d_eval_operators(sp, a, b, Hbar, par, 'energy');
T_end = b + ev_end.M_T * sp.one_c;
snap_end = struct('t', nsteps*dt, 'cells', sp.cells, 'domain', sp.domain, 'nconf', sp.nconf, ...
    'phi_b', sp.J*a, 'T_b', sp.J*T_end, 'offsets', sp.offsets);

res = struct('case_name', case_name, 'par', par, 'nsteps', nsteps, 'dt', dt, 't_end', nsteps*dt, ...
    'n_unif_dofs', n_unif_dofs, 'total_wall_s', wall_s, 'adapt_wall_s', t_adapt, ...
    'max_jump_init', max_jump_init, 'hist', hist, 'snap_mid', snap_mid, 'snap_end', snap_end, 'sp_end', sp);
end

function [a, b, Hbar] = project_analytic_asym(sp, f_phi, f_T, par)
rhs_phi = zeros(sp.nbroken, 1);
rhs_T   = zeros(sp.nbroken, 1);
for g = 1:numel(sp.groups)
    gr = sp.groups{g};
    V = gr.ref.V; W2 = gr.W2; xq = gr.ref.xq;
    for k = 1:gr.nc
        X = gr.xc0(k) + gr.Jx * (xq + 1.0);
        Y = gr.yc0(k) + gr.Jy * (xq + 1.0);
        [XX, YY] = ndgrid(X, Y);
        P = f_phi(XX, YY);
        T = f_T(XX, YY);
        rhs_phi(gr.dofs(:,k)) = reshape(V' * (W2 .* P) * V, [], 1);
        rhs_T(gr.dofs(:,k))   = reshape(V' * (W2 .* T) * V, [], 1);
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

function r0 = ray_zero_full(sp, phi_b, x0, y0, ang)
rs = linspace(0.0, 0.99, 600)';
xs = x0 + rs * cos(ang); ys = y0 + rs * sin(ang);
vals = eval_pts_loc(sp, phi_b, xs, ys);
idx = find(vals(1:end-1) > 0 & vals(2:end) <= 0, 1, 'last');
if isempty(idx), r0 = 0.0; return; end
r0 = rs(idx) + (rs(idx+1)-rs(idx)) * vals(idx) / (vals(idx) - vals(idx+1));
end

function vals = eval_pts_loc(sp, u_b, xs, ys)
dom = sp.domain; Lx = dom(2) - dom(1); Ly = dom(4) - dom(3);
cells = sp.cells;
hx = Lx ./ (2.^cells(:,1)); hy = Ly ./ (2.^cells(:,1));
cx0 = dom(1) + cells(:,2).*hx; cx1 = cx0 + hx;
cy0 = dom(3) + cells(:,3).*hy; cy1 = cy0 + hy;

vals = zeros(numel(xs), 1);
for c = 1:sp.nc
    in = (xs >= cx0(c)-1e-12) & (xs <= cx1(c)+1e-12) & (ys >= cy0(c)-1e-12) & (ys <= cy1(c)+1e-12);
    if ~any(in), continue; end
    p = cells(c, 4);
    xi = 2*(xs(in)-cx0(c))/hx(c) - 1;
    et = 2*(ys(in)-cy0(c))/hy(c) - 1;
    lx = lagrange_1d_asym(sp.refs{p}.xi, xi);
    ly = lagrange_1d_asym(sp.refs{p}.xi, et);
    u_loc = reshape(u_b(sp.offsets(c)+1:sp.offsets(c+1)), p+1, p+1);
    vals(in) = sum((lx * u_loc) .* ly, 2);
end
end

function [X, Y, P, T] = sample_full_grid(sp, snap, ng)
xg = linspace(snap.domain(1), snap.domain(2), ng);
yg = linspace(snap.domain(3), snap.domain(4), ng);
[X, Y] = meshgrid(xg, yg);
xs = X(:); ys = Y(:);
P = reshape(eval_pts_loc(sp, snap.phi_b, xs, ys), ng, ng);
T = reshape(eval_pts_loc(sp, snap.T_b,   xs, ys), ng, ng);
end

function Lmat = lagrange_1d_asym(nodes, xeval)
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
    if ~isempty(hit)
        Lmat(i, hit) = 1.0;
    else
        t = w ./ d;
        Lmat(i, :) = (t / sum(t))';
    end
end
end

function draw_hp_mesh_full(ax, sp, snap, X, Y, P)
hold(ax, 'on');
dom = sp.domain; Lx = dom(2) - dom(1); Ly = dom(4) - dom(3);
cells = sp.cells;
hx = Lx ./ (2.^cells(:,1)); hy = Ly ./ (2.^cells(:,1));
cx0 = dom(1) + cells(:,2).*hx; cx1 = cx0 + hx;
cy0 = dom(3) + cells(:,3).*hy; cy1 = cy0 + hy;

cols = [0.85, 0.92, 0.98;   % Q1 light blue
        0.48, 0.78, 0.74;   % Q2 teal
        0.95, 0.56, 0.30];  % Q3 orange
for p_deg = 1:3
    ids = find(cells(:,4) == p_deg);
    if isempty(ids), continue; end
    px = [cx0(ids)'; cx1(ids)'; cx1(ids)'; cx0(ids)'];
    py = [cy0(ids)'; cy0(ids)'; cy1(ids)'; cy1(ids)'];
    patch(ax, px, py, cols(p_deg, :), 'EdgeColor', [0.25, 0.25, 0.25], 'LineWidth', 0.25);
end
contour(ax, X, Y, P, [0, 0], 'k-', 'LineWidth', 1.2);
axis(ax, 'equal', 'tight'); box(ax, 'on');
xlim(ax, [-1, 1]); ylim(ax, [-1, 1]);
% Legend proxies
h1 = patch(ax, NaN, NaN, cols(1,:), 'EdgeColor', [0.25 0.25 0.25]);
h2 = patch(ax, NaN, NaN, cols(2,:), 'EdgeColor', [0.25 0.25 0.25]);
h3 = patch(ax, NaN, NaN, cols(3,:), 'EdgeColor', [0.25 0.25 0.25]);
legend(ax, [h1 h2 h3], {'$Q_1$ (bulk)', '$Q_2$ (halo)', '$Q_3$ ($[-0.98,0.98]$)'}, ...
    'Interpreter', 'latex', 'Location', 'northeast', 'FontSize', 7);
end

function plot_asymmetric_fig(resA, resB, summary, out_pdf)
[XA, YA, PA, TA] = sample_full_grid(resA.sp_end, resA.snap_end, 260);
[XB, YB, PB, TB] = sample_full_grid(resB.sp_end, resB.snap_end, 260);

fig = figure('Visible', 'off', 'Color', 'w', 'Units', 'inches', 'Position', [1, 1, 12.0, 8.0]);
tl = tiledlayout(2, 3, 'TileSpacing', 'compact', 'Padding', 'compact');

% --- Row 1: Rotated theta0 = pi/8 single dendrite ---
ax1 = nexttile(tl, 1); hold(ax1, 'on');
imagesc(ax1, XA(1,:), YA(:,1), PA); set(ax1, 'YDir', 'normal');
colormap(ax1, rdbu_cmap(256)); clim(ax1, [-1, 1]);
contour(ax1, XA, YA, PA, [0, 0], 'k-', 'LineWidth', 1.2);
axis(ax1, 'equal', 'tight'); box(ax1, 'on'); colorbar(ax1);
xlabel(ax1, {'$x$', sprintf('(a) Rotated $\\theta_0=\\pi/8$: $\\phi$ at $t=%.1f$', resA.t_end)}, 'Interpreter', 'latex', 'FontSize', 9.5);
ylabel(ax1, '$y$', 'Interpreter', 'latex');

ax2 = nexttile(tl, 2);
draw_hp_mesh_full(ax2, resA.sp_end, resA.snap_end, XA, YA, PA);
xlabel(ax2, {'$x$', sprintf('(b) Full-domain $hp$ mesh ($N=%d$)', resA.snap_end.nconf)}, 'Interpreter', 'latex', 'FontSize', 9.5);
ylabel(ax2, '$y$', 'Interpreter', 'latex');

ax3 = nexttile(tl, 3); hold(ax3, 'on');
yyaxis(ax3, 'left');
plot(ax3, resA.hist.t, resA.hist.E / resA.hist.E(1), '-', 'Color', [0.00, 0.45, 0.74], 'LineWidth', 1.7, 'DisplayName', 'Rotated $\theta_0=\pi/8$');
plot(ax3, resB.hist.t, resB.hist.E / resB.hist.E(1), '--', 'Color', [0.85, 0.33, 0.10], 'LineWidth', 1.7, 'DisplayName', 'Three nuclei ($\theta_0=\pi/8$)');
ylabel(ax3, 'Normalized energy $\mathcal{E}_I(t)/\mathcal{E}_I(0)$', 'Interpreter', 'latex');
yyaxis(ax3, 'right');
plot(ax3, resA.hist.t, resA.hist.nconf / 1e3, ':', 'Color', [0.00, 0.45, 0.74], 'LineWidth', 1.3, 'DisplayName', '$N$ (rotated, $\times 10^3$)');
plot(ax3, resB.hist.t, resB.hist.nconf / 1e3, '-.', 'Color', [0.85, 0.33, 0.10], 'LineWidth', 1.3, 'DisplayName', '$N$ (3-nuclei, $\times 10^3$)');
ylabel(ax3, 'Full-domain DOFs ($\times 10^3$)', 'Interpreter', 'latex');
grid(ax3, 'on'); box(ax3, 'on');
xlabel(ax3, {'Time $t$', '(c) Original energy \& adaptive DOFs'}, 'Interpreter', 'latex', 'FontSize', 9.5);
legend(ax3, 'Interpreter', 'latex', 'Location', 'west', 'FontSize', 7.2);

% --- Row 2: Three-nuclei asymmetric competitive growth ---
ax4 = nexttile(tl, 4); hold(ax4, 'on');
imagesc(ax4, XB(1,:), YB(:,1), PB); set(ax4, 'YDir', 'normal');
colormap(ax4, rdbu_cmap(256)); clim(ax4, [-1, 1]);
contour(ax4, XB, YB, PB, [0, 0], 'k-', 'LineWidth', 1.2);
axis(ax4, 'equal', 'tight'); box(ax4, 'on'); colorbar(ax4);
xlabel(ax4, {'$x$', sprintf('(d) Three nuclei: $\\phi$ at $t=%.1f$', resB.t_end)}, 'Interpreter', 'latex', 'FontSize', 9.5);
ylabel(ax4, '$y$', 'Interpreter', 'latex');

ax5 = nexttile(tl, 5); hold(ax5, 'on');
imagesc(ax5, XB(1,:), YB(:,1), TB); set(ax5, 'YDir', 'normal');
colormap(ax5, parula(256)); clim(ax5, [-0.6, 0.0]);
contour(ax5, XB, YB, PB, [0, 0], 'w-', 'LineWidth', 1.1);
axis(ax5, 'equal', 'tight'); box(ax5, 'on'); colorbar(ax5);
xlabel(ax5, {'$x$', sprintf('(e) Temperature $T$ at $t=%.1f$', resB.t_end)}, 'Interpreter', 'latex', 'FontSize', 9.5);
ylabel(ax5, '$y$', 'Interpreter', 'latex');

ax6 = nexttile(tl, 6);
draw_hp_mesh_full(ax6, resB.sp_end, resB.snap_end, XB, YB, PB);
xlabel(ax6, {'$x$', sprintf('(f) Multi-front $hp$ mesh ($N=%d$)', resB.snap_end.nconf)}, 'Interpreter', 'latex', 'FontSize', 9.5);
ylabel(ax6, '$y$', 'Interpreter', 'latex');

exportgraphics(fig, out_pdf, 'Resolution', 300);
close(fig);
end

function cm = rdbu_cmap(n)
% Clean diverging blue-white-red colormap matching Figures 2 & 5
x = linspace(0, 1, n)';
r = interp1([0, 0.5, 1], [0.05, 0.96, 0.65], x);
g = interp1([0, 0.5, 1], [0.18, 0.96, 0.08], x);
b = interp1([0, 0.5, 1], [0.50, 0.96, 0.12], x);
cm = [r, g, b];
end
