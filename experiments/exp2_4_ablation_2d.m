function out = exp2_4_ablation_2d(nsteps, out_dir)
%EXP2_4_ABLATION_2D Equal-condition spatial accuracy & ablation study
% on 2D m=4 strong-anisotropy dendritic growth (sigma=0.10, mu_A=0.55, K=1.0, k=0.025):
% Compares 6 discretizations against matched uniform fine L6 Q3 reference (37,249 DOFs):
%   1. Uniform coarse L4 Q2 (1,089 DOFs — equal-DOF uniform baseline)
%   2. Uniform coarse L4 Q3 (2,401 DOFs — >3x DOF uniform baseline)
%   3. Pure p-adaptivity only (fixed L4 mesh, zoned Q3/Q2/Q1 — ablation: no h-tree)
%   4. Pure h-adaptivity Q1 (2:1-balanced L6 quadtree, p=1 everywhere — ablation: no high-p)
%   5. Pure h-adaptivity Q3 (2:1-balanced L6 quadtree, p=3 everywhere — ablation: no bulk p-coarsening)
%   6. Full 2:1-balanced hp (L6 quadtree + zoned Q3/Q2/Q1 — proposed method)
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
if nargin < 1, nsteps = 60; end
if nargin < 2 || isempty(out_dir), out_dir = fullfile(repo_root, 'results'); end
if ~exist(out_dir, 'dir'), mkdir(out_dir); end

tab = csrk_tableau();
par = struct('rho', 1000.0, 'eps', 0.015, 'sigma', 0.10, 'm', 4, 'theta0', 0.0, ...
             'lam', 400.0, 'D', 0.0025, 'K', 1.0);
L = 1.0; dom = [0, L, 0, L];
dt = 0.025;
R0 = 0.04; w0 = 0.015; T0_val = -0.60;
seed_phi = @(x,y) tanh((R0 - sqrt(x.^2 + y.^2)) / (sqrt(2.0) * w0));
seed_T   = @(x,y) T0_val * 0.5 * (1.0 - seed_phi(x, y));

opts = struct('tol', 1e-10, 'max_newton', 20, 'pcg_tol', 1e-10, 'pcg_maxit', 80);

fprintf('=== Equal-Condition Spatial Accuracy & Ablation Study (m=4, sigma=0.10, K=1.0, k=%.3f, %d steps, t=%.2f) ===\n', ...
    dt, nsteps, nsteps*dt);

%% 1. Independent higher-order uniform fine L6 Q4 reference (4096 cells, 66,049 DOFs)
fprintf('\n[1/11] Running independent higher-order uniform fine L6 Q4 reference (66,049 DOFs)...\n');
[sp_ref, a_ref, b_ref, Hbar_ref, info_ref] = run_uniform(6, 4, dom, seed_phi, seed_T, par, tab, dt, nsteps, opts);
ev_ref = li2d_eval_operators(sp_ref, a_ref, b_ref, Hbar_ref, par, 'energy');
T_ref_c = b_ref + ev_ref.M_T * sp_ref.one_c;
[rt_ref, rv_ref] = measure_radii_local(sp_ref, a_ref);
fprintf('  Ref L6 Q4: wall=%.2fs (%.3fs/step), E_end=%.6f, r_tip=%.6f, r_val=%.6f\n', ...
    info_ref.wall_s, info_ref.wall_s/nsteps, ev_ref.E_I, rt_ref, rv_ref);

%% 2. Matched uniform fine L6 Q3 (4096 cells, 37,249 DOFs)
fprintf('\n[2/11] Running matched Uniform L6 Q3 (37,249 DOFs)...\n');
[sp, a, b, Hb, inf_c] = run_uniform(6, 3, dom, seed_phi, seed_T, par, tab, dt, nsteps, opts);
r_u63 = eval_vs_ref('Uniform L6 Q3', sp, a, b, Hb, inf_c, sp_ref, a_ref, T_ref_c, ev_ref.E_I, rt_ref, rv_ref, par);

%% 3. Uniform coarse L4 Q2 (1,089 DOFs)
fprintf('\n[3/11] Running Uniform L4 Q2 (1,089 DOFs)...\n');
[sp, a, b, Hb, inf_c] = run_uniform(4, 2, dom, seed_phi, seed_T, par, tab, dt, nsteps, opts);
r_u42 = eval_vs_ref('Uniform L4 Q2', sp, a, b, Hb, inf_c, sp_ref, a_ref, T_ref_c, ev_ref.E_I, rt_ref, rv_ref, par);

%% 4. Uniform coarse L4 Q3 (2,401 DOFs)
fprintf('\n[4/11] Running Uniform L4 Q3 (2,401 DOFs)...\n');
[sp, a, b, Hb, inf_c] = run_uniform(4, 3, dom, seed_phi, seed_T, par, tab, dt, nsteps, opts);
r_u43 = eval_vs_ref('Uniform L4 Q3', sp, a, b, Hb, inf_c, sp_ref, a_ref, T_ref_c, ev_ref.E_I, rt_ref, rv_ref, par);

%% 5. Ablation A: Pure p-adaptivity only (fixed L4 mesh, zoned Q3/Q2/Q1)
fprintf('\n[5/11] Running Ablation A: p-only (L4, Q3/Q2/Q1)...\n');
[sp, a, b, Hb, inf_c] = run_adaptive_cfg(dom, seed_phi, seed_T, par, tab, dt, nsteps, opts, 4, 4, 1, 2, 3, [-0.98, 0.98], 1);
r_ponly = eval_vs_ref('p-only (L4, Q3/Q2/Q1)', sp, a, b, Hb, inf_c, sp_ref, a_ref, T_ref_c, ev_ref.E_I, rt_ref, rv_ref, par);

%% 6. Ablation B: Pure h-adaptivity Q1 (2:1-balanced L6 quadtree, p=1 everywhere)
fprintf('\n[6/11] Running Ablation B: h-only Q1 (L6, Q1)...\n');
[sp, a, b, Hb, inf_c] = run_adaptive_cfg(dom, seed_phi, seed_T, par, tab, dt, nsteps, opts, 2, 6, 1, 1, 1, [-0.98, 0.98], 1);
r_hq1 = eval_vs_ref('h-only Q1 (L6, Q1)', sp, a, b, Hb, inf_c, sp_ref, a_ref, T_ref_c, ev_ref.E_I, rt_ref, rv_ref, par);

%% 7. Ablation C: Pure h-adaptivity Q3 (2:1-balanced L6 quadtree, p=3 everywhere, no bulk p-coarsening)
fprintf('\n[7/11] Running Ablation C: h-only Q3 (L6, Q3)...\n');
[sp, a, b, Hb, inf_c] = run_adaptive_cfg(dom, seed_phi, seed_T, par, tab, dt, nsteps, opts, 2, 6, 3, 3, 3, [-0.98, 0.98], 1);
r_hq3 = eval_vs_ref('h-only Q3 (L6, Q3)', sp, a, b, Hb, inf_c, sp_ref, a_ref, T_ref_c, ev_ref.E_I, rt_ref, rv_ref, par);

%% 8. Ablation D: Band sensitivity [-0.90, 0.90] (narrower interface band)
fprintf('\n[8/11] Running Ablation D: band [-0.90, 0.90]...\n');
[sp, a, b, Hb, inf_c] = run_adaptive_cfg(dom, seed_phi, seed_T, par, tab, dt, nsteps, opts, 2, 6, 1, 2, 3, [-0.90, 0.90], 1);
r_b90 = eval_vs_ref('hp band [-0.90, 0.90]', sp, a, b, Hb, inf_c, sp_ref, a_ref, T_ref_c, ev_ref.E_I, rt_ref, rv_ref, par);

%% 9. Ablation E: No Q2 thermal halo (halo_rings = 0, band [-0.98, 0.98])
fprintf('\n[9/11] Running Ablation E: no Q2 halo (halo_rings = 0)...\n');
[sp, a, b, Hb, inf_c] = run_adaptive_cfg(dom, seed_phi, seed_T, par, tab, dt, nsteps, opts, 2, 6, 1, 2, 3, [-0.98, 0.98], 0);
r_nohalo = eval_vs_ref('hp no Q2 halo', sp, a, b, Hb, inf_c, sp_ref, a_ref, T_ref_c, ev_ref.E_I, rt_ref, rv_ref, par);

%% 10. Full proposed method: 2:1-balanced L6 quadtree + zoned Q3/Q2/Q1 on [-0.98, 0.98]
fprintf('\n[10/11] Running Full 2:1-balanced hp (L6, Q3/Q2/Q1, [-0.98, 0.98])...\n');
[sp, a, b, Hb, inf_c] = run_adaptive_cfg(dom, seed_phi, seed_T, par, tab, dt, nsteps, opts, 2, 6, 1, 2, 3, [-0.98, 0.98], 1);
r_hp = eval_vs_ref('Full hp [-0.98, 0.98]', sp, a, b, Hb, inf_c, sp_ref, a_ref, T_ref_c, ev_ref.E_I, rt_ref, rv_ref, par);

%% 11. Ablation F: Wider interface band [-0.999, 0.999]
fprintf('\n[11/11] Running Ablation F: band [-0.999, 0.999]...\n');
[sp, a, b, Hb, inf_c] = run_adaptive_cfg(dom, seed_phi, seed_T, par, tab, dt, nsteps, opts, 2, 6, 1, 2, 3, [-0.999, 0.999], 1);
r_b999 = eval_vs_ref('hp band [-0.999, 0.999]', sp, a, b, Hb, inf_c, sp_ref, a_ref, T_ref_c, ev_ref.E_I, rt_ref, rv_ref, par);

%% Print complete table
fprintf('\n================ INDEPENDENT L6 Q4 REFERENCE SPATIAL ACCURACY & ABLATION (t = %.2f) ================\n', nsteps*dt);
fprintf('%-24s | %8s | %7s | %10s | %10s | %10s | %9s | %9s\n', ...
    'Method', 'DOFs_avg', 'Wall(s)', 'L2_err_phi', 'L2_err_T', 'Rel_E_err', '|dr_tip|', '|dr_val|');
all_r = {r_u42, r_u43, r_ponly, r_hq1, r_b90, r_nohalo, r_hp, r_b999, r_hq3, r_u63};
for k = 1:numel(all_r)
    r = all_r{k};
    fprintf('%-24s | %8.1f | %7.2f | %10.3e | %10.3e | %10.3e | %9.3e | %9.3e\n', ...
        r.name, r.dofs_avg, r.wall_s, r.err_phi_l2, r.err_T_l2, r.rel_E_err, r.err_rtip, r.err_rval);
end
fprintf('%-24s | %8d | %7.2f | %10s | %10s | %10s | %9s | %9s\n', ...
    'Uniform L6 Q4 (Ref)', sp_ref.nconf, info_ref.wall_s, '0 (ref)', '0 (ref)', '0 (ref)', '0 (ref)', '0 (ref)');

out = struct('nsteps', nsteps, 'dt', dt, 't_end', nsteps*dt, ...
    'ref_L6Q4', struct('nconf', sp_ref.nconf, 'wall_s', info_ref.wall_s, 'E_end', ev_ref.E_I, ...
                       'r_tip', rt_ref, 'r_val', rv_ref, 'max_H_err', info_ref.max_H_err), ...
    'unif_L4Q2', r_u42, 'unif_L4Q3', r_u43, 'p_only_L4', r_ponly, ...
    'h_only_L6Q1', r_hq1, 'h_only_L6Q3', r_hq3, 'unif_L6Q3', r_u63, ...
    'band_90', r_b90, 'no_halo', r_nohalo, 'full_hp', r_hp, 'band_999', r_b999);

fid = fopen(fullfile(out_dir, 'equal_condition_accuracy_L6Q4ref.json'), 'w');
fprintf(fid, '%s', jsonencode(out));
fclose(fid);
save(fullfile(out_dir, 'equal_condition_accuracy_L6Q4ref.mat'), 'out');
fprintf('Saved %s/equal_condition_accuracy_L6Q4ref.json\n', out_dir);
end

function [sp, a, b, Hbar, info] = run_uniform(lev, deg, dom, seed_phi, seed_T, par, tab, dt, nsteps, opts)
n1 = 2^lev;
[ix, iy] = ndgrid(0:n1-1, 0:n1-1);
cells = [repmat(lev, n1^2, 1), ix(:), iy(:), repmat(deg, n1^2, 1)];
sp = quadtree_build_space(cells, dom, 0, true);
[a, b, Hbar] = project_analytic_loc(sp, seed_phi, seed_T, par);
cache = struct();
t0 = tic;
max_H = 0; max_dE = -inf;
for s = 1:nsteps
    [a, b, st, cache] = li2d_csrk_step(sp, a, b, Hbar, dt, par, tab, cache, opts);
    max_H = max(max_H, st.H_err);
    max_dE = max(max_dE, st.dE);
    if mod(s, 15) == 0 || s == nsteps
        fprintf('    unif L%dQ%d step %d/%d (%.1fs)\n', lev, deg, s, nsteps, toc(t0));
    end
end
wall_s = toc(t0);
info = struct('wall_s', wall_s, 'dofs_init', sp.nconf, 'dofs_avg', sp.nconf, 'dofs_end', sp.nconf, ...
    'max_H_err', max_H, 'max_dE', max_dE, 'n_adapt', 0, 'min_alpha_T', 1.0);
end

function [sp, a, b, Hbar, info] = run_adaptive_cfg(dom, seed_phi, seed_T, par, tab, dt, nsteps, opts, ...
    Lmin, Lmax, p_low, p_mid, p_high, band, halo_rings)
n_init = 2^Lmin;
[ix, iy] = ndgrid(0:n_init-1, 0:n_init-1);
cells0 = [repmat(Lmin, n_init^2, 1), ix(:), iy(:), repmat(p_low, n_init^2, 1)];
sp = quadtree_build_space(cells0, dom, 0, false);
[a, b, Hbar] = project_analytic_loc(sp, seed_phi, seed_T, par);
adapt_cfg = struct('Lmin', Lmin, 'Lmax', Lmax, 'p_low', p_low, 'p_mid', p_mid, 'p_high', p_high, ...
    'band', band, 'halo_rings', halo_rings, 'quad_extra', 0);
for rep = 1:(Lmax - Lmin + 3)
    [sp_try, ~, ~, tr] = quadtree_adapt_hp(sp, a, b, Hbar, par, adapt_cfg);
    if ~tr.changed, break; end
    sp = sp_try;
    [a, b, Hbar] = project_analytic_loc(sp, seed_phi, seed_T, par);
end
sp = quadtree_build_space(sp.cells, dom, 0, true);
[a, b, Hbar] = project_analytic_loc(sp, seed_phi, seed_T, par);
dofs_hist = zeros(nsteps+1, 1); dofs_hist(1) = sp.nconf;
cache = struct();
t0 = tic;
max_H = 0; max_dE = -inf; n_adapt = 0; min_aT = 1.0;
for s = 1:nsteps
    [a, b, st, cache] = li2d_csrk_step(sp, a, b, Hbar, dt, par, tab, cache, opts);
    max_H = max(max_H, st.H_err);
    max_dE = max(max_dE, st.dE);
    if mod(s, 6) == 0 && s < nsteps
        [sp_new, a_new, b_new, tr] = quadtree_adapt_hp(sp, a, b, Hbar, par, adapt_cfg);
        if tr.changed
            sp = sp_new; a = a_new; b = b_new; cache = struct();
            n_adapt = n_adapt + 1;
            min_aT = min(min_aT, tr.alpha_T);
        end
    end
    dofs_hist(s+1) = sp.nconf;
end
wall_s = toc(t0);
info = struct('wall_s', wall_s, 'dofs_init', dofs_hist(1), 'dofs_avg', mean(dofs_hist), ...
    'dofs_end', dofs_hist(end), 'max_H_err', max_H, 'max_dE', max_dE, ...
    'n_adapt', n_adapt, 'min_alpha_T', min_aT);
end

function r = eval_vs_ref(name, sp, a, b, Hbar, info, sp_ref, a_ref, T_ref_c, E_ref, rt_ref, rv_ref, par)
ev = li2d_eval_operators(sp, a, b, Hbar, par, 'energy');
T_c = b + ev.M_T * sp.one_c;
[rt, rv] = measure_radii_local(sp, a);

phi_ref_b = sp_ref.J * a_ref;
T_ref_b   = sp_ref.J * T_ref_c;
phi_cand_b = sp.J * a;
T_cand_b   = sp.J * T_c;

Lref = 6;
c_cells = sp.cells;
st_c = 2.^(Lref - c_cells(:, 1));
cX0 = c_cells(:, 2) .* st_c; cX1 = cX0 + st_c;
cY0 = c_cells(:, 3) .* st_c; cY1 = cY0 + st_c;

gr = sp_ref.groups{1};
V = gr.ref.V; W2 = gr.W2; xq = gr.ref.xq;
Phi_ref_loc = reshape(phi_ref_b(gr.dofs), gr.np, gr.np, gr.nc);
T_ref_loc   = reshape(T_ref_b(gr.dofs),   gr.np, gr.np, gr.nc);
Phi_ref_q = pagemtimes(pagemtimes(V, Phi_ref_loc), V');
T_ref_q   = pagemtimes(pagemtimes(V, T_ref_loc),   V');

err_phi2 = 0.0; err_T2 = 0.0; norm_phi2 = 0.0; norm_T2 = 0.0;
err_phi_inf = 0.0; err_T_inf = 0.0;
rc = sp_ref.cells;
for k = 1:gr.nc
    cid = gr.cids(k);
    rx0 = rc(cid, 2); ry0 = rc(cid, 3);
    hit = find((cX0 <= rx0) & (cX1 >= rx0 + 1) & (cY0 <= ry0) & (cY1 >= ry0 + 1), 1);
    p = c_cells(hit, 4); np = p + 1;
    xi_lo = -1.0 + 2.0 * (rx0 - cX0(hit)) / st_c(hit);
    xi_hi = -1.0 + 2.0 * (rx0 + 1 - cX0(hit)) / st_c(hit);
    et_lo = -1.0 + 2.0 * (ry0 - cY0(hit)) / st_c(hit);
    et_hi = -1.0 + 2.0 * (ry0 + 1 - cY0(hit)) / st_c(hit);
    xi_pts = 0.5*(xi_lo + xi_hi) + 0.5*(xi_hi - xi_lo) * xq;
    et_pts = 0.5*(et_lo + et_hi) + 0.5*(et_hi - et_lo) * xq;
    Ix = bary_loc(sp.refs{p}.xi, xi_pts);
    Iy = bary_loc(sp.refs{p}.xi, et_pts);
    off = sp.offsets(hit);
    Pc = Ix * reshape(phi_cand_b(off+1:off+np^2), np, np) * Iy';
    Tc = Ix * reshape(T_cand_b(off+1:off+np^2),   np, np) * Iy';
    dp = Pc - Phi_ref_q(:, :, k);
    dT = Tc - T_ref_q(:, :, k);
    err_phi2  = err_phi2  + sum(W2 .* (dp.^2), 'all');
    err_T2    = err_T2    + sum(W2 .* (dT.^2), 'all');
    norm_phi2 = norm_phi2 + sum(W2 .* (Phi_ref_q(:, :, k).^2), 'all');
    norm_T2   = norm_T2   + sum(W2 .* (T_ref_q(:, :, k).^2),   'all');
    err_phi_inf = max(err_phi_inf, max(abs(dp(:))));
    err_T_inf   = max(err_T_inf,   max(abs(dT(:))));
end

r = struct('name', name, 'dofs_init', info.dofs_init, 'dofs_avg', info.dofs_avg, ...
    'dofs_end', info.dofs_end, 'wall_s', info.wall_s, 'E_end', ev.E_I, ...
    'rel_E_err', abs(ev.E_I - E_ref) / abs(E_ref), ...
    'r_tip', rt, 'r_val', rv, 'err_rtip', abs(rt - rt_ref), 'err_rval', abs(rv - rv_ref), ...
    'err_phi_l2', sqrt(err_phi2), 'rel_phi_l2', sqrt(err_phi2 / norm_phi2), ...
    'err_T_l2', sqrt(err_T2), 'rel_T_l2', sqrt(err_T2 / norm_T2), ...
    'err_phi_inf', err_phi_inf, 'err_T_inf', err_T_inf, ...
    'max_H_err', info.max_H_err, 'n_adapt', info.n_adapt, 'min_alpha_T', info.min_alpha_T);
fprintf('  %-24s: DOFs_avg=%7.1f, wall=%6.2fs, L2_phi=%.3e, L2_T=%.3e, relE=%.3e, |dr_tip|=%.3e\n', ...
    name, r.dofs_avg, r.wall_s, r.err_phi_l2, r.err_T_l2, r.rel_E_err, r.err_rtip);
end

function [a, b, Hbar] = project_analytic_loc(sp, phi_fn, T_fn, par)
Lx = sp.domain(2) - sp.domain(1);
Ly = sp.domain(4) - sp.domain(3);
lp_b = zeros(sp.nbroken, 1); lt_b = zeros(sp.nbroken, 1);
for g = 1:numel(sp.groups)
    gr = sp.groups{g};
    V = gr.ref.V; W2 = gr.W2; xq = gr.ref.xq;
    cids = gr.cids; nc = gr.nc;
    hx = Lx / 2^gr.lev; hy = Ly / 2^gr.lev;
    x0 = sp.domain(1) + sp.cells(cids, 2) * hx;
    y0 = sp.domain(3) + sp.cells(cids, 3) * hy;
    X = reshape(x0', 1, 1, nc) + (0.5 * hx) * (xq(:) + 1.0);
    Y = reshape(y0', 1, 1, nc) + (0.5 * hy) * (xq(:)' + 1.0);
    Xg = repmat(X, 1, gr.nq, 1); Yg = repmat(Y, gr.nq, 1, 1);
    lp = pagemtimes(pagemtimes(V', W2 .* phi_fn(Xg, Yg)), V);
    lt = pagemtimes(pagemtimes(V', W2 .* T_fn(Xg, Yg)), V);
    lp_b(gr.dofs) = reshape(lp, gr.np^2, nc);
    lt_b(gr.dofs) = reshape(lt, gr.np^2, nc);
end
a = sp.Mc \ (sp.J' * lp_b);
T_c = sp.Mc \ (sp.J' * lt_b);
T_mean = (sp.m_vec' * T_c) / sp.vol;
b = T_c - T_mean * sp.one_c;
ev = li2d_eval_operators(sp, a, b, 0.0, par, 'energy');
Hbar = T_mean - par.K * (ev.h_int / sp.vol);
end

function [r_tip, r_val] = measure_radii_local(sp, a)
phi_b = sp.J * a;
r_tip = find_zero_ray(sp, phi_b, 0.0);
r_val = find_zero_ray(sp, phi_b, pi / 4.0);
end

function r0 = find_zero_ray(sp, phi_b, ang)
ca = cos(ang); sa = sin(ang);
rmax = min(sp.domain(2) / max(ca, 1e-12), sp.domain(4) / max(sa, 1e-12)) * 0.999;
rs = linspace(0, rmax, 600)';
xs = rs * ca; ys = rs * sa;
vals = eval_pts(sp, phi_b, xs, ys);
idx = find(vals(1:end-1) >= 0 & vals(2:end) < 0, 1, 'first');
if isempty(idx), r0 = 0.0; else
    v1 = vals(idx); v2 = vals(idx+1);
    r0 = rs(idx) + (rs(idx+1) - rs(idx)) * v1 / (v1 - v2);
end
end

function vals = eval_pts(sp, phi_b, xs, ys)
Lx = sp.domain(2) - sp.domain(1);
Ly = sp.domain(4) - sp.domain(3);
vals = -ones(size(xs));
cells = sp.cells;
for c = 1:sp.nc
    lev = cells(c, 1); p = cells(c, 4); np = p + 1;
    hx = Lx / 2^lev; hy = Ly / 2^lev;
    x0 = sp.domain(1) + cells(c, 2)*hx; x1 = x0 + hx;
    y0 = sp.domain(3) + cells(c, 3)*hy; y1 = y0 + hy;
    in = (xs >= x0 - 1e-12) & (xs <= x1 + 1e-12) & (ys >= y0 - 1e-12) & (ys <= y1 + 1e-12);
    if ~any(in), continue; end
    xi = -1 + 2*(xs(in) - x0)/hx; et = -1 + 2*(ys(in) - y0)/hy;
    Ix = bary_loc(sp.refs{p}.xi, xi); Iy = bary_loc(sp.refs{p}.xi, et);
    U = reshape(phi_b(sp.offsets(c)+1:sp.offsets(c+1)), np, np);
    vals(in) = sum((Ix * U) .* Iy, 2);
end
end

function M = bary_loc(xs, xd)
ns = numel(xs); nd = numel(xd);
bw = ones(1, ns);
for i = 1:ns, bw(i) = 1.0 / prod(xs(i) - xs([1:i-1, i+1:ns])); end
M = zeros(nd, ns);
for i = 1:nd
    d = xd(i) - xs'; [md, idx] = min(abs(d));
    if md < 1e-14, M(i, idx) = 1.0;
    else, t = bw ./ d; M(i, :) = t / sum(t);
    end
end
end
