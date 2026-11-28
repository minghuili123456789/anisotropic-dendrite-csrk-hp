function exp2_2_sixfold_snowflake_2d(out_dir, run_uniform_baseline)
%EXP2_2_SIXFOLD_SNOWFLAKE_2D Example 2 (2D sixfold symmetry, m=6, sigma=0.04, mu_A=0.416, K=0.90):
% Homogeneous Neumann branching snowflake on Omega = [-pi, pi]^2 (exact symmetry quadrant [0, pi]^2)
% resolved by 2:1-balanced L7 Q3 hp-SEM + 5-stage CSRK.
%
% Reproduces Table 5 (m=6 row) and data for Figures 7-8.
% Usage:
%   exp2_2_sixfold_snowflake_2d()              % full run + matched uniform L7 Q3 timing baseline
%   exp2_2_sixfold_snowflake_2d([], false)     % skip uniform timing baseline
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

repo_root = fileparts(fileparts(mfilename('fullpath')));
run(fullfile(repo_root, 'setup_paths.m'));
if nargin < 1 || isempty(out_dir)
    out_dir = fullfile(repo_root, 'results', 'exp2_dendrites');
end
if nargin < 2 || isempty(run_uniform_baseline)
    run_uniform_baseline = true;
end
if ~exist(out_dir, 'dir'), mkdir(out_dir); end

par = struct('rho', 600.0, 'eps', 0.015, 'sigma', 0.04, 'm', 6, 'theta0', 0.5*pi, ...
             'lam', 360.0, 'D', 0.00225, 'K', 0.90);

cfg = struct('L', pi, 'quadrant', true, 'seed_mode', 'r2', 'R0', 2.7e-2, 'w0', 5.4e-3, 'T0', -0.55, ...
             'Lmin', 2, 'Lmax', 7, 'p_low', 1, 'p_mid', 2, 'p_high', 3, ...
             'halo_rings', 1, 'quad_extra', 0, ...
             'dt', 0.025, 'nsteps', 1500, 'adapt_every', 6, ...
             'snap_steps', [0, 200, 480, 760, 1000, 1200, 1360, 1500], 'tol', 1e-10);

%% 1. Initial 1,500 steps (k = 0.025) + continuation (k = 0.04) to absolute target 4,100 steps or r_tip >= 0.88*pi
exp2_dendrite_2d('exp2_m6_K09', par, cfg, out_dir);
res = continue_m6_to_tip(fullfile(out_dir, 'exp2_m6_K09_result.mat'), 4100, 0.04, 200, 0.88);

%% 2. Matched uniform L7 Q3 timing baseline (148,225 DOFs/quadrant, 3 steps)
if run_uniform_baseline
    fprintf('\n--- Running matched uniform L7 Q3 timing baseline for m=6 (3 steps) ---\n');
    n1 = 2^cfg.Lmax;
    [ix, iy] = ndgrid(0:n1-1, 0:n1-1);
    cells_u = [repmat(cfg.Lmax, n1^2, 1), ix(:), iy(:), repmat(cfg.p_high, n1^2, 1)];
    sp_u = quadtree_build_space(cells_u, [0, cfg.L, 0, cfg.L], 0, false);
    seed_phi = @(x,y) tanh((cfg.R0 - (x.^2 + y.^2)) / cfg.w0);
    seed_T   = @(x,y) cfg.T0 * 0.5 * (1.0 - seed_phi(x, y));
    rhs_p = zeros(sp_u.nbroken, 1); rhs_T = zeros(sp_u.nbroken, 1);
    gr = sp_u.groups{1}; V = gr.ref.V; W2 = gr.W2; xq = gr.ref.xq;
    for k = 1:gr.nc
        x = gr.xc0(k) + gr.Jx*(xq+1); y = gr.yc0(k) + gr.Jy*(xq+1);
        [XX, YY] = ndgrid(x, y);
        lp = V'*(W2.*seed_phi(XX,YY))*V; lT = V'*(W2.*seed_T(XX,YY))*V;
        rhs_p(gr.dofs(:,k)) = lp(:); rhs_T(gr.dofs(:,k)) = lT(:);
    end
    au = sp_u.Mc_chol \ (sp_u.J' * rhs_p);
    Tu = sp_u.Mc_chol \ (sp_u.J' * rhs_T);
    bu = Tu - ((sp_u.m_vec'*Tu)/sp_u.vol)*sp_u.one_c;
    evu = li2d_eval_operators(sp_u, au, bu, 0.0, par, 'energy');
    Hbu = (sp_u.m_vec'*Tu)/sp_u.vol - par.K*(evu.h_int/sp_u.vol);

    tab = csrk_tableau(); cu = struct();
    opts = struct('tol', 1e-10, 'max_newton', 20, 'pcg_tol', 1e-10, 'pcg_maxit', 80);
    tu = tic;
    for s = 1:3
        ts = tic;
        [au, bu, info_u, cu] = li2d_csrk_step(sp_u, au, bu, Hbu, cfg.dt, par, tab, cu, opts);
        fprintf('  [m6 unif L7 Q3] step %d/3: %.2f s | dE=%.3e | H_err=%.1e | res=%.1e\n', ...
            s, toc(ts), info_u.dE, info_u.H_err, info_u.max_stage_res);
    end
    unif_wall_3 = toc(tu);
    unif_bench = struct('nconf_unif', sp_u.nconf, 'nc_unif', sp_u.nc, 'wall_3_steps_s', unif_wall_3, ...
        'sec_per_step', unif_wall_3 / 3.0, 'hp_avg_sec_per_step', res.total_wall_s / (numel(res.hist.t) - 1));
    fprintf('m=6 Uniform L7 Q3: N=%d, %.2f s/step vs hp avg %.2f s/step (%.2fx speedup)\n', ...
        sp_u.nconf, unif_bench.sec_per_step, unif_bench.hp_avg_sec_per_step, ...
        unif_bench.sec_per_step / unif_bench.hp_avg_sec_per_step);
    save(fullfile(out_dir, 'exp2_m6_uniform_bench.mat'), 'unif_bench');
end
end

function res = continue_m6_to_tip(mat_path, target_steps, dt_new, snap_every, stop_frac)
S = load(mat_path);
res = S.res;
par = res.par; cfg = res.cfg_run; Hbar = res.Hbar;
tab = csrk_tableau();
h = res.hist;
last_snap = res.snapshots{end};
assert(last_snap.step == h.step(end) && abs(last_snap.t - h.t(end)) <= 1e-12 * max(1.0, abs(h.t(end))), ...
    '2D m=6 continuation checkpoint mismatch: last snapshot is step %d (t=%.6g) while history ends at step %d (t=%.6g).', ...
    last_snap.step, last_snap.t, h.step(end), h.t(end));

s0 = last_snap.step; t0 = last_snap.t; L = cfg.L;
rem_steps = target_steps - s0;
if rem_steps <= 0 || h.r_tip(end) >= stop_frac * L
    return;
end

sp = quadtree_build_space(last_snap.cells, last_snap.domain, cfg.quad_extra, true);
a  = sp.Mc_chol \ (sp.J' * (sp.Mb * last_snap.phi_b));
Tc = sp.Mc_chol \ (sp.J' * (sp.Mb * last_snap.T_b));
b  = Tc - ((sp.m_vec' * Tc) / sp.vol) * sp.one_c;

adapt_cfg = struct('Lmin', cfg.Lmin, 'Lmax', cfg.Lmax, ...
    'p_low', cfg.p_low, 'p_mid', cfg.p_mid, 'p_high', cfg.p_high, ...
    'band', [-0.98, 0.98], 'halo_rings', cfg.halo_rings, 'quad_extra', cfg.quad_extra);

cache = struct();
opts = struct('tol', cfg.tol, 'max_newton', 20, 'pcg_tol', 1e-10, 'pcg_maxit', 80);
n_prev = numel(h.step);
has_new_diag = isfield(h, 'step_retried') && isfield(h, 'adapt_rejected') && ...
               isfield(h, 'max_th_res') && isfield(h, 'H_err_tr');
if ~isfield(h, 'diag_logged'),    h.diag_logged    = repmat(has_new_diag, n_prev, 1); end
if ~isfield(h, 'step_retried'),   h.step_retried   = NaN(n_prev, 1); else, h.step_retried   = double(h.step_retried);   end
if ~isfield(h, 'adapt_rejected'), h.adapt_rejected = NaN(n_prev, 1); else, h.adapt_rejected = double(h.adapt_rejected); end
if ~isfield(h, 'max_th_res'),     h.max_th_res     = NaN(n_prev, 1); end
if ~isfield(h, 'H_err_tr'),       h.H_err_tr       = NaN(n_prev, 1); end
base_wall = res.total_wall_s; t_start = tic; t_adapt = res.adapt_wall_s;
adapt_every = max(4, min(cfg.adapt_every, 6));

for k = 1:rem_steps
    s = s0 + k;
    [a, b, info, cache] = li2d_csrk_step(sp, a, b, Hbar, dt_new, par, tab, cache, opts);
    assert(info.step_accepted, '2D m=6 CSRK continuation step %d failed acceptance gate.', s);
    t_cur = t0 + k * dt_new;

    did_adapt = false; adapt_rej = false; dE_tr = 0.0; alpha_T = 1.0; H_err_tr = 0.0;
    if mod(k, adapt_every) == 0 && k < rem_steps
        ta = tic;
        [sp_new, a_new, b_new, tr] = quadtree_adapt_hp(sp, a, b, Hbar, par, adapt_cfg);
        t_adapt = t_adapt + toc(ta);
        adapt_rej = isfield(tr, 'rejected') && tr.rejected;
        if tr.changed
            sp = sp_new; a = a_new; b = b_new; cache = struct();
            did_adapt = true; dE_tr = tr.dE_final; alpha_T = tr.alpha_T; H_err_tr = tr.H_err;
        end
    end

    ev_cur = li2d_eval_operators(sp, a, b, Hbar, par, 'energy');
    phi_b = sp.J * a;
    [rt, rv] = measure_radii_quad(sp, a, par.m, par.theta0);

    h.step(end+1,1) = s; h.t(end+1,1) = t_cur;
    h.E(end+1,1) = ev_cur.E_I; h.dE(end+1,1) = info.dE;
    h.H_err(end+1,1) = info.H_err; h.work_bound(end+1,1) = info.work_bound;
    h.max_res(end+1,1) = info.max_stage_res;
    th_r = 0.0; if isfield(info, 'max_th_res'), th_r = info.max_th_res; end
    h.diag_logged(end+1,1) = true;
    h.max_th_res(end+1,1) = th_r;
    h.step_retried(end+1,1) = double(isfield(info, 'retried') && info.retried);
    h.nc(end+1,1) = sp.nc; h.nconf(end+1,1) = sp.nconf;
    h.r_tip(end+1,1) = rt; h.r_val(end+1,1) = rv;
    h.phi_min(end+1,1) = min(phi_b); h.phi_max(end+1,1) = max(phi_b);
    h.wall_s(end+1,1) = base_wall + toc(t_start);
    h.adapted(end+1,1) = did_adapt; h.adapt_rejected(end+1,1) = double(adapt_rej);
    h.dE_tr(end+1,1) = dE_tr; h.alpha_T(end+1,1) = alpha_T; h.H_err_tr(end+1,1) = H_err_tr;

    if mod(k, snap_every) == 0
        Tc = b + ev_cur.M_T * sp.one_c;
        res.snapshots{end+1} = struct('step', s, 't', t_cur, 'cells', sp.cells, 'domain', sp.domain, ...
            'nc', sp.nc, 'nconf', sp.nconf, 'E_I', ev_cur.E_I, 'M_T', ev_cur.M_T, ...
            'phi_b', phi_b, 'T_b', sp.J * Tc, 'offsets', sp.offsets);
        res.hist = h; res.total_wall_s = base_wall + toc(t_start); res.adapt_wall_s = t_adapt;
        save(mat_path, 'res', '-v7.3');
    end

    if rt >= stop_frac * L
        break;
    end
end

if res.snapshots{end}.step ~= h.step(end)
    Tc = b + ev_cur.M_T * sp.one_c;
    res.snapshots{end+1} = struct('step', h.step(end), 't', h.t(end), 'cells', sp.cells, 'domain', sp.domain, ...
        'nc', sp.nc, 'nconf', sp.nconf, 'E_I', ev_cur.E_I, 'M_T', ev_cur.M_T, ...
        'phi_b', phi_b, 'T_b', sp.J * Tc, 'offsets', sp.offsets);
end

res.hist = h; res.total_wall_s = base_wall + toc(t_start); res.adapt_wall_s = t_adapt;
save(mat_path, 'res', '-v7.3');
end

function [r_tip, r_val] = measure_radii_quad(sp, a, m, theta0)
phi_b = sp.J * a;
kt = -4:4;
tt = theta0 + 2*pi*kt/m; tt = tt(tt >= -1e-12 & tt <= pi/2 + 1e-12);
tv = theta0 + (2*kt+1)*pi/m; tv = tv(tv >= -1e-12 & tv <= pi/2 + 1e-12);
r_tip = ray0_2d(sp, phi_b, min(max(tt(1), 0), pi/2));
r_val = ray0_2d(sp, phi_b, min(max(tv(1), 0), pi/2));
end

function r0 = ray0_2d(sp, phi_b, ang)
L = sp.domain(2);
rs = linspace(0.0, L*0.999, 400)';
vals = eval_pts_2d(sp, phi_b, rs*cos(ang), rs*sin(ang));
idx = find(vals(1:end-1) > 0 & vals(2:end) <= 0, 1, 'last');
if isempty(idx), r0 = 0.0; return; end
lo = rs(idx); hi = rs(idx+1);
for it = 1:25
    mid = 0.5*(lo+hi);
    if eval_pts_2d(sp, phi_b, mid*cos(ang), mid*sin(ang)) > 0, lo = mid; else, hi = mid; end
end
r0 = 0.5*(lo+hi);
end

function vals = eval_pts_2d(sp, field_b, xs, ys)
n = numel(xs); vals = zeros(n,1);
dom = sp.domain; Lx = dom(2)-dom(1); Ly = dom(4)-dom(3);
cells = sp.cells; hx = Lx./(2.^cells(:,1)); hy = Ly./(2.^cells(:,1));
cx0 = dom(1)+cells(:,2).*hx; cx1 = cx0+hx; cy0 = dom(3)+cells(:,3).*hy; cy1 = cy0+hy;
for k = 1:n
    c = find(xs(k)>=cx0-1e-13 & xs(k)<=cx1+1e-13 & ys(k)>=cy0-1e-13 & ys(k)<=cy1+1e-13, 1, 'first');
    if isempty(c), vals(k) = -1; continue; end
    p = cells(c,4); np = p+1; xi = sp.refs{p}.xi;
    wx = bary_r2(xi, -1+2*(xs(k)-cx0(c))/hx(c)); wy = bary_r2(xi, -1+2*(ys(k)-cy0(c))/hy(c));
    vals(k) = wx * reshape(field_b(sp.offsets(c)+1:sp.offsets(c+1)), np, np) * wy';
end
end

function w = bary_r2(xs, xd)
ns = numel(xs); bw = ones(1,ns);
for i=1:ns, bw(i)=1/prod(xs(i)-xs([1:i-1,i+1:ns])); end
d = xd - xs'; [md, idx] = min(abs(d));
if md < 1e-14, w = zeros(1,ns); w(idx) = 1; else, t = bw./d; w = t/sum(t); end
end
