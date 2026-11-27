function res = exp2_dendrite_2d(case_name, par, cfg_run, out_dir)
%EXP2_DENDRITE_2D Full 2D dendritic solidification with 2nd-order 5-stage CSRK +
% 2:1-balanced quadtree [-0.98, 0.98] moving-interface hp-refinement.
%
% Supports both m=4 and m=6 on full domain [-L, L]^2 (or quadrant [0, L]^2).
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

if ~exist(out_dir, 'dir'), mkdir(out_dir); end
tab = csrk_tableau();

L = cfg_run.L;
if isfield(cfg_run, 'quadrant') && cfg_run.quadrant
    dom = [0, L, 0, L];
else
    dom = [-L, L, -L, L];
end

% Smooth circular seed
R0 = cfg_run.R0;
w0 = cfg_run.w0;
T0_val = cfg_run.T0;
if isfield(cfg_run, 'seed_mode') && strcmp(cfg_run.seed_mode, 'r2')
    % Exact thesis-style r^2 tanh profile: tanh((r0 - (x^2+y^2)) / eps0)
    seed_phi = @(x,y) tanh((R0 - (x.^2 + y.^2)) / w0);
else
    seed_phi = @(x,y) tanh((R0 - sqrt(x.^2 + y.^2)) / (sqrt(2.0) * w0));
end
if isfield(cfg_run, 'T_mode') && strcmp(cfg_run.T_mode, 'step')
    seed_T = @(x,y) T0_val * double(seed_phi(x, y) <= 0);
else
    seed_T = @(x,y) T0_val * 0.5 * (1.0 - seed_phi(x, y));
end

% Build initial adapted 2:1-balanced quadtree on the seed
n_init = 2^cfg_run.Lmin;
[ix, iy] = ndgrid(0:n_init-1, 0:n_init-1);
cells0 = [repmat(cfg_run.Lmin, n_init^2, 1), ix(:), iy(:), repmat(cfg_run.p_low, n_init^2, 1)];
sp = quadtree_build_space(cells0, dom, cfg_run.quad_extra, false);
[a, b, Hbar] = project_analytic(sp, seed_phi, seed_T, par);

adapt_cfg = struct('Lmin', cfg_run.Lmin, 'Lmax', cfg_run.Lmax, ...
    'p_low', cfg_run.p_low, 'p_mid', cfg_run.p_mid, 'p_high', cfg_run.p_high, ...
    'band', [-0.98, 0.98], 'halo_rings', cfg_run.halo_rings, 'quad_extra', cfg_run.quad_extra);

% Iteratively refine initial mesh around seed interface and re-project analytic seed exactly
for rep = 1:(cfg_run.Lmax - cfg_run.Lmin + 2)
    [sp_try, ~, ~, tr] = quadtree_adapt_hp(sp, a, b, Hbar, par, adapt_cfg);
    if ~tr.changed, break; end
    sp = sp_try;
    [a, b, Hbar] = project_analytic(sp, seed_phi, seed_T, par);
end
sp = quadtree_build_space(sp.cells, dom, cfg_run.quad_extra, true);
[a, b, Hbar] = project_analytic(sp, seed_phi, seed_T, par);

ev0 = li2d_eval_operators(sp, a, b, Hbar, par, 'energy');
n_unif_dofs = (cfg_run.p_high * 2^cfg_run.Lmax + 1)^2;
fprintf('=== [%s] Init: nc=%d, nconf=%d (uniform L%d Q%d = %d, %.2fx fewer DOFs), E0=%.6f, max_jump=%.2e ===\n', ...
    case_name, sp.nc, sp.nconf, cfg_run.Lmax, cfg_run.p_high, n_unif_dofs, n_unif_dofs/sp.nconf, ev0.E_I, sp.max_jump);

% Time stepping loop
dt = cfg_run.dt;
nsteps = cfg_run.nsteps;
adapt_every = cfg_run.adapt_every;
snap_steps = unique([0, cfg_run.snap_steps, nsteps]);

hist = struct('step', zeros(nsteps+1,1), 't', zeros(nsteps+1,1), ...
    'E', zeros(nsteps+1,1), 'dE', zeros(nsteps+1,1), 'H_err', zeros(nsteps+1,1), ...
    'work_bound', zeros(nsteps+1,1), 'max_res', zeros(nsteps+1,1), ...
    'nc', zeros(nsteps+1,1), 'nconf', zeros(nsteps+1,1), ...
    'r_tip', zeros(nsteps+1,1), 'r_val', zeros(nsteps+1,1), ...
    'phi_min', zeros(nsteps+1,1), 'phi_max', zeros(nsteps+1,1), ...
    'wall_s', zeros(nsteps+1,1), 'adapted', false(nsteps+1,1), ...
    'dE_tr', zeros(nsteps+1,1), 'alpha_T', ones(nsteps+1,1));

[rt0, rv0] = measure_radii_2d(sp, a, par.m, par.theta0);
phi_b0 = sp.J * a;
hist.step(1) = 0; hist.t(1) = 0; hist.E(1) = ev0.E_I;
hist.nc(1) = sp.nc; hist.nconf(1) = sp.nconf;
hist.r_tip(1) = rt0; hist.r_val(1) = rv0;
hist.phi_min(1) = min(phi_b0); hist.phi_max(1) = max(phi_b0);

snapshots = {};
if ismember(0, snap_steps)
    snapshots{end+1} = pack_snapshot(0, 0.0, sp, a, b, Hbar, par);
end

cache = struct();
opts = struct('tol', cfg_run.tol, 'max_newton', 20, 'pcg_tol', 1e-10, 'pcg_maxit', 80);
t_start = tic;
t_adapt_total = 0.0;

for s = 1:nsteps
    ts = tic;
    [a_try, b_try, info, cache] = li2d_csrk_step(sp, a, b, Hbar, dt, par, tab, cache, opts);
    if ~info.step_accepted
        % Fallback: two certified half-steps if full step fails convergence/energy/enthalpy gate
        cache_sub = struct();
        [a_h, b_h, info1, cache_sub] = li2d_csrk_step(sp, a, b, Hbar, 0.5*dt, par, tab, cache_sub, opts);
        [a_try, b_try, info2, ~] = li2d_csrk_step(sp, a_h, b_h, Hbar, 0.5*dt, par, tab, cache_sub, opts);
        assert(info1.step_accepted && info2.step_accepted, ...
            '2D CSRK step %d failed acceptance gate even after half-stepping.', s);
        info = info2;
        info.E0 = info1.E0;
        info.dE = info2.E1 - info1.E0;
        info.H_err = max(info1.H_err, info2.H_err);
        info.max_stage_res = max(info1.max_stage_res, info2.max_stage_res);
        info.work_bound = info1.work_bound + info2.work_bound;
    end
    a = a_try; b = b_try;
    step_wall = toc(ts);

    t_cur = s * dt;
    dE_tr = 0.0; alpha_T = 1.0; did_adapt = false;
    if adapt_every > 0 && mod(s, adapt_every) == 0 && s < nsteps
        ta = tic;
        [sp_new, a_new, b_new, tr] = quadtree_adapt_hp(sp, a, b, Hbar, par, adapt_cfg);
        t_adapt_total = t_adapt_total + toc(ta);
        if tr.changed
            sp = sp_new; a = a_new; b = b_new;
            cache = struct(); % reset Cholesky cache for new mesh
            did_adapt = true;
            dE_tr = tr.dE_final;
            alpha_T = tr.alpha_T;
        end
    end

    ev_cur = li2d_eval_operators(sp, a, b, Hbar, par, 'energy');
    phi_b = sp.J * a;
    [rt, rv] = measure_radii_2d(sp, a, par.m, par.theta0);

    idx = s + 1;
    hist.step(idx) = s; hist.t(idx) = t_cur;
    hist.E(idx) = ev_cur.E_I; hist.dE(idx) = info.dE;
    hist.H_err(idx) = info.H_err; hist.work_bound(idx) = info.work_bound;
    hist.max_res(idx) = info.max_stage_res;
    hist.nc(idx) = sp.nc; hist.nconf(idx) = sp.nconf;
    hist.r_tip(idx) = rt; hist.r_val(idx) = rv;
    hist.phi_min(idx) = min(phi_b); hist.phi_max(idx) = max(phi_b);
    hist.wall_s(idx) = toc(t_start);
    hist.adapted(idx) = did_adapt; hist.dE_tr(idx) = dE_tr; hist.alpha_T(idx) = alpha_T;

    if ismember(s, snap_steps)
        snapshots{end+1} = pack_snapshot(s, t_cur, sp, a, b, Hbar, par); %#ok<AGROW>
    end

    if mod(s, max(1, floor(nsteps/20))) == 0 || s == 1 || s == nsteps || did_adapt
        fprintf('  [%s] step %4d/%d t=%.4f | E=%.5f (dE=%.2e) | H_err=%.1e | nc=%4d N=%5d (%.1fx) | r_tip=%.4f r_val=%.4f (%.2f) | res=%.1e | %.2fs\n', ...
            case_name, s, nsteps, t_cur, ev_cur.E_I, info.dE, info.H_err, sp.nc, sp.nconf, n_unif_dofs/sp.nconf, ...
            rt, rv, rt/max(rv,1e-9), info.max_stage_res, step_wall);
    end

    % Stop safely if tip approaches outer boundary (within 0.08*L)
    if rt > 0.90 * L
        fprintf('  [%s] Tip reached %.4f (> 0.90*L); stopping cleanly at step %d.\n', case_name, rt, s);
        if ~ismember(s, snap_steps)
            snapshots{end+1} = pack_snapshot(s, t_cur, sp, a, b, Hbar, par); %#ok<AGROW>
        end
        % Truncate hist
        flds = fieldnames(hist);
        for fi = 1:numel(flds)
            hist.(flds{fi}) = hist.(flds{fi})(1:idx);
        end
        break;
    end
end

total_wall = toc(t_start);
fprintf('=== [%s] DONE in %.2f s (adapt %.2f s). Final r_tip=%.4f, r_val=%.4f, ratio=%.3f, E: %.4f -> %.4f ===\n', ...
    case_name, total_wall, t_adapt_total, hist.r_tip(end), hist.r_val(end), ...
    hist.r_tip(end)/max(hist.r_val(end),1e-9), hist.E(1), hist.E(end));

res = struct('case_name', case_name, 'par', par, 'cfg_run', cfg_run, 'Hbar', Hbar, ...
    'n_unif_dofs', n_unif_dofs, 'total_wall_s', total_wall, 'adapt_wall_s', t_adapt_total, ...
    'hist', hist, 'snapshots', {snapshots});
save(fullfile(out_dir, [case_name, '_result.mat']), 'res', '-v7.3');
end

function snap = pack_snapshot(step, t, sp, a, b, Hbar, par)
ev = li2d_eval_operators(sp, a, b, Hbar, par, 'energy');
T_c = b + ev.M_T * sp.one_c;
snap = struct('step', step, 't', t, 'cells', sp.cells, 'domain', sp.domain, ...
    'nc', sp.nc, 'nconf', sp.nconf, 'E_I', ev.E_I, 'M_T', ev.M_T, ...
    'phi_b', sp.J * a, 'T_b', sp.J * T_c, 'offsets', sp.offsets);
end

function [r_tip, r_val] = measure_radii_2d(sp, a, m, theta0)
% Measure outermost phi=0 intersection along a crystal tip ray and valley ray inside sp.domain
phi_b = sp.J * a;
if sp.domain(1) >= 0 && sp.domain(3) >= 0
    % Find tip (cos(m*(th-theta0))=+1) and valley (=-1) angles in [0, pi/2]
    k_tip = -4:4;
    th_tips = theta0 + 2*pi*k_tip / m;
    th_tips = th_tips(th_tips >= -1e-12 & th_tips <= pi/2 + 1e-12);
    th_tip = min(max(th_tips(1), 0.0), pi/2);
    th_vals = theta0 + (2*k_tip + 1)*pi / m;
    th_vals = th_vals(th_vals >= -1e-12 & th_vals <= pi/2 + 1e-12);
    th_val = min(max(th_vals(1), 0.0), pi/2);
else
    th_tip = theta0;
    th_val = theta0 + pi / m;
end
r_tip = ray_zero_2d(sp, phi_b, th_tip);
r_val = ray_zero_2d(sp, phi_b, th_val);
end

function r0 = ray_zero_2d(sp, phi_b, ang)
L = sp.domain(2);
nr = 400;
rs = linspace(0.0, L * 0.999, nr)';
xs = rs * cos(ang);
ys = rs * sin(ang);
vals = eval_field_points_2d(sp, phi_b, xs, ys);
% Find outermost sign change from >0 to <=0
idx = find(vals(1:end-1) > 0 & vals(2:end) <= 0, 1, 'last');
if isempty(idx)
    r0 = 0.0;
    return;
end
% Refine by bisection
r_lo = rs(idx); r_hi = rs(idx+1);
for it = 1:25
    r_mid = 0.5 * (r_lo + r_hi);
    v_mid = eval_field_points_2d(sp, phi_b, r_mid * cos(ang), r_mid * sin(ang));
    if v_mid > 0, r_lo = r_mid; else, r_hi = r_mid; end
end
r0 = 0.5 * (r_lo + r_hi);
end

function vals = eval_field_points_2d(sp, field_b, xs, ys)
n = numel(xs);
vals = zeros(n, 1);
dom = sp.domain;
Lx = dom(2) - dom(1); Ly = dom(4) - dom(3);
cells = sp.cells;
hx = Lx ./ (2.^cells(:, 1));
hy = Ly ./ (2.^cells(:, 1));
cx0 = dom(1) + cells(:, 2) .* hx; cx1 = cx0 + hx;
cy0 = dom(3) + cells(:, 3) .* hy; cy1 = cy0 + hy;

for k = 1:n
    x = xs(k); y = ys(k);
    c = find(x >= cx0 - 1e-13 & x <= cx1 + 1e-13 & y >= cy0 - 1e-13 & y <= cy1 + 1e-13, 1, 'first');
    if isempty(c), vals(k) = -1.0; continue; end
    p = cells(c, 4); np = p + 1;
    xi = -1 + 2 * (x - cx0(c)) / hx(c);
    et = -1 + 2 * (y - cy0(c)) / hy(c);
    wx = bary_row_local(sp.refs{p}.xi, xi);
    wy = bary_row_local(sp.refs{p}.xi, et);
    U = reshape(field_b(sp.offsets(c)+1 : sp.offsets(c+1)), np, np);
    vals(k) = wx * U * wy';
end
end

function w = bary_row_local(x_src, x_dst)
ns = numel(x_src);
bw = ones(1, ns);
for i = 1:ns
    bw(i) = 1.0 / prod(x_src(i) - x_src([1:i-1, i+1:ns]));
end
d = x_dst - x_src';
[md, idx] = min(abs(d));
if md < 1e-14
    w = zeros(1, ns); w(idx) = 1.0;
else
    t = bw ./ d; w = t / sum(t);
end
end

function [a, b, Hbar] = project_analytic(sp, phi_fn, T_fn, par)
rhs_p = zeros(sp.nbroken, 1);
rhs_T = zeros(sp.nbroken, 1);
for g = 1:numel(sp.groups)
    gr = sp.groups{g};
    V = gr.ref.V; W2 = gr.W2; xq = gr.ref.xq;
    for k = 1:gr.nc
        x = gr.xc0(k) + gr.Jx * (xq + 1.0);
        y = gr.yc0(k) + gr.Jy * (xq + 1.0);
        [XX, YY] = ndgrid(x, y);
        lp = V' * (W2 .* phi_fn(XX, YY)) * V;
        lT = V' * (W2 .* T_fn(XX, YY)) * V;
        rhs_p(gr.dofs(:, k)) = lp(:);
        rhs_T(gr.dofs(:, k)) = lT(:);
    end
end
a = sp.Mc_chol \ (sp.J' * rhs_p);
T_c = sp.Mc_chol \ (sp.J' * rhs_T);
T_mean = (sp.m_vec' * T_c) / sp.vol;
b = T_c - T_mean * sp.one_c;
ev = li2d_eval_operators(sp, a, b, 0.0, par, 'energy');
Hbar = T_mean - par.K * (ev.h_int / sp.vol);
end
