function res = exp3_dendrite_3d(case_name, par, cfg_run, out_dir)
%EXP3_DENDRITE_3D Full 3D cubic-anisotropy dendritic growth on 1/8 octant [0, L]^3
% (exact homogeneous Neumann symmetry of [-L, L]^3) with 2:1-balanced octree [-0.98, 0.98]
% hp-refinement and 2nd-order 5-stage CSRK.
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

if nargin < 1, case_name = 'exp3_cubic3d_hp'; end
if nargin < 2
    par = struct('rho', 1000.0, 'eps', 0.025, 'delta', 0.06, 'lam', 400.0, 'D', 0.0025, 'K', 1.0);
end
if nargin < 3
    cfg_run = struct('L', 1.5, 'R0', 0.18, 'w0', 0.025, 'T0', -0.58, ...
                     'Lmin', 1, 'Lmax', 4, 'p_low', 1, 'p_mid', 2, 'p_high', 3, ...
                     'halo_rings', 1, 'quad_extra', 0, ...
                     'dt', 0.25, 'nsteps', 320, 'adapt_every', 10, ...
                     'snap_steps', [0, 40, 100, 160, 240, 320], 'tol', 1e-10);
end
if nargin < 4, out_dir = 'results_exp3'; end
if ~exist(out_dir, 'dir'), mkdir(out_dir); end

tab = csrk_tableau();
L = cfg_run.L;
dom = [0, L, 0, L, 0, L];

if isfield(cfg_run, 'seed_mode') && strcmp(cfg_run.seed_mode, 'r2')
    seed_phi = @(x,y,z) tanh((cfg_run.R0 - (x.^2 + y.^2 + z.^2)) / cfg_run.w0);
else
    seed_phi = @(x,y,z) tanh((cfg_run.R0 - sqrt(x.^2 + y.^2 + z.^2)) / (sqrt(2.0)*cfg_run.w0));
end
seed_T = @(x,y,z) cfg_run.T0 * 0.5 * (1.0 - seed_phi(x,y,z));

n_init = 2^cfg_run.Lmin;
[ix, iy, iz] = ndgrid(0:n_init-1, 0:n_init-1, 0:n_init-1);
cells0 = [repmat(cfg_run.Lmin, n_init^3, 1), ix(:), iy(:), iz(:), repmat(cfg_run.p_low, n_init^3, 1)];
% Analytically pre-refine cells near the initial seed so tiny seeds (e.g., R0=0.16 in [0,pi]^3) are never missed on coarse Lmin!
if isfield(cfg_run, 'seed_mode') && strcmp(cfg_run.seed_mode, 'r2')
    R_eff = sqrt(cfg_run.R0);
    w_eff = max(cfg_run.w0 / max(2.0 * R_eff, 1e-6), par.eps);
else
    R_eff = cfg_run.R0;
    w_eff = max(cfg_run.w0, par.eps);
end
r_probe = R_eff + 5.0 * w_eff;
for lev_cur = cfg_run.Lmin:(cfg_run.Lmax - 1)
    new_c = zeros(0, 5);
    for c = 1:size(cells0, 1)
        lv = cells0(c, 1);
        if lv == lev_cur
            h = L / 2^lv;
            x0 = cells0(c, 2)*h; y0 = cells0(c, 3)*h; z0 = cells0(c, 4)*h;
            % Distance from origin to cell box [x0,x0+h]x[y0,y0+h]x[z0,z0+h]
            dmin = sqrt(x0^2 + y0^2 + z0^2);
            dmax = sqrt((x0+h)^2 + (y0+h)^2 + (z0+h)^2);
            if dmin <= r_probe && dmax >= max(0.0, R_eff - 5.0*w_eff)
                for ox = 0:1, for oy = 0:1, for oz = 0:1
                    new_c(end+1, :) = [lv+1, 2*cells0(c,2)+ox, 2*cells0(c,3)+oy, 2*cells0(c,4)+oz, cfg_run.p_high]; %#ok<AGROW>
                end, end, end
                continue;
            end
        end
        new_c(end+1, :) = cells0(c, :); %#ok<AGROW>
    end
    cells0 = new_c;
end
% Enforce 2:1 balance on pre-refined seed octree before building space
while true
    to_split = false(size(cells0, 1), 1);
    lvs = cells0(:, 1); maxL = max(lvs);
    for c = 1:size(cells0, 1)
        lv = lvs(c);
        if lv >= maxL - 1, continue; end
        s = 2^(maxL - lv);
        x0 = cells0(c,2)*s; x1 = x0 + s;
        y0 = cells0(c,3)*s; y1 = y0 + s;
        z0 = cells0(c,4)*s; z1 = z0 + s;
        fine = find(lvs >= lv + 2);
        if isempty(fine), continue; end
        sf = 2.^(maxL - lvs(fine));
        fx0 = cells0(fine,2).*sf; fx1 = fx0 + sf;
        fy0 = cells0(fine,3).*sf; fy1 = fy0 + sf;
        fz0 = cells0(fine,4).*sf; fz1 = fz0 + sf;
        touch = (fx0 <= x1) & (fx1 >= x0) & (fy0 <= y1) & (fy1 >= y0) & (fz0 <= z1) & (fz1 >= z0);
        if any(touch), to_split(c) = true; end
    end
    if ~any(to_split), break; end
    nc_bal = zeros(0, 5);
    for c = 1:size(cells0, 1)
        if to_split(c)
            lv = cells0(c,1);
            for ox = 0:1, for oy = 0:1, for oz = 0:1
                nc_bal(end+1, :) = [lv+1, 2*cells0(c,2)+ox, 2*cells0(c,3)+oy, 2*cells0(c,4)+oz, cfg_run.p_low]; %#ok<AGROW>
            end, end, end
        else
            nc_bal(end+1, :) = cells0(c, :); %#ok<AGROW>
        end
    end
    cells0 = nc_bal;
end
sp = octree_build_space(cells0, dom, cfg_run.quad_extra, false);
[a, b, Hbar] = project_analytic_3d(sp, seed_phi, seed_T, par);

adapt_cfg = struct('Lmin', cfg_run.Lmin, 'Lmax', cfg_run.Lmax, ...
    'p_low', cfg_run.p_low, 'p_mid', cfg_run.p_mid, 'p_high', cfg_run.p_high, ...
    'band', [-0.98, 0.98], 'halo_rings', cfg_run.halo_rings, 'quad_extra', cfg_run.quad_extra);

for rep = 1:(cfg_run.Lmax - cfg_run.Lmin + 2)
    [sp_try, ~, ~, tr] = octree_adapt_hp(sp, a, b, Hbar, par, adapt_cfg);
    if ~tr.changed, break; end
    sp = sp_try;
    [a, b, Hbar] = project_analytic_3d(sp, seed_phi, seed_T, par);
end
sp = octree_build_space(sp.cells, dom, cfg_run.quad_extra, true);
[a, b, Hbar] = project_analytic_3d(sp, seed_phi, seed_T, par);

ev0 = li3d_eval_operators(sp, a, b, Hbar, par, 'energy');
n_unif_dofs = (cfg_run.p_high * 2^cfg_run.Lmax + 1)^3;
fprintf('=== [%s] Init 3D: nc=%d, nconf=%d (uniform L%d Q%d = %d, %.1fx fewer DOFs), E0=%.6f, max_jump=%.2e ===\n', ...
    case_name, sp.nc, sp.nconf, cfg_run.Lmax, cfg_run.p_high, n_unif_dofs, n_unif_dofs/sp.nconf, ev0.E_I, sp.max_jump);

dt = cfg_run.dt; nsteps = cfg_run.nsteps; adapt_every = cfg_run.adapt_every;
snap_steps = unique([0, cfg_run.snap_steps, nsteps]);

hist = struct('step', zeros(nsteps+1,1), 't', zeros(nsteps+1,1), ...
    'E', zeros(nsteps+1,1), 'dE', zeros(nsteps+1,1), 'H_err', zeros(nsteps+1,1), ...
    'work_bound', zeros(nsteps+1,1), 'max_res', zeros(nsteps+1,1), ...
    'nc', zeros(nsteps+1,1), 'nconf', zeros(nsteps+1,1), ...
    'r_ax', zeros(nsteps+1,1), 'r_diag', zeros(nsteps+1,1), ...
    'wall_s', zeros(nsteps+1,1), 'adapted', false(nsteps+1,1), ...
    'dE_tr', zeros(nsteps+1,1), 'alpha_T', ones(nsteps+1,1));

[ra0, rd0] = measure_radii_3d(sp, a);
hist.step(1) = 0; hist.t(1) = 0; hist.E(1) = ev0.E_I;
hist.nc(1) = sp.nc; hist.nconf(1) = sp.nconf;
hist.r_ax(1) = ra0; hist.r_diag(1) = rd0;

snapshots = {};
if ismember(0, snap_steps)
    snapshots{end+1} = pack_snap_3d(0, 0.0, sp, a, b, Hbar, par);
end

cache = struct();
opts = struct('tol', cfg_run.tol, 'max_newton', 20, 'pcg_tol', 1e-9, 'pcg_maxit', 120);
t_start = tic; t_adapt = 0.0;

for s = 1:nsteps
    ts = tic;
    [a_try, b_try, info, cache] = li3d_csrk_step(sp, a, b, Hbar, dt, par, tab, cache, opts);
    if ~info.step_accepted
        % Fallback: two certified half-steps if full step fails convergence/energy/enthalpy gate
        cache_sub = struct();
        [a_h, b_h, info1, cache_sub] = li3d_csrk_step(sp, a, b, Hbar, 0.5*dt, par, tab, cache_sub, opts);
        [a_try, b_try, info2, ~] = li3d_csrk_step(sp, a_h, b_h, Hbar, 0.5*dt, par, tab, cache_sub, opts);
        assert(info1.step_accepted && info2.step_accepted, ...
            '3D CSRK step %d failed acceptance gate even after half-stepping.', s);
        info = info2;
        info.E0 = info1.E0;
        info.dE = info2.E1 - info1.E0;
        info.H_err = max(info1.H_err, info2.H_err);
        info.max_stage_res = max(info1.max_stage_res, info2.max_stage_res);
        info.work_bound = info1.work_bound + info2.work_bound;
    end
    a = a_try; b = b_try;
    sw = toc(ts);
    t_cur = s * dt;

    did_adapt = false; dE_tr = 0.0; alpha_T = 1.0;
    if adapt_every > 0 && mod(s, adapt_every) == 0 && s < nsteps
        ta = tic;
        [sp_new, a_new, b_new, tr] = octree_adapt_hp(sp, a, b, Hbar, par, adapt_cfg);
        t_adapt = t_adapt + toc(ta);
        if tr.changed
            sp = sp_new; a = a_new; b = b_new;
            cache = struct();
            did_adapt = true; dE_tr = tr.dE_final; alpha_T = tr.alpha_T;
        end
    end

    ev_cur = li3d_eval_operators(sp, a, b, Hbar, par, 'energy');
    [ra, rd] = measure_radii_3d(sp, a);
    idx = s + 1;
    hist.step(idx) = s; hist.t(idx) = t_cur; hist.E(idx) = ev_cur.E_I; hist.dE(idx) = info.dE;
    hist.H_err(idx) = info.H_err; hist.work_bound(idx) = info.work_bound; hist.max_res(idx) = info.max_stage_res;
    hist.nc(idx) = sp.nc; hist.nconf(idx) = sp.nconf;
    hist.r_ax(idx) = ra; hist.r_diag(idx) = rd;
    hist.wall_s(idx) = toc(t_start); hist.adapted(idx) = did_adapt;
    hist.dE_tr(idx) = dE_tr; hist.alpha_T(idx) = alpha_T;

    if ismember(s, snap_steps)
        snapshots{end+1} = pack_snap_3d(s, t_cur, sp, a, b, Hbar, par); %#ok<AGROW>
    end

    if mod(s, 5) == 0 || s == 1 || s == nsteps || did_adapt
        fprintf('  [%s] step %3d/%d t=%.2f | E=%.4f (dE=%.2e) | H_err=%.1e | nc=%4d N=%5d (%.1fx) | r_ax=%.4f r_d=%.4f (%.2f) | res=%.1e | %.2fs\n', ...
            case_name, s, nsteps, t_cur, ev_cur.E_I, info.dE, info.H_err, sp.nc, sp.nconf, n_unif_dofs/sp.nconf, ...
            ra, rd, ra/max(rd,1e-9), info.max_stage_res, sw);
    end

    if ra > 0.88 * L
        fprintf('  [%s] Axial tip reached %.4f (>0.88*L); stopping cleanly at step %d.\n', case_name, ra, s);
        if ~ismember(s, snap_steps)
            snapshots{end+1} = pack_snap_3d(s, t_cur, sp, a, b, Hbar, par); %#ok<AGROW>
        end
        flds = fieldnames(hist);
        for fi = 1:numel(flds), hist.(flds{fi}) = hist.(flds{fi})(1:idx); end
        break;
    end
end

total_wall = toc(t_start);
fprintf('=== [%s] DONE 3D in %.2f s (adapt %.2f s). r_ax=%.4f, r_diag=%.4f, ratio=%.3f ===\n', ...
    case_name, total_wall, t_adapt, hist.r_ax(end), hist.r_diag(end), hist.r_ax(end)/max(hist.r_diag(end),1e-9));

res = struct('case_name', case_name, 'par', par, 'cfg_run', cfg_run, 'Hbar', Hbar, ...
    'n_unif_dofs', n_unif_dofs, 'total_wall_s', total_wall, 'adapt_wall_s', t_adapt, ...
    'hist', hist, 'snapshots', {snapshots});
save(fullfile(out_dir, [case_name, '_result.mat']), 'res', '-v7.3');
end

function snap = pack_snap_3d(step, t, sp, a, b, Hbar, par)
ev = li3d_eval_operators(sp, a, b, Hbar, par, 'energy');
Tc = b + ev.M_T * sp.one_c;
% Also sample phi on a regular 81^3 octant grid (161^3 full cube) for ultra-clean smooth 3D isosurface rendering
L = sp.domain(2);
ng = 81;
grid_1d = linspace(0, L, ng)';
phi_grid = sample_octree_grid_3d(sp, sp.J * a, grid_1d);
snap = struct('step', step, 't', t, 'cells', sp.cells, 'domain', sp.domain, ...
    'nc', sp.nc, 'nconf', sp.nconf, 'E_I', ev.E_I, 'M_T', ev.M_T, ...
    'phi_b', sp.J * a, 'T_b', sp.J * Tc, 'offsets', sp.offsets, ...
    'grid_1d', grid_1d, 'phi_grid', single(phi_grid));
end

function G = sample_octree_grid_3d(sp, field_b, g1d)
ng = numel(g1d);
G = zeros(ng, ng, ng);
dom = sp.domain;
Lx = dom(2)-dom(1); Ly = dom(4)-dom(3); Lz = dom(6)-dom(5);
cells = sp.cells;
for c = 1:sp.nc
    lev = cells(c,1); p = cells(c,5); np = p + 1;
    hx = Lx / 2^lev; hy = Ly / 2^lev; hz = Lz / 2^lev;
    x0 = dom(1) + cells(c,2)*hx; x1 = x0 + hx;
    y0 = dom(3) + cells(c,3)*hy; y1 = y0 + hy;
    z0 = dom(5) + cells(c,4)*hz; z1 = z0 + hz;
    ix = find(g1d >= x0 - 1e-13 & g1d <= x1 + 1e-13);
    iy = find(g1d >= y0 - 1e-13 & g1d <= y1 + 1e-13);
    iz = find(g1d >= z0 - 1e-13 & g1d <= z1 + 1e-13);
    if isempty(ix) || isempty(iy) || isempty(iz), continue; end
    xi_x = -1 + 2*(g1d(ix) - x0)/hx;
    xi_y = -1 + 2*(g1d(iy) - y0)/hy;
    xi_z = -1 + 2*(g1d(iz) - z0)/hz;
    xi_p = sp.refs{p}.xi;
    Mx = bary_m3(xi_p, xi_x); My = bary_m3(xi_p, xi_y); Mz = bary_m3(xi_p, xi_z);
    U = reshape(field_b(sp.offsets(c)+1 : sp.offsets(c+1)), np, np, np);
    G(ix, iy, iz) = t3_proj(U, Mx, My, Mz);
end
end

function [r_ax, r_diag] = measure_radii_3d(sp, a)
phi_b = sp.J * a;
r_ax   = ray_zero_3d(sp, phi_b, [1, 0, 0]);
r_diag = ray_zero_3d(sp, phi_b, [1, 1, 1] / sqrt(3));
end

function r0 = ray_zero_3d(sp, phi_b, dir_vec)
L = sp.domain(2);
rmax = L / max(dir_vec) * 0.999;
rs = linspace(0, rmax, 300)';
vals = eval_pts_3d(sp, phi_b, rs*dir_vec(1), rs*dir_vec(2), rs*dir_vec(3));
idx = find(vals(1:end-1) > 0 & vals(2:end) <= 0, 1, 'last');
if isempty(idx), r0 = 0.0; return; end
r_lo = rs(idx); r_hi = rs(idx+1);
for it = 1:25
    rm = 0.5*(r_lo + r_hi);
    if eval_pts_3d(sp, phi_b, rm*dir_vec(1), rm*dir_vec(2), rm*dir_vec(3)) > 0
        r_lo = rm;
    else
        r_hi = rm;
    end
end
r0 = 0.5*(r_lo + r_hi);
end

function vals = eval_pts_3d(sp, field_b, xs, ys, zs)
n = numel(xs); vals = zeros(n, 1);
dom = sp.domain;
Lx = dom(2)-dom(1); Ly = dom(4)-dom(3); Lz = dom(6)-dom(5);
cells = sp.cells;
hx = Lx ./ (2.^cells(:,1)); hy = Ly ./ (2.^cells(:,1)); hz = Lz ./ (2.^cells(:,1));
cx0 = dom(1) + cells(:,2).*hx; cx1 = cx0 + hx;
cy0 = dom(3) + cells(:,3).*hy; cy1 = cy0 + hy;
cz0 = dom(5) + cells(:,4).*hz; cz1 = cz0 + hz;
for k = 1:n
    c = find(xs(k)>=cx0-1e-13 & xs(k)<=cx1+1e-13 & ys(k)>=cy0-1e-13 & ys(k)<=cy1+1e-13 & zs(k)>=cz0-1e-13 & zs(k)<=cz1+1e-13, 1, 'first');
    if isempty(c), vals(k) = -1.0; continue; end
    p = cells(c,5); np = p+1; xi = sp.refs{p}.xi;
    wx = bary_m3(xi, -1 + 2*(xs(k)-cx0(c))/hx(c));
    wy = bary_m3(xi, -1 + 2*(ys(k)-cy0(c))/hy(c));
    wz = bary_m3(xi, -1 + 2*(zs(k)-cz0(c))/hz(c));
    U = reshape(field_b(sp.offsets(c)+1 : sp.offsets(c+1)), np, np, np);
    vals(k) = t3_proj(U, wx, wy, wz);
end
end

function [a, b, Hbar] = project_analytic_3d(sp, phi_fn, T_fn, par)
rhs_p = zeros(sp.nbroken, 1); rhs_T = zeros(sp.nbroken, 1);
for g = 1:numel(sp.groups)
    gr = sp.groups{g}; V = gr.ref.V; W3 = gr.W3; xq = gr.ref.xq;
    for k = 1:gr.nc
        x = gr.xc0(k) + gr.Jx*(xq+1); y = gr.yc0(k) + gr.Jy*(xq+1); z = gr.zc0(k) + gr.Jz*(xq+1);
        [XX, YY, ZZ] = ndgrid(x, y, z);
        lp = t3_proj(W3 .* phi_fn(XX,YY,ZZ), V', V', V');
        lT = t3_proj(W3 .* T_fn(XX,YY,ZZ),   V', V', V');
        rhs_p(gr.dofs(:, k)) = lp(:); rhs_T(gr.dofs(:, k)) = lT(:);
    end
end
a = sp.Mc_chol \ (sp.J' * rhs_p);
Tc = sp.Mc_chol \ (sp.J' * rhs_T);
Tm = (sp.m_vec' * Tc) / sp.vol;
b = Tc - Tm * sp.one_c;
ev = li3d_eval_operators(sp, a, b, 0.0, par, 'energy');
Hbar = Tm - par.K * (ev.h_int / sp.vol);
end

function Y = t3_proj(X, Ax, Ay, Az)
[nx, ny, nz] = size(X); mx = size(Ax,1); my = size(Ay,1); mz = size(Az,1);
T1 = reshape(Ax * reshape(X, nx, ny*nz), mx, ny, nz);
T2 = permute(reshape(Ay * reshape(permute(T1, [2,1,3]), ny, mx*nz), my, mx, nz), [2,1,3]);
Y  = reshape(reshape(T2, mx*my, nz) * Az', mx, my, mz);
end

function M = bary_m3(x_src, x_dst)
ns = numel(x_src); nd = numel(x_dst);
bw = ones(1, ns);
for i = 1:ns, bw(i) = 1.0 / prod(x_src(i) - x_src([1:i-1, i+1:ns])); end
M = zeros(nd, ns);
for i = 1:nd
    d = x_dst(i) - x_src';
    [md, idx] = min(abs(d));
    if md < 1e-14, M(i, idx) = 1.0;
    else, t = bw ./ d; M(i, :) = t / sum(t);
    end
end
end
