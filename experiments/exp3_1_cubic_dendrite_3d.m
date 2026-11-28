function exp3_1_cubic_dendrite_3d(out_dir)
%EXP3_1_CUBIC_DENDRITE_3D Example 3 (3D strong nonconvex cubic anisotropy, delta=0.10, mu_A=0.55, K=0.90):
% Full-cube [-pi, pi]^3 dendritic solidification under homogeneous Neumann BCs
% (exact reflection octant [0, pi]^3) with 2:1-balanced L5 Q3 octree hp-SEM + 5-stage CSRK.
% Advances 320 steps at k = 0.10 (t in [0, 32.0]) followed by 520 steps at k = 0.12 (t in [32.0, 94.40]).
%
% Reproduces Table 7 and data for Figures 10-11.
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
    out_dir = fullfile(repo_root, 'results', 'exp3_dendrite_3d');
end
if ~exist(out_dir, 'dir'), mkdir(out_dir); end

par = struct('rho', 1000.0, 'eps', 0.015, 'delta', 0.10, 'lam', 400.0, 'D', 0.0025, 'K', 0.90);

cfg = struct('L', pi, 'seed_mode', 'r2', 'R0', 2.7e-2, 'w0', 5.4e-3, 'T0', -0.55, ...
             'Lmin', 1, 'Lmax', 5, 'p_low', 1, 'p_mid', 2, 'p_high', 3, ...
             'halo_rings', 1, 'quad_extra', 0, ...
             'dt', 0.10, 'nsteps', 320, 'adapt_every', 6, ...
             'snap_steps', [0, 40, 100, 160, 220, 280, 320], 'tol', 1e-10);

%% Stage 1: 320 steps at k = 0.10 (t in [0, 32.0])
exp3_dendrite_3d('exp3_cubic3d_K09', par, cfg, out_dir);

%% Stage 2: 520 continuation steps at k = 0.12 (t in [32.0, 94.40])
mat_path = fullfile(out_dir, 'exp3_cubic3d_K09_result.mat');
S = load(mat_path);
res = S.res;
Hbar = res.Hbar;
tab = csrk_tableau();

h = res.hist;
last_snap = res.snapshots{end};
assert(last_snap.step == h.step(end) && abs(last_snap.t - h.t(end)) <= 1e-12 * max(1.0, abs(h.t(end))), ...
    '3D continuation checkpoint mismatch: last snapshot is step %d (t=%.6g) while history ends at step %d (t=%.6g).', ...
    last_snap.step, last_snap.t, h.step(end), h.t(end));

dt_new = 0.12; target_steps = 840; snap_every = 60; stop_frac = 0.72;
s0 = last_snap.step; t0 = last_snap.t; L = cfg.L;
rem_steps = target_steps - s0;
if rem_steps <= 0 || h.r_ax(end) >= stop_frac * L
    return;
end

sp = octree_build_space(last_snap.cells, last_snap.domain, cfg.quad_extra, true);
a  = sp.Mc_chol \ (sp.J' * (sp.Mb * last_snap.phi_b));
Tc = sp.Mc_chol \ (sp.J' * (sp.Mb * last_snap.T_b));
b  = Tc - ((sp.m_vec' * Tc) / sp.vol) * sp.one_c;

adapt_cfg = struct('Lmin', cfg.Lmin, 'Lmax', cfg.Lmax, ...
    'p_low', cfg.p_low, 'p_mid', cfg.p_mid, 'p_high', cfg.p_high, ...
    'band', [-0.98, 0.98], 'halo_rings', cfg.halo_rings, 'quad_extra', cfg.quad_extra);

cache = struct();
opts = struct('tol', cfg.tol, 'max_newton', 20, 'pcg_tol', 1e-9, 'pcg_maxit', 120);
n_prev = numel(h.step);
has_new_diag = isfield(h, 'step_retried') && isfield(h, 'adapt_rejected') && ...
               isfield(h, 'max_th_res') && isfield(h, 'H_err_tr');
if ~isfield(h, 'diag_logged'),    h.diag_logged    = repmat(has_new_diag, n_prev, 1); end
if ~isfield(h, 'step_retried'),   h.step_retried   = NaN(n_prev, 1); else, h.step_retried   = double(h.step_retried);   end
if ~isfield(h, 'adapt_rejected'), h.adapt_rejected = NaN(n_prev, 1); else, h.adapt_rejected = double(h.adapt_rejected); end
if ~isfield(h, 'max_th_res'),     h.max_th_res     = NaN(n_prev, 1); end
if ~isfield(h, 'H_err_tr'),       h.H_err_tr       = NaN(n_prev, 1); end
base_wall = res.total_wall_s; t_start = tic; t_adapt = res.adapt_wall_s;

for k = 1:rem_steps
    s = s0 + k;
    [a, b, info, cache] = li3d_csrk_step(sp, a, b, Hbar, dt_new, par, tab, cache, opts);
    assert(info.step_accepted, '3D CSRK continuation step %d failed acceptance gate.', s);
    t_cur = t0 + k * dt_new;

    did_adapt = false; adapt_rej = false; dE_tr = 0.0; alpha_T = 1.0; H_err_tr = 0.0;
    if mod(k, 5) == 0 && k < rem_steps
        ta = tic;
        [sp_new, a_new, b_new, tr] = octree_adapt_hp(sp, a, b, Hbar, par, adapt_cfg);
        t_adapt = t_adapt + toc(ta);
        adapt_rej = isfield(tr, 'rejected') && tr.rejected;
        if tr.changed
            sp = sp_new; a = a_new; b = b_new; cache = struct();
            did_adapt = true; dE_tr = tr.dE_final; alpha_T = tr.alpha_T; H_err_tr = tr.H_err;
        end
    end

    ev_cur = li3d_eval_operators(sp, a, b, Hbar, par, 'energy');
    [ra, rd] = measure_radii_3d_loc(sp, a);
    h.step(end+1,1) = s; h.t(end+1,1) = t_cur;
    h.E(end+1,1) = ev_cur.E_I; h.dE(end+1,1) = info.dE;
    h.H_err(end+1,1) = info.H_err; h.work_bound(end+1,1) = info.work_bound;
    h.max_res(end+1,1) = info.max_stage_res;
    th_r = 0.0; if isfield(info, 'max_th_res'), th_r = info.max_th_res; end
    h.diag_logged(end+1,1) = true;
    h.max_th_res(end+1,1) = th_r;
    h.step_retried(end+1,1) = double(isfield(info, 'retried') && info.retried);
    h.nc(end+1,1) = sp.nc; h.nconf(end+1,1) = sp.nconf;
    h.r_ax(end+1,1) = ra; h.r_diag(end+1,1) = rd;
    h.wall_s(end+1,1) = base_wall + toc(t_start);
    h.adapted(end+1,1) = did_adapt; h.adapt_rejected(end+1,1) = double(adapt_rej);
    h.dE_tr(end+1,1) = dE_tr; h.alpha_T(end+1,1) = alpha_T; h.H_err_tr(end+1,1) = H_err_tr;

    if mod(k, snap_every) == 0
        res.snapshots{end+1} = pack_snap_3d_loc(s, t_cur, sp, a, b, Hbar, par);
        res.hist = h; res.total_wall_s = base_wall + toc(t_start); res.adapt_wall_s = t_adapt;
        save(mat_path, 'res', '-v7.3');
    end

    if ra >= stop_frac * L
        break;
    end
end

if res.snapshots{end}.step ~= h.step(end)
    res.snapshots{end+1} = pack_snap_3d_loc(h.step(end), h.t(end), sp, a, b, Hbar, par);
end

res.hist = h; res.total_wall_s = base_wall + toc(t_start); res.adapt_wall_s = t_adapt;
save(mat_path, 'res', '-v7.3');
end

function snap = pack_snap_3d_loc(step, t, sp, a, b, Hbar, par)
ev = li3d_eval_operators(sp, a, b, Hbar, par, 'energy');
Tc = b + ev.M_T * sp.one_c;
L = sp.domain(2); ng = 81; grid_1d = linspace(0, L, ng)';
phi_grid = sample_grid_3d_loc(sp, sp.J * a, grid_1d);
snap = struct('step', step, 't', t, 'cells', sp.cells, 'domain', sp.domain, ...
    'nc', sp.nc, 'nconf', sp.nconf, 'E_I', ev.E_I, 'M_T', ev.M_T, ...
    'phi_b', sp.J * a, 'T_b', sp.J * Tc, 'offsets', sp.offsets, ...
    'grid_1d', grid_1d, 'phi_grid', single(phi_grid));
end

function G = sample_grid_3d_loc(sp, field_b, g1d)
ng = numel(g1d); G = zeros(ng, ng, ng);
dom = sp.domain; Lx = dom(2)-dom(1); Ly = dom(4)-dom(3); Lz = dom(6)-dom(5);
cells = sp.cells;
for c = 1:sp.nc
    lev = cells(c,1); p = cells(c,5); np = p + 1;
    hx = Lx/2^lev; hy = Ly/2^lev; hz = Lz/2^lev;
    x0 = dom(1)+cells(c,2)*hx; x1 = x0+hx;
    y0 = dom(3)+cells(c,3)*hy; y1 = y0+hy;
    z0 = dom(5)+cells(c,4)*hz; z1 = z0+hz;
    ix = find(g1d>=x0-1e-13 & g1d<=x1+1e-13);
    iy = find(g1d>=y0-1e-13 & g1d<=y1+1e-13);
    iz = find(g1d>=z0-1e-13 & g1d<=z1+1e-13);
    if isempty(ix) || isempty(iy) || isempty(iz), continue; end
    xi_p = sp.refs{p}.xi;
    Mx = bm3(xi_p, -1+2*(g1d(ix)-x0)/hx);
    My = bm3(xi_p, -1+2*(g1d(iy)-y0)/hy);
    Mz = bm3(xi_p, -1+2*(g1d(iz)-z0)/hz);
    U = reshape(field_b(sp.offsets(c)+1:sp.offsets(c+1)), np, np, np);
    G(ix,iy,iz) = t3p(U, Mx, My, Mz);
end
end

function [ra, rd] = measure_radii_3d_loc(sp, a)
pb = sp.J * a;
ra = rz3(sp, pb, [1, 0, 0]);
rd = rz3(sp, pb, [1, 1, 1]/sqrt(3));
end

function r0 = rz3(sp, pb, dv)
L = sp.domain(2); rmax = L/max(dv)*0.999; rs = linspace(0, rmax, 300)';
vals = ep3(sp, pb, rs*dv(1), rs*dv(2), rs*dv(3));
idx = find(vals(1:end-1) > 0 & vals(2:end) <= 0, 1, 'last');
if isempty(idx), r0 = 0; return; end
lo = rs(idx); hi = rs(idx+1);
for it = 1:25
    mid = 0.5*(lo+hi);
    if ep3(sp, pb, mid*dv(1), mid*dv(2), mid*dv(3)) > 0, lo = mid; else, hi = mid; end
end
r0 = 0.5*(lo+hi);
end

function vals = ep3(sp, fb, xs, ys, zs)
n = numel(xs); vals = zeros(n,1);
dom = sp.domain; Lx = dom(2)-dom(1); Ly = dom(4)-dom(3); Lz = dom(6)-dom(5);
cells = sp.cells; hx = Lx./(2.^cells(:,1)); hy = Ly./(2.^cells(:,1)); hz = Lz./(2.^cells(:,1));
cx0 = dom(1)+cells(:,2).*hx; cx1 = cx0+hx;
cy0 = dom(3)+cells(:,3).*hy; cy1 = cy0+hy;
cz0 = dom(5)+cells(:,4).*hz; cz1 = cz0+hz;
for k = 1:n
    c = find(xs(k)>=cx0-1e-13 & xs(k)<=cx1+1e-13 & ys(k)>=cy0-1e-13 & ys(k)<=cy1+1e-13 & zs(k)>=cz0-1e-13 & zs(k)<=cz1+1e-13, 1, 'first');
    if isempty(c), vals(k) = -1; continue; end
    p = cells(c,5); np = p+1; xi = sp.refs{p}.xi;
    wx = bm3(xi, -1+2*(xs(k)-cx0(c))/hx(c));
    wy = bm3(xi, -1+2*(ys(k)-cy0(c))/hy(c));
    wz = bm3(xi, -1+2*(zs(k)-cz0(c))/hz(c));
    vals(k) = t3p(reshape(fb(sp.offsets(c)+1:sp.offsets(c+1)), np, np, np), wx, wy, wz);
end
end

function Y = t3p(X, Ax, Ay, Az)
[nx, ny, nz] = size(X); mx = size(Ax,1); my = size(Ay,1); mz = size(Az,1);
T1 = reshape(Ax * reshape(X, nx, ny*nz), mx, ny, nz);
T2 = permute(reshape(Ay * reshape(permute(T1, [2,1,3]), ny, mx*nz), my, mx, nz), [2,1,3]);
Y  = reshape(reshape(T2, mx*my, nz) * Az', mx, my, mz);
end

function M = bm3(xs, xd)
ns = numel(xs); nd = numel(xd); bw = ones(1,ns);
for i=1:ns, bw(i)=1/prod(xs(i)-xs([1:i-1,i+1:ns])); end
M = zeros(nd, ns);
for i=1:nd
    d = xd(i)-xs'; [md, idx] = min(abs(d));
    if md<1e-14, M(i,idx)=1; else, t=bw./d; M(i,:)=t/sum(t); end
end
end
