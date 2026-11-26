function res = exp3_2_ablation_3d(nsteps, out_dir)
%EXP3_2_ABLATION_3D Equal-condition 3D spatial accuracy & component ablation study
% on Example 3 (3D strong nonconvex cubic anisotropy, delta=0.10, mu_A=0.55, K=0.90)
% on the exact symmetry octant [0, pi]^3 under homogeneous Neumann BCs, dt=0.10.
%
% Independent higher-order 3D reference: 2:1-balanced L5 Q4 octree (p=4 globally,
% O(h^5)) with wider interface refinement band [-0.999, 0.999].
% Evaluates exact common-subdivision 3D L2 errors, relative original-energy errors,
% and axial [100] / diagonal [111] radius errors across all uniform, single-component,
% and full hp adaptive 3D schemes.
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
if nargin < 1 || isempty(nsteps), nsteps = 50; end
if nargin < 2 || isempty(out_dir), out_dir = fullfile(repo_root, 'results'); end
if ~exist(out_dir, 'dir'), mkdir(out_dir); end

par = struct('rho', 1000.0, 'eps', 0.015, 'delta', 0.10, 'lam', 400.0, 'D', 0.0025, 'K', 0.90);
L = pi;
dom = [0, L, 0, L, 0, L];
R0 = 2.7e-2; w0 = 5.4e-3; T0_val = -0.55;
seed_phi = @(x,y,z) tanh((R0 - (x.^2 + y.^2 + z.^2)) / w0);
seed_T   = @(x,y,z) T0_val * 0.5 * (1.0 - seed_phi(x,y,z));

dt = 0.10;
adapt_every = 5;
tol = 1e-10;
tab = csrk_tableau();

fprintf('=== 3D Equal-Condition Spatial Accuracy & Ablation Study (delta=0.10, K=0.90, dt=%.2f, %d steps, t=%.2f) ===\n', ...
    dt, nsteps, nsteps * dt);

% 1. Independent higher-order 3D reference: 2:1-balanced L5 Q4 on wider [-0.999, 0.999] band
fprintf('\n[1/10] Running independent higher-order 3D reference: 2:1 L5 Q4 ([-0.999, 0.999], p=4)...\n');
ref_cfg = struct('name', 'Ref L5 Q4 ([-0.999, 0.999], p=4)', ...
    'Lmin', 1, 'Lmax', 5, 'p_low', 4, 'p_mid', 4, 'p_high', 4, ...
    'band', [-0.999, 0.999], 'halo_rings', 1, 'adapt_every', adapt_every, 'fixed_uniform', false);
ref = run_3d_case(ref_cfg, par, dom, seed_phi, seed_T, R0, w0, dt, nsteps, tol, tab, true);
fprintf('  Ref L5 Q4: nc=%d->%d, DOFs_avg=%.1f (end=%d), wall=%.2fs (%.3fs/step), E=%.6f, r_ax=%.6f, r_diag=%.6f\n', ...
    ref.nc_init, ref.nc_end, ref.dofs_avg, ref.dofs_end, ref.wall_s, ref.wall_s/nsteps, ref.E_end, ref.r_ax, ref.r_diag);

cases = {
    'unif_L3Q2',   struct('name', 'Uniform L3 Q2',            'Lmin', 3, 'Lmax', 3, 'p_low', 2, 'p_mid', 2, 'p_high', 2, 'band', [-0.98, 0.98],   'halo_rings', 0, 'adapt_every', 0,           'fixed_uniform', true);
    'unif_L3Q3',   struct('name', 'Uniform L3 Q3',            'Lmin', 3, 'Lmax', 3, 'p_low', 3, 'p_mid', 3, 'p_high', 3, 'band', [-0.98, 0.98],   'halo_rings', 0, 'adapt_every', 0,           'fixed_uniform', true);
    'p_only_L3',   struct('name', 'p-only (L3, Q3/Q2/Q1)',    'Lmin', 3, 'Lmax', 3, 'p_low', 1, 'p_mid', 2, 'p_high', 3, 'band', [-0.98, 0.98],   'halo_rings', 1, 'adapt_every', adapt_every, 'fixed_uniform', false);
    'h_only_L5Q1', struct('name', 'h-only Q1 (L5, Q1)',       'Lmin', 1, 'Lmax', 5, 'p_low', 1, 'p_mid', 1, 'p_high', 1, 'band', [-0.98, 0.98],   'halo_rings', 1, 'adapt_every', adapt_every, 'fixed_uniform', false);
    'band_90',     struct('name', 'hp band [-0.90, 0.90]',    'Lmin', 1, 'Lmax', 5, 'p_low', 1, 'p_mid', 2, 'p_high', 3, 'band', [-0.90, 0.90],   'halo_rings', 1, 'adapt_every', adapt_every, 'fixed_uniform', false);
    'no_halo',     struct('name', 'hp no Q2 halo',            'Lmin', 1, 'Lmax', 5, 'p_low', 1, 'p_mid', 1, 'p_high', 3, 'band', [-0.98, 0.98],   'halo_rings', 0, 'adapt_every', adapt_every, 'fixed_uniform', false);
    'full_hp',     struct('name', 'Full hp [-0.98, 0.98]',    'Lmin', 1, 'Lmax', 5, 'p_low', 1, 'p_mid', 2, 'p_high', 3, 'band', [-0.98, 0.98],   'halo_rings', 1, 'adapt_every', adapt_every, 'fixed_uniform', false);
    'band_999',    struct('name', 'hp band [-0.999, 0.999]',  'Lmin', 1, 'Lmax', 5, 'p_low', 1, 'p_mid', 2, 'p_high', 3, 'band', [-0.999, 0.999], 'halo_rings', 1, 'adapt_every', adapt_every, 'fixed_uniform', false);
    'h_only_L5Q3', struct('name', 'h-only Q3 (L5, Q3)',       'Lmin', 1, 'Lmax', 5, 'p_low', 3, 'p_mid', 3, 'p_high', 3, 'band', [-0.98, 0.98],   'halo_rings', 1, 'adapt_every', adapt_every, 'fixed_uniform', false);
};

res = struct();
res.nsteps = nsteps; res.dt = dt; res.t_end = nsteps * dt;
res.ref_L5Q4 = rmfield(ref, {'sp', 'a', 'b', 'T_c'});

for k = 1:size(cases, 1)
    key = cases{k, 1};
    cfg = cases{k, 2};
    fprintf('\n[%d/10] Running %s...\n', k + 1, cfg.name);
    run = run_3d_case(cfg, par, dom, seed_phi, seed_T, R0, w0, dt, nsteps, tol, tab, false);
    [e_phi, r_phi, e_T, r_T, vol_err] = compute_errors_3d(run.sp, run.a, run.T_c, ref.sp, ref.a, ref.T_c);
    assert(vol_err < 1e-12, '3D common-subdivision volume mismatch: %.3e', vol_err);

    entry = rmfield(run, {'sp', 'a', 'b', 'T_c'});
    entry.rel_E_err  = abs(run.E_end - ref.E_end) / abs(ref.E_end);
    entry.err_rax    = abs(run.r_ax - ref.r_ax);
    entry.err_rdiag  = abs(run.r_diag - ref.r_diag);
    entry.err_phi_l2 = e_phi;
    entry.rel_phi_l2 = r_phi;
    entry.err_T_l2   = e_T;
    entry.rel_T_l2   = r_T;
    res.(key) = entry;

    fprintf('  %-24s: nc=%4d->%4d, DOFs_avg=%7.1f, wall=%6.2fs, L2_phi=%.3e, L2_T=%.3e, relE=%.3e, |dr_ax|=%.3e, |dr_diag|=%.3e\n', ...
        cfg.name, run.nc_init, run.nc_end, run.dofs_avg, run.wall_s, e_phi, e_T, entry.rel_E_err, entry.err_rax, entry.err_rdiag);
end

fprintf('\n================ 3D INDEPENDENT L5 Q4 REFERENCE ACCURACY & ABLATION (t = %.2f) ================\n', res.t_end);
fprintf('%-25s | %8s | %7s | %10s | %10s | %10s | %9s | %9s\n', ...
    'Method', 'DOFs_avg', 'Wall(s)', 'L2_err_phi', 'L2_err_T', 'Rel_E_err', '|dr_ax|', '|dr_diag|');
order_keys = {'unif_L3Q2','unif_L3Q3','p_only_L3','h_only_L5Q1','band_90','no_halo','full_hp','band_999','h_only_L5Q3'};
for i = 1:numel(order_keys)
    e = res.(order_keys{i});
    fprintf('%-25s | %8.1f | %7.2f | %10.3e | %10.3e | %10.3e | %9.3e | %9.3e\n', ...
        e.name, e.dofs_avg, e.wall_s, e.err_phi_l2, e.err_T_l2, e.rel_E_err, e.err_rax, e.err_rdiag);
end
fprintf('%-25s | %8.1f | %7.2f | %10s | %10s | %10s | %9s | %9s\n', ...
    'Ref L5 Q4 ([-0.999])', ref.dofs_avg, ref.wall_s, '0 (ref)', '0 (ref)', '0 (ref)', '0 (ref)', '0 (ref)');

save(fullfile(out_dir, 'equal_condition_3d_ablation.mat'), 'res');
fid = fopen(fullfile(out_dir, 'equal_condition_3d_ablation.json'), 'w');
fprintf(fid, '%s', jsonencode(res));
fclose(fid);
fprintf('Saved %s\n', fullfile(out_dir, 'equal_condition_3d_ablation.json'));
end

function out = run_3d_case(cfg, par, dom, seed_phi, seed_T, R0, w0, dt, nsteps, tol, tab, verbose_prog)
L = dom(2) - dom(1);
n_init = 2^cfg.Lmin;
[ix, iy, iz] = ndgrid(0:n_init-1, 0:n_init-1, 0:n_init-1);
cells0 = [repmat(cfg.Lmin, n_init^3, 1), ix(:), iy(:), iz(:), repmat(cfg.p_low, n_init^3, 1)];

if ~cfg.fixed_uniform && cfg.Lmax > cfg.Lmin
    R_eff = sqrt(R0);
    w_eff = max(w0 / max(2.0 * R_eff, 1e-6), par.eps);
    r_probe = R_eff + 5.0 * w_eff;
    for lev_cur = cfg.Lmin:(cfg.Lmax - 1)
        new_c = zeros(0, 5);
        for c = 1:size(cells0, 1)
            lv = cells0(c, 1);
            if lv == lev_cur
                h = L / 2^lv;
                x0 = cells0(c, 2)*h; y0 = cells0(c, 3)*h; z0 = cells0(c, 4)*h;
                dmin = sqrt(x0^2 + y0^2 + z0^2);
                dmax = sqrt((x0+h)^2 + (y0+h)^2 + (z0+h)^2);
                if dmin <= r_probe && dmax >= max(0.0, R_eff - 5.0*w_eff)
                    for ox = 0:1, for oy = 0:1, for oz = 0:1
                        new_c(end+1, :) = [lv+1, 2*cells0(c,2)+ox, 2*cells0(c,3)+oy, 2*cells0(c,4)+oz, cfg.p_high]; %#ok<AGROW>
                    end, end, end
                    continue;
                end
            end
            new_c(end+1, :) = cells0(c, :); %#ok<AGROW>
        end
        cells0 = new_c;
    end
end

sp = octree_build_space(cells0, dom, 0, false);
[a, b, Hbar] = project_analytic_3d_loc(sp, seed_phi, seed_T, par);

adapt_cfg = struct('Lmin', cfg.Lmin, 'Lmax', cfg.Lmax, ...
    'p_low', cfg.p_low, 'p_mid', cfg.p_mid, 'p_high', cfg.p_high, ...
    'band', cfg.band, 'halo_rings', cfg.halo_rings, 'quad_extra', 0);

if ~cfg.fixed_uniform
    for rep = 1:(cfg.Lmax - cfg.Lmin + 2)
        [sp_try, ~, ~, tr] = octree_adapt_hp(sp, a, b, Hbar, par, adapt_cfg);
        if ~tr.changed, break; end
        sp = sp_try;
        [a, b, Hbar] = project_analytic_3d_loc(sp, seed_phi, seed_T, par);
    end
end
sp = octree_build_space(sp.cells, dom, 0, true);
[a, b, Hbar] = project_analytic_3d_loc(sp, seed_phi, seed_T, par);

nc_init = sp.nc;
dofs_hist = zeros(nsteps + 1, 1);
dofs_hist(1) = sp.nconf;
cache = struct();
opts = struct('tol', tol, 'max_newton', 20, 'pcg_tol', 1e-9, 'pcg_maxit', 120);
max_H_err = 0.0;
min_alpha_T = 1.0;
n_adapt = 0;
adapt_wall = 0.0;

t0 = tic;
for s = 1:nsteps
    [a, b, info, cache] = li3d_csrk_step(sp, a, b, Hbar, dt, par, tab, cache, opts);
    max_H_err = max(max_H_err, info.H_err);
    if cfg.adapt_every > 0 && mod(s, cfg.adapt_every) == 0 && s < nsteps
        ta = tic;
        [sp_new, a_new, b_new, tr] = octree_adapt_hp(sp, a, b, Hbar, par, adapt_cfg);
        adapt_wall = adapt_wall + toc(ta);
        if tr.changed
            sp = sp_new; a = a_new; b = b_new;
            cache = struct();
            n_adapt = n_adapt + 1;
            min_alpha_T = min(min_alpha_T, tr.alpha_T);
        end
    end
    dofs_hist(s + 1) = sp.nconf;
    if verbose_prog && mod(s, 10) == 0
        fprintf('    [%s] step %d/%d (%.1fs, nc=%d, nconf=%d)\n', cfg.name, s, nsteps, toc(t0), sp.nc, sp.nconf);
    end
end
wall_s = toc(t0);

ev = li3d_eval_operators(sp, a, b, Hbar, par, 'energy');
T_c = b + ev.M_T * sp.one_c;
[r_ax, r_diag] = measure_radii_3d_loc(sp, a);

out = struct('name', cfg.name, 'nc_init', nc_init, 'nc_end', sp.nc, ...
    'dofs_init', dofs_hist(1), 'dofs_avg', mean(dofs_hist), 'dofs_end', sp.nconf, ...
    'wall_s', wall_s, 'adapt_wall_s', adapt_wall, ...
    'E_end', ev.E_I, 'r_ax', r_ax, 'r_diag', r_diag, ...
    'max_H_err', max_H_err, 'n_adapt', n_adapt, 'min_alpha_T', min_alpha_T, ...
    'sp', sp, 'a', a, 'b', b, 'T_c', T_c);
end

function [e_phi, r_phi, e_T, r_T, vol_err] = compute_errors_3d(sp_c, a_c, Tc_c, sp_r, a_r, Tc_r)
% Exact 3D common-subdivision Gauss-Legendre L2 error integration between two arbitrary octrees.
phi_bc = sp_c.J * a_c; T_bc = sp_c.J * Tc_c;
phi_br = sp_r.J * a_r; T_br = sp_r.J * Tc_r;

Lref = max(sp_c.Lmax, sp_r.Lmax);
cc = sp_c.cells; cr = sp_r.cells;
st_c = 2.^(Lref - cc(:, 1));
cX0 = cc(:,2).*st_c; cX1 = cX0 + st_c;
cY0 = cc(:,3).*st_c; cY1 = cY0 + st_c;
cZ0 = cc(:,4).*st_c; cZ1 = cZ0 + st_c;

st_r = 2.^(Lref - cr(:, 1));
rX0 = cr(:,2).*st_r; rX1 = rX0 + st_r;
rY0 = cr(:,3).*st_r; rY1 = rY0 + st_r;
rZ0 = cr(:,4).*st_r; rZ1 = rZ0 + st_r;

Lx = sp_r.domain(2) - sp_r.domain(1);
Ly = sp_r.domain(4) - sp_r.domain(3);
Lz = sp_r.domain(6) - sp_r.domain(5);
sx = Lx / 2^Lref; sy = Ly / 2^Lref; sz = Lz / 2^Lref;

max_p = max(max(cc(:, 5)), max(cr(:, 5)));
gq = cell(max_p + 3, 1);
for q = 2:(max_p + 3)
    i = (1:q-1)'; beta = i ./ sqrt(4*i.^2 - 1);
    [V, D] = eig(diag(beta, 1) + diag(beta, -1));
    [xq, idx] = sort(diag(D)); wq = 2 * (V(1, idx)').^2;
    gq{q} = struct('x', xq, 'w', wq);
end

err_p2 = 0.0; ref_p2 = 0.0;
err_T2 = 0.0; ref_T2 = 0.0;
vol_sum = 0.0;

for k = 1:sp_r.nc
    pr = cr(k, 5); npr = pr + 1;
    Pr = reshape(phi_br(sp_r.offsets(k)+1 : sp_r.offsets(k+1)), npr, npr, npr);
    Tr = reshape(T_br(sp_r.offsets(k)+1   : sp_r.offsets(k+1)), npr, npr, npr);

    ov = find((cX0 < rX1(k)) & (cX1 > rX0(k)) & (cY0 < rY1(k)) & (cY1 > rY0(k)) & (cZ0 < rZ1(k)) & (cZ1 > rZ0(k)));
    for j = 1:numel(ov)
        c = ov(j); pc = cc(c, 5); npc = pc + 1;
        ix0 = max(rX0(k), cX0(c)); ix1 = min(rX1(k), cX1(c));
        iy0 = max(rY0(k), cY0(c)); iy1 = min(rY1(k), cY1(c));
        iz0 = max(rZ0(k), cZ0(c)); iz1 = min(rZ1(k), cZ1(c));

        nq = max(pr, pc) + 2;
        xq = gq{nq}.x; wq = gq{nq}.w;
        sub_vol = ((ix1-ix0)*sx) * ((iy1-iy0)*sy) * ((iz1-iz0)*sz);
        vol_sum = vol_sum + sub_vol;
        W3 = (0.125 * sub_vol) * reshape(wq * wq', nq, nq, 1) .* reshape(wq, 1, 1, nq);

        rx = -1 + 2*([ix0,ix1]-rX0(k))/st_r(k); ry = -1 + 2*([iy0,iy1]-rY0(k))/st_r(k); rz = -1 + 2*([iz0,iz1]-rZ0(k))/st_r(k);
        cx = -1 + 2*([ix0,ix1]-cX0(c))/st_c(c); cy = -1 + 2*([iy0,iy1]-cY0(c))/st_c(c); cz = -1 + 2*([iz0,iz1]-cZ0(c))/st_c(c);

        Vrx = bary_loc(sp_r.refs{pr}.xi, 0.5*(rx(1)+rx(2)) + 0.5*(rx(2)-rx(1))*xq);
        Vry = bary_loc(sp_r.refs{pr}.xi, 0.5*(ry(1)+ry(2)) + 0.5*(ry(2)-ry(1))*xq);
        Vrz = bary_loc(sp_r.refs{pr}.xi, 0.5*(rz(1)+rz(2)) + 0.5*(rz(2)-rz(1))*xq);

        Vcx = bary_loc(sp_c.refs{pc}.xi, 0.5*(cx(1)+cx(2)) + 0.5*(cx(2)-cx(1))*xq);
        Vcy = bary_loc(sp_c.refs{pc}.xi, 0.5*(cy(1)+cy(2)) + 0.5*(cy(2)-cy(1))*xq);
        Vcz = bary_loc(sp_c.refs{pc}.xi, 0.5*(cz(1)+cz(2)) + 0.5*(cz(2)-cz(1))*xq);

        Pc = reshape(phi_bc(sp_c.offsets(c)+1 : sp_c.offsets(c+1)), npc, npc, npc);
        Tc = reshape(T_bc(sp_c.offsets(c)+1   : sp_c.offsets(c+1)), npc, npc, npc);

        pr_q = t3_loc(Pr, Vrx, Vry, Vrz); Tr_q = t3_loc(Tr, Vrx, Vry, Vrz);
        pc_q = t3_loc(Pc, Vcx, Vcy, Vcz); Tc_q = t3_loc(Tc, Vcx, Vcy, Vcz);

        dp = pc_q - pr_q; dT = Tc_q - Tr_q;
        err_p2 = err_p2 + sum(W3 .* (dp.^2), 'all');
        ref_p2 = ref_p2 + sum(W3 .* (pr_q.^2), 'all');
        err_T2 = err_T2 + sum(W3 .* (dT.^2), 'all');
        ref_T2 = ref_T2 + sum(W3 .* (Tr_q.^2), 'all');
    end
end

e_phi = sqrt(err_p2); r_phi = e_phi / sqrt(ref_p2);
e_T   = sqrt(err_T2); r_T   = e_T / sqrt(ref_T2);
vol_err = abs(vol_sum - sp_r.vol) / sp_r.vol;
end

function [a, b, Hbar] = project_analytic_3d_loc(sp, phi_fn, T_fn, par)
rhs_p = zeros(sp.nbroken, 1); rhs_T = zeros(sp.nbroken, 1);
for g = 1:numel(sp.groups)
    gr = sp.groups{g}; V = gr.ref.V; W3 = gr.W3; xq = gr.ref.xq;
    for k = 1:gr.nc
        x = gr.xc0(k) + gr.Jx*(xq+1); y = gr.yc0(k) + gr.Jy*(xq+1); z = gr.zc0(k) + gr.Jz*(xq+1);
        [XX, YY, ZZ] = ndgrid(x, y, z);
        lp = t3_loc(W3 .* phi_fn(XX,YY,ZZ), V', V', V');
        lT = t3_loc(W3 .* T_fn(XX,YY,ZZ),   V', V', V');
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

function [r_ax, r_diag] = measure_radii_3d_loc(sp, a)
phi_b = sp.J * a;
r_ax   = ray_zero_3d_loc(sp, phi_b, [1, 0, 0]);
r_diag = ray_zero_3d_loc(sp, phi_b, [1, 1, 1] / sqrt(3));
end

function r0 = ray_zero_3d_loc(sp, phi_b, dir_vec)
L = sp.domain(2);
rmax = L / max(dir_vec) * 0.999;
rs = linspace(0, rmax, 300)';
vals = eval_pts_3d_loc(sp, phi_b, rs*dir_vec(1), rs*dir_vec(2), rs*dir_vec(3));
idx = find(vals(1:end-1) > 0 & vals(2:end) <= 0, 1, 'last');
if isempty(idx), r0 = 0.0; return; end
r_lo = rs(idx); r_hi = rs(idx+1);
for it = 1:25
    rm = 0.5*(r_lo + r_hi);
    if eval_pts_3d_loc(sp, phi_b, rm*dir_vec(1), rm*dir_vec(2), rm*dir_vec(3)) > 0
        r_lo = rm;
    else
        r_hi = rm;
    end
end
r0 = 0.5*(r_lo + r_hi);
end

function vals = eval_pts_3d_loc(sp, field_b, xs, ys, zs)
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
    wx = bary_loc(xi, -1 + 2*(xs(k)-cx0(c))/hx(c));
    wy = bary_loc(xi, -1 + 2*(ys(k)-cy0(c))/hy(c));
    wz = bary_loc(xi, -1 + 2*(zs(k)-cz0(c))/hz(c));
    U = reshape(field_b(sp.offsets(c)+1 : sp.offsets(c+1)), np, np, np);
    vals(k) = t3_loc(U, wx, wy, wz);
end
end

function Y = t3_loc(X, Ax, Ay, Az)
[nx, ny, nz] = size(X); mx = size(Ax,1); my = size(Ay,1); mz = size(Az,1);
T1 = reshape(Ax * reshape(X, nx, ny*nz), mx, ny, nz);
T2 = permute(reshape(Ay * reshape(permute(T1, [2,1,3]), ny, mx*nz), my, mx, nz), [2,1,3]);
Y  = reshape(reshape(T2, mx*my, nz) * Az', mx, my, mz);
end

function M = bary_loc(x_src, x_dst)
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
