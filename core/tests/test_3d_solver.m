function test_3d_solver()
%TEST_3D_SOLVER Verify 3D 2:1-balanced octree conformity, 2nd-order CSRK accuracy, and speed.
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
repo_root = fileparts(fileparts(fileparts(mfilename('fullpath')))); run(fullfile(repo_root, 'setup_paths.m'));
t0 = tic;
tab = csrk_tableau();

% 1. Mixed-degree nonmatching 2:1-balanced octree on [-1,1]^3:
%    7 level-1 cells (deg 2,2,2,2,2,2,3) + 8 level-2 children of (1,1,1) (deg 1..2)
cells = [1,0,0,0, 2; 1,1,0,0, 2; 1,0,1,0, 2; 1,1,1,0, 2; ...
         1,0,0,1, 2; 1,1,0,1, 2; 1,0,1,1, 3; ...
         2,2,2,2, 1; 2,3,2,2, 2; 2,2,3,2, 1; 2,3,3,2, 2; ...
         2,2,2,3, 2; 2,3,2,3, 1; 2,2,3,3, 2; 2,3,3,3, 1];
sp = octree_build_space(cells, [-1, 1, -1, 1, -1, 1], 0, true);
fprintf('3D mixed octree: nc=%d, nbroken=%d, nconf=%d, const_err=%.2e, max_jump=%.2e\n', ...
    sp.nc, sp.nbroken, sp.nconf, sp.const_err, sp.max_jump);

% 2. 3D temporal convergence & original energy dissipation test
par = struct('rho', 100.0, 'eps', 0.15, 'delta', 0.05, 'lam', 4.0, 'D', 0.05, 'K', 0.8);
phi_fn = @(x,y,z) 0.12 + 0.24*x + 0.08*y + 0.03*y.*z;
T_fn   = @(x,y,z) -0.5 + 0.04*x.*y + 0.02*z;
[a0, b0, Hbar] = project_analytic_3d(sp, phi_fn, T_fn, par);

Tf = 0.04;
dts = [0.02, 0.01, 0.005, 0.00125];
sol_a = cell(numel(dts), 1);
for j = 1:numel(dts)
    dt = dts(j); ns = round(Tf / dt);
    a = a0; b = b0; cache = struct();
    mdE = -inf; mH = 0; mR = 0;
    for s = 1:ns
        [a, b, info, cache] = li3d_csrk_step(sp, a, b, Hbar, dt, par, tab, cache);
        mdE = max(mdE, info.dE); mH = max(mH, info.H_err); mR = max(mR, info.max_stage_res);
    end
    sol_a{j} = a;
    fprintf('  3D dt=%.5f (%2d steps): max_dE=%.3e (<=0? %d), max_H_err=%.2e, max_res=%.2e\n', ...
        dt, ns, mdE, mdE <= 0, mH, mR);
end
for j = 1:3
    da = sol_a{j} - sol_a{4};
    e = sqrt(da' * (sp.Mc * da));
    if j == 1, fprintf('  dt=%.4f | err_phi=%.4e\n', dts(j), e);
    else, fprintf('  dt=%.4f | err_phi=%.4e (order=%.3f)\n', dts(j), e, log2(e_prev/e));
    end
    e_prev = e;
end

% 3. Speed check on 3D spherical seed octant [0, 1.5]^3 (Lmax=4, Q3 in [-0.98, 0.98])
fprintf('\n--- 3D spherical seed octree speed check ---\n');
dom3 = [0, 1.5, 0, 1.5, 0, 1.5];
[ix, iy, iz] = ndgrid(0:1, 0:1, 0:1);
c0 = [ones(8, 1), ix(:), iy(:), iz(:), ones(8, 1)];
sp3 = octree_build_space(c0, dom3, 0, false);
par3 = struct('rho', 1000.0, 'eps', 0.025, 'delta', 0.06, 'lam', 400.0, 'D', 0.0025, 'K', 1.0);
s_phi = @(x,y,z) tanh((0.18 - sqrt(x.^2 + y.^2 + z.^2)) / (sqrt(2)*0.025));
s_T   = @(x,y,z) -0.58 * 0.5 * (1.0 - s_phi(x,y,z));
[a3, b3, H3] = project_analytic_3d(sp3, s_phi, s_T, par3);
cfg3 = struct('Lmin', 1, 'Lmax', 4, 'p_low', 1, 'p_mid', 2, 'p_high', 3, 'band', [-0.98, 0.98], 'halo_rings', 1);
for rep = 1:4
    [sp_try, ~, ~, tr] = octree_adapt_hp(sp3, a3, b3, H3, par3, cfg3);
    if ~tr.changed, break; end
    sp3 = sp_try;
    [a3, b3, H3] = project_analytic_3d(sp3, s_phi, s_T, par3);
end
fprintf('3D seed octree: nc=%d, nconf=%d (vs uniform L4 Q3 = %d, %.1fx fewer DOFs), max_jump=%.2e\n', ...
    sp3.nc, sp3.nconf, (3*16+1)^3, (3*16+1)^3/sp3.nconf, sp3.max_jump);
ts = tic; cache3 = struct();
for s = 1:3
    [a3, b3, info3, cache3] = li3d_csrk_step(sp3, a3, b3, H3, 0.15, par3, tab, cache3);
    fprintf('  3D step %d: dE=%.4e, H_err=%.2e, pred_it=%d, max_st_it=%d, res=%.2e\n', ...
        s, info3.dE, info3.H_err, info3.pred_it, max(info3.stage_its), info3.max_stage_res);
end
fprintf('3 3D CSRK steps took %.2f s (%.2f s/step). Total %.2f s\n', toc(ts), toc(ts)/3, toc(t0));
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
