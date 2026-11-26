function test_2d_solver()
%TEST_2D_SOLVER Smoke test & accuracy check for the 2D balanced-quadtree hp-SEM 5-stage CSRK solver.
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
fprintf('Tableau verified: S = [%s], s_diag > 0 OK\n', num2str(tab.S', '%.4f '));

% 1. Build nonmatching 2:1-balanced mixed-degree hp quadtree on [-1, 1]^2
% Level-1 cells (3 cells of deg 3,4,3) + Level-2 cells (4 children of deg 2,3,3,2)
cells = [1, 0, 0, 3;
         1, 1, 0, 4;
         1, 0, 1, 3;
         2, 2, 2, 2;
         2, 3, 2, 3;
         2, 2, 3, 3;
         2, 3, 3, 2];
sp = quadtree_build_space(cells, [-1, 1, -1, 1], 0, true);
fprintf('Mixed hp quadtree: nc=%d, nbroken=%d, nconf=%d, const_err=%.2e, max_jump=%.2e\n', ...
    sp.nc, sp.nbroken, sp.nconf, sp.const_err, sp.max_jump);

% 2. Temporal order test on this nonmatching hp space (m=4 and m=6)
par = struct('rho', 1000.0, 'eps', 0.015, 'sigma', 0.02, 'm', 4, 'theta0', 0.0, ...
             'lam', 400.0, 'D', 0.0025, 'K', 0.9);
phi_fn = @(x,y) 0.12 - 0.38*x - 0.27*y + 0.06*x.*y;
T_fn   = @(x,y) -0.08 + 0.03*x - 0.02*y;
[a0, b0, Hbar] = project_analytic_2d(sp, phi_fn, T_fn, par);

Tf = 0.008;
dts = [0.004, 0.002, 0.001, 0.0005, 0.000125]; % last is reference
sol_a = cell(numel(dts), 1);
sol_b = cell(numel(dts), 1);
for j = 1:numel(dts)
    dt = dts(j);
    nsteps = round(Tf / dt);
    a = a0; b = b0; cache = struct();
    max_H = 0; max_dE = -inf; max_res = 0;
    for s = 1:nsteps
        [a, b, info, cache] = li2d_csrk_step(sp, a, b, Hbar, dt, par, tab, cache);
        max_H = max(max_H, info.H_err);
        max_dE = max(max_dE, info.dE);
        max_res = max(max_res, info.max_stage_res);
    end
    sol_a{j} = a; sol_b{j} = b;
    fprintf('  dt=%.6f (%3d steps): max_dE=%.3e (<=0? %d), max_H_err=%.2e, max_res=%.2e\n', ...
        dt, nsteps, max_dE, max_dE <= 0, max_H, max_res);
end

fprintf('Temporal L2 errors against dt=%.6f:\n', dts(end));
err_p = zeros(4,1); err_T = zeros(4,1);
for j = 1:4
    da = sol_a{j} - sol_a{end};
    db = sol_b{j} - sol_b{end};
    ev_j = li2d_eval_operators(sp, sol_a{j}, sol_b{j}, Hbar, par, 'energy');
    ev_r = li2d_eval_operators(sp, sol_a{end}, sol_b{end}, Hbar, par, 'energy');
    dT = (sol_b{j} + ev_j.M_T*sp.one_c) - (sol_b{end} + ev_r.M_T*sp.one_c);
    err_p(j) = sqrt(da' * (sp.Mc * da));
    err_T(j) = sqrt(dT' * (sp.Mc * dT));
    if j == 1
        fprintf('  dt=%.5f | err_phi=%.4e (---)  | err_T=%.4e (---)\n', dts(j), err_p(j), err_T(j));
    else
        rp = log2(err_p(j-1)/err_p(j));
        rT = log2(err_T(j-1)/err_T(j));
        fprintf('  dt=%.5f | err_phi=%.4e (%.3f) | err_T=%.4e (%.3f)\n', dts(j), err_p(j), rp, err_T(j), rT);
    end
end

% 3. Benchmark speed on a realistic adaptive dendrite mesh (~800 cells, Q3 in [-0.98,0.98] band)
fprintf('\n--- Speed benchmark on adaptive [-0.98, 0.98] quadtree ---\n');
dom = [-1.5, 1.5, -1.5, 1.5];
% Start with uniform level 3 (64 cells) and adapt to circular seed
[ix, iy] = ndgrid(0:7, 0:7);
c0 = [repmat(3, 64, 1), ix(:), iy(:), repmat(2, 64, 1)];
sp_d = quadtree_build_space(c0, dom, 0, true);
seed_phi = @(x,y) tanh((0.20 - sqrt(x.^2 + y.^2)) / (sqrt(2)*0.02));
seed_T   = @(x,y) -0.65 * (1.0 - 0.5*(1.0 + seed_phi(x,y)));
par_d = struct('rho', 1.0, 'eps', 0.02, 'sigma', 0.055, 'm', 4, 'theta0', 0.0, ...
               'lam', 10.0, 'D', 1.0, 'K', 1.0);
[ad, bd, H_d] = project_analytic_2d(sp_d, seed_phi, seed_T, par_d);
cfg = struct('Lmin', 2, 'Lmax', 6, 'p_low', 1, 'p_mid', 2, 'p_high', 3, 'band', [-0.98, 0.98], 'halo_rings', 1);
for rep = 1:4
    [sp_d, ad, bd, tr] = quadtree_adapt_hp(sp_d, ad, bd, H_d, par_d, cfg);
    [ad, bd, H_d] = project_analytic_2d(sp_d, seed_phi, seed_T, par_d); % exact initial projection on adapted mesh
end
fprintf('Adapted seed mesh: nc=%d, nconf=%d (vs uniform L6 Q3 = %d), max_jump=%.2e\n', ...
    sp_d.nc, sp_d.nconf, (3*64+1)^2, sp_d.max_jump);

t_step = tic;
cache_d = struct();
for s = 1:5
    [ad, bd, info, cache_d] = li2d_csrk_step(sp_d, ad, bd, H_d, 0.005, par_d, tab, cache_d);
    fprintf('  step %d: dE=%.4e, H_err=%.2e, pred_it=%d, max_st_it=%d, max_res=%.2e\n', ...
        s, info.dE, info.H_err, info.pred_it, max(info.stage_its), info.max_stage_res);
end
fprintf('5 CSRK steps took %.2f s (%.2f s/step). Total script %.2f s\n', toc(t_step), toc(t_step)/5, toc(t0));
end

function [a, b, Hbar] = project_analytic_2d(sp, phi_fn, T_fn, par)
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
