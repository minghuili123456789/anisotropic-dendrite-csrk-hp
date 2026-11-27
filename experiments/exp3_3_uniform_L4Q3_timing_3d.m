function bench = exp3_3_uniform_L4Q3_timing_3d(nsteps)
%EXP3_3_UNIFORM_L4Q3_TIMING_3D Standalone timing baseline for the 3D uniform L4 Q3 mesh
% (4,096 octant elements, 117,649 conforming unknowns/field on [0, pi]^3) under
% Example 3 strong cubic-anisotropy parameters (delta=0.10, mu_A=0.55, K=0.90, k=0.10).
% Reproduces the 2-step uniform L4 Q3 timing row in Table 7.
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
if nargin < 1 || isempty(nsteps), nsteps = 2; end
par = struct('rho', 1000.0, 'eps', 0.015, 'delta', 0.10, 'lam', 400.0, 'D', 0.0025, 'K', 0.90);
L = pi; dom = [0, L, 0, L, 0, L];
R0 = 2.7e-2; w0 = 5.4e-3; T0_val = -0.55;
seed_phi = @(x,y,z) tanh((R0 - (x.^2 + y.^2 + z.^2)) / w0);
seed_T   = @(x,y,z) T0_val * 0.5 * (1.0 - seed_phi(x, y, z));

n1 = 2^4;
[ix, iy, iz] = ndgrid(0:n1-1, 0:n1-1, 0:n1-1);
cells = [repmat(4, n1^3, 1), ix(:), iy(:), iz(:), repmat(3, n1^3, 1)];
tb = tic;
sp = octree_build_space(cells, dom, 0, false);
fprintf('Built uniform 3D L4 Q3 space in %.2f s: nc=%d, nconf=%d\n', toc(tb), sp.nc, sp.nconf);

rhs_p = zeros(sp.nbroken, 1); rhs_T = zeros(sp.nbroken, 1);
gr = sp.groups{1}; V = gr.ref.V; W3 = gr.W3; xq = gr.ref.xq;
for k = 1:gr.nc
    x = gr.xc0(k) + gr.Jx*(xq+1); y = gr.yc0(k) + gr.Jy*(xq+1); z = gr.zc0(k) + gr.Jz*(xq+1);
    [XX, YY, ZZ] = ndgrid(x, y, z);
    P = seed_phi(XX, YY, ZZ); T = seed_T(XX, YY, ZZ);
    lp = t3_loc(W3 .* P, V', V', V'); lT = t3_loc(W3 .* T, V', V', V');
    rhs_p(gr.dofs(:,k)) = lp(:); rhs_T(gr.dofs(:,k)) = lT(:);
end
a = sp.Mc_chol \ (sp.J' * rhs_p);
Tc = sp.Mc_chol \ (sp.J' * rhs_T);
b = Tc - ((sp.m_vec' * Tc) / sp.vol) * sp.one_c;
ev0 = li3d_eval_operators(sp, a, b, 0.0, par, 'energy');
Hbar = (sp.m_vec' * Tc) / sp.vol - par.K * (ev0.h_int / sp.vol);

tab = csrk_tableau(); cache = struct();
opts = struct('tol', 1e-10, 'max_newton', 20, 'pcg_tol', 1e-9, 'pcg_maxit', 120);
step_times = zeros(nsteps, 1);
max_H = 0.0;
for s = 1:nsteps
    ts = tic;
    [a, b, info, cache] = li3d_csrk_step(sp, a, b, Hbar, 0.10, par, tab, cache, opts);
    step_times(s) = toc(ts);
    max_H = max(max_H, info.H_err);
    fprintf('  [3D Unif L4 Q3] step %d/%d: %.2f s | dE=%.3e | H_err=%.2e | res=%.2e | th_res=%.2e | ok=%d\n', ...
        s, nsteps, step_times(s), info.dE, info.H_err, info.max_stage_res, info.max_th_res, info.step_accepted);
end
bench = struct('nc', sp.nc, 'nconf', sp.nconf, 'nsteps', nsteps, ...
    'step_times_s', step_times, 'avg_sec_per_step', mean(step_times), 'max_H_err', max_H);
fprintf('Uniform 3D L4 Q3 average: %.2f s/step (max_H_err=%.2e)\n', bench.avg_sec_per_step, max_H);
end

function Y = t3_loc(X, Ax, Ay, Az)
[nx, ny, nz] = size(X); mx = size(Ax,1); my = size(Ay,1); mz = size(Az,1);
T1 = reshape(Ax * reshape(X, nx, ny*nz), mx, ny, nz);
T2 = permute(reshape(Ay * reshape(permute(T1, [2,1,3]), ny, mx*nz), my, mx, nz), [2,1,3]);
Y  = reshape(reshape(T2, mx*my, nz) * Az', mx, my, mz);
end
