function [a_new, b_new, info, cache] = li3d_csrk_step(sp, a0, b0, Hbar, dt, par, tab, cache, opts)
%LI3D_CSRK_STEP One 3D step of the 2nd-order 5-stage CSRK scheme with matrix-free Newton-PCG
% and exact Schur-eliminated thermal update.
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

if nargin < 8 || isempty(cache), cache = struct(); end
if nargin < 9, opts = struct(); end
if ~isfield(opts, 'tol'), opts.tol = 1e-10; end
if ~isfield(opts, 'max_newton'), opts.max_newton = 20; end
if ~isfield(opts, 'pcg_tol'), opts.pcg_tol = 1e-9; end
if ~isfield(opts, 'pcg_maxit'), opts.pcg_maxit = 100; end
if ~isfield(opts, 'allow_substep'), opts.allow_substep = true; end

cT = par.lam / (par.eps * par.K);
muA = (1.0 + par.delta) * max(0.0, 15.0 * par.delta - 1.0);

% Cache thermal SPD factors (direct CHOLMOD for nconf <= 30000, ichol+PCG otherwise)
if ~isfield(cache, 'dt') || cache.dt ~= dt || ~isfield(cache, 'nconf') || cache.nconf ~= sp.nconf
    cache = struct('dt', dt, 'nconf', sp.nconf, 'use_chol', sp.nconf <= 30000);
    cache.th_pred = make_spd_solver(sp.Mc + (0.5 * dt * par.D) * sp.Sc, cache.use_chol);
    cache.th_stage = cell(5, 1);
    for m = 1:5
        cache.th_stage{m} = make_spd_solver(tab.S(m) * sp.Mc + (dt * par.D) * sp.Sc, cache.use_chol);
    end
    % Also cache stage-level SPD Helmholtz preconditioner base factors
    cache.ph_pred = [];
    cache.ph_stage = cell(5, 1);
end

b0 = b0 - ((sp.m_vec' * b0) / sp.vol) * sp.one_c;
ev0 = li3d_eval_operators(sp, a0, b0, Hbar, par, 'energy');
E0 = ev0.E_I;

% Predictor (k/2, frozen metric at a0)
Bc0_fn = li3d_eval_operators(sp, a0, b0, Hbar, par, 'coupling');
[a_star, b_star, ~, pred_it, pred_res, cache.ph_pred, pred_th_flag] = solve_stage_3d( ...
    sp, a0, a0, b0, ev0.grad_Ee, 1.0, 0.5*dt, Bc0_fn, cache.th_pred, cache.ph_pred, ...
    cache.use_chol, Hbar, par, cT, muA, opts);

% Five main stages (frozen metric at a_star)
Bc_star_fn = li3d_eval_operators(sp, a_star, b_star, Hbar, par, 'coupling');
A_st = zeros(sp.nconf, 6); B_st = zeros(sp.nconf, 6); Ge_st = zeros(sp.nconf, 6);
A_st(:, 1) = a0; B_st(:, 1) = b0; Ge_st(:, 1) = ev0.grad_Ee;

stage_its = zeros(5, 1); stage_res = zeros(5, 1);
stage_th_res = zeros(5, 1); stage_th_flag = zeros(5, 1);
work_sum = 0.0; th_cert_sum = 0.0; diss_sum = 0.0;
L_box = max([sp.domain(2) - sp.domain(1), sp.domain(4) - sp.domain(3), sp.domain(6) - sp.domain(5)]);
lam1_N = (pi / L_box)^2;

for m = 1:5
    Sm = tab.S(m);
    a_hat = (A_st(:, 1:m) * tab.gamma(m, 1:m)') / Sm;
    b_hat = (B_st(:, 1:m) * tab.gamma(m, 1:m)') / Sm;
    b_hat = b_hat - ((sp.m_vec' * b_hat) / sp.vol) * sp.one_c;
    rhs_Ee = Ge_st(:, 1:m) * tab.theta(m, 1:m)';

    [am, bm, Rm, it_m, res_m, cache.ph_stage{m}, th_flag_m] = solve_stage_3d( ...
        sp, A_st(:, m), a_hat, b_hat, rhs_Ee, Sm, dt, Bc_star_fn, cache.th_stage{m}, ...
        cache.ph_stage{m}, cache.use_chol, Hbar, par, cT, muA, opts);

    A_st(:, m+1) = am; B_st(:, m+1) = bm;
    ev_m = li3d_eval_operators(sp, am, bm, Hbar, par, 'energy');
    Ge_st(:, m+1) = ev_m.grad_Ee;

    stage_its(m) = it_m; stage_res(m) = res_m; stage_th_flag(m) = th_flag_m;
    da = am - A_st(:, m);
    rhs_t_m = Sm * (sp.Mc * b_hat) + (Sm * par.K) * proj_zero_load(sp, Bc_star_fn(am - a_hat));
    r_th_m = (Sm * sp.Mc + (dt * par.D) * sp.Sc) * bm - rhs_t_m;
    r_th_m = proj_zero_load(sp, r_th_m);
    stage_th_res(m) = norm(r_th_m, 2);
    th_cert_m = (cT / (2.0 * par.D * lam1_N * dt * Sm)) * max(0.0, r_th_m' * (sp.Mc_chol \ r_th_m));

    work_sum = work_sum + (Rm' * da) / dt;
    th_cert_sum = th_cert_sum + th_cert_m;
    diss_sum = diss_sum + (Sm / (2.0 * dt)) * par.rho * (da' * (sp.Mc * da));
end

a_new = A_st(:, 6); b_new = B_st(:, 6);
ev_end = li3d_eval_operators(sp, a_new, b_new, Hbar, par, 'energy');
E_end = ev_end.E_I;
H_check = sp.m_vec' * (b_new + ev_end.M_T * sp.one_c) - par.K * ev_end.h_int;
H_err = abs(H_check - sp.vol * Hbar);

work_bound = work_sum + th_cert_sum - diss_sum;
max_th_flag = max([pred_th_flag; stage_th_flag]);
pred_converged = isfinite(pred_res) && (pred_res <= opts.tol);
stages_converged = all(isfinite(stage_res)) && all(stage_res <= opts.tol);
energy_ok = isfinite(E_end) && ((E_end - E0) <= 1e-13 * max(1.0, abs(E0)));
enth_ok = isfinite(H_err) && (H_err <= 1e-11 * max(1.0, sp.vol * max(1.0, abs(Hbar))));
cert_ok = isfinite(work_bound) && (work_bound <= 1e-12 * max(1.0, abs(E0)));
step_accepted = pred_converged && stages_converged && energy_ok && enth_ok && cert_ok && (max_th_flag == 0);

info = struct('E0', E0, 'E1', E_end, 'dE', E_end - E0, ...
    'work_bound', work_bound, 'residual_work', work_sum, 'th_cert', th_cert_sum, 'phase_diss', diss_sum, ...
    'max_th_res', max(stage_th_res), 'max_th_flag', max_th_flag, ...
    'H_err', H_err, 'pred_it', pred_it, 'pred_res', pred_res, ...
    'stage_its', stage_its, 'max_stage_res', max(stage_res), ...
    'pred_converged', pred_converged, 'stages_converged', stages_converged, ...
    'energy_ok', energy_ok, 'enth_ok', enth_ok, 'cert_ok', cert_ok, ...
    'step_accepted', step_accepted, 'retried', false);

if ~step_accepted && opts.allow_substep
    % Unified fallback: reject full step, retry from original (a0, b0) with two certified half-steps (dt/2)
    opts_sub = opts;
    opts_sub.allow_substep = false;
    cache_sub = struct();
    [a_h, b_h, info1, cache_sub] = li3d_csrk_step(sp, a0, b0, Hbar, 0.5 * dt, par, tab, cache_sub, opts_sub);
    [a_2, b_2, info2, ~] = li3d_csrk_step(sp, a_h, b_h, Hbar, 0.5 * dt, par, tab, cache_sub, opts_sub);
    assert(info1.step_accepted && info2.step_accepted, ...
        '3D CSRK step rejected: full step and half-step retry failed acceptance gate.');
    a_new = a_2; b_new = b_2;
    info = info2;
    info.E0 = info1.E0;
    info.dE = info2.E1 - info1.E0;
    info.H_err = max(info1.H_err, info2.H_err);
    info.max_stage_res = max(info1.max_stage_res, info2.max_stage_res);
    info.max_th_res = max(info1.max_th_res, info2.max_th_res);
    info.max_th_flag = max(info1.max_th_flag, info2.max_th_flag);
    info.work_bound = info1.work_bound + info2.work_bound;
    info.residual_work = info1.residual_work + info2.residual_work;
    info.th_cert = info1.th_cert + info2.th_cert;
    info.phase_diss = info1.phase_diss + info2.phase_diss;
    info.retried = true;
end
end

function [a, b, R, it, rel_res, ph_solver, max_th_flag] = solve_stage_3d(sp, a_init, a_hat, b_hat, rhs_Ee, ...
    Sm, k, Bc_fn, th_solver, ph_solver, use_chol, Hbar, par, cT, muA, opts)

a = a_init;
max_th_flag = 0;
m_hat_rhs = Sm * (sp.Mc * b_hat);
scale_rank2 = k * cT * (par.K^2) / sp.vol;
scale_schur = k * cT * (par.K^2) * Sm;

    function b_val = solve_thermal(a_cur)
        rhs_t = m_hat_rhs + (Sm * par.K) * proj_zero_load(sp, Bc_fn(a_cur - a_hat));
        [b_val, fl] = th_solver(rhs_t);
        if fl > max_th_flag, max_th_flag = fl; end
        b_val = b_val - ((sp.m_vec' * b_val) / sp.vol) * sp.one_c;
    end

    function [obj, R_val, ev_val, b_val] = eval_obj_res(a_cur, need_hess)
        b_val = solve_thermal(a_cur);
        mode = 'energy'; if need_hess, mode = 'full'; end
        ev_val = li3d_eval_operators(sp, a_cur, b_val, Hbar, par, mode);
        da_h = a_cur - a_hat;
        E_c_phase = ev_val.E_c - 0.5 * cT * (b_val' * (sp.Mc * b_val));
        Phi_th = 0.5 * k * cT * (b_val' * (sp.Mc * b_val) + (k * par.D / Sm) * (b_val' * (sp.Sc * b_val)));
        obj = 0.5 * par.rho * Sm * (da_h' * (sp.Mc * da_h)) + Phi_th + k * (E_c_phase - rhs_Ee' * a_cur);
        R_val = par.rho * Sm * (sp.Mc * da_h) + (k * cT * par.K) * Bc_fn(b_val) + k * (ev_val.grad_Ec - rhs_Ee);
    end

scale_norm = max(1.0, norm(sp.m_vec, 2) * (par.rho * Sm + k / par.eps^2));
[obj, R, ev, b] = eval_obj_res(a, true);
rel_res = norm(R, 2) / scale_norm;

% Build constant-coefficient SPD Helmholtz preconditioner once per stage/mesh
if isempty(ph_solver)
    P_mat = (par.rho * Sm + k * max(ev.c_react_avg, 1.0/par.eps^2)) * sp.Mc + k * (1.0 + muA) * sp.Sc;
    ph_solver = make_spd_solver(P_mat, use_chol);
end

for it = 0:opts.max_newton
    if rel_res <= opts.tol, break; end
    gh = ev.g_h; gG = ev.g_G; Hloc_fn = ev.apply_H_loc;
    H_mv = @(v) apply_hess_3d(v, par.rho*Sm, k, sp, Hloc_fn, Bc_fn, th_solver, scale_schur, scale_rank2, gh, gG);
    [step, ~] = pcg(H_mv, -R, opts.pcg_tol, opts.pcg_maxit, @(rhs) first_out(ph_solver, rhs));

    slope = R' * step;
    if slope >= 0
        [step, ~] = ph_solver(-R);
        slope = R' * step;
    end

    alpha = 1.0;
    for ls = 1:15
        a_try = a + alpha * step;
        [obj_try, R_try, ~, b_try] = eval_obj_res(a_try, false);
        if obj_try <= obj + 1e-4 * alpha * slope || norm(R_try, 2) < 0.99 * norm(R, 2)
            a = a_try; obj = obj_try; R = R_try; b = b_try;
            rel_res = norm(R, 2) / scale_norm;
            break;
        end
        alpha = 0.5 * alpha;
    end
    if rel_res > opts.tol && it < opts.max_newton
        [~, ~, ev, ~] = eval_obj_res(a, true);
    end
end
end

function y = apply_hess_3d(v, rhoSm, k, sp, Hloc_fn, Bc_fn, th_solver, scale_schur, scale_rank2, gh, gG)
y = rhoSm * (sp.Mc * v) + k * Hloc_fn(v);
if scale_schur > 0
    z = proj_zero_load(sp, Bc_fn(v));
    [w, ~] = th_solver(z);
    w = w - ((sp.m_vec' * w) / sp.vol) * sp.one_c;
    y = y + scale_schur * Bc_fn(w);
end
y = y + scale_rank2 * (gh * (gh' * v) + gG * (gG' * v));
end

function solver_fn = make_spd_solver(A, use_chol)
A = 0.5 * (A + A');
if use_chol
    F = decomposition(A, 'chol');
    solver_fn = @(rhs) chol_solve_wrap(F, rhs);
else
    % Incomplete Cholesky + PCG for very large 3D systems
    try
        L = ichol(A, struct('type', 'ict', 'droptol', 1e-3, 'diagcomp', 1e-2));
        solver_fn = @(rhs) pcg_quiet(A, rhs, L);
    catch
        D = diag(diag(A));
        solver_fn = @(rhs) pcg_quiet(A, rhs, sqrt(D));
    end
end
end

function [x, flag] = chol_solve_wrap(F, rhs)
x = F \ rhs;
flag = 0;
end

function [x, flag] = pcg_quiet(A, rhs, L)
[x, flag] = pcg(A, rhs, 1e-12, 300, L, L');
end

function x = first_out(fn, rhs)
[x, ~] = fn(rhs);
end

function z = proj_zero_load(sp, load)
z = load - ((sp.one_c' * load) / sp.vol) * sp.m_vec;
end
