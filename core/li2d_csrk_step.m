function [a_new, b_new, info, cache] = li2d_csrk_step(sp, a0, b0, Hbar, dt, par, tab, cache, opts)
%LI2D_CSRK_STEP One step of the 2nd-order 5-stage convex-splitting RK scheme with exact thermal elimination.
% Guarantees unconditional dissipation of the ORIGINAL discrete energy E_I and exact enthalpy conservation.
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
if ~isfield(opts, 'tol'), opts.tol = 1e-11; end
if ~isfield(opts, 'max_newton'), opts.max_newton = 20; end
if ~isfield(opts, 'pcg_tol'), opts.pcg_tol = 1e-10; end
if ~isfield(opts, 'pcg_maxit'), opts.pcg_maxit = 60; end
if ~isfield(opts, 'allow_substep'), opts.allow_substep = true; end

cT = par.lam / (par.eps * par.K);

% Cache sparse Cholesky factors of (S_m * M_c + k * D * S_c) for predictor and 5 main stages
if ~isfield(cache, 'dt') || cache.dt ~= dt || ~isfield(cache, 'nconf') || cache.nconf ~= sp.nconf
    cache = struct('dt', dt, 'nconf', sp.nconf);
    cache.th_pred = decomposition(sp.Mc + (0.5 * dt * par.D) * sp.Sc, 'chol');
    cache.th_stage = cell(5, 1);
    for m = 1:5
        cache.th_stage{m} = decomposition(tab.S(m) * sp.Mc + (dt * par.D) * sp.Sc, 'chol');
    end
end

% Enforce exact zero mean on b0
b0 = b0 - ((sp.m_vec' * b0) / sp.vol) * sp.one_c;

% Evaluate initial state
ev0 = li2d_eval_operators(sp, a0, b0, Hbar, par, 'energy');
E0 = ev0.E_I;

% ---------------- Predictor (half-step k/2, frozen metric at a0) ----------------
Bc0 = li2d_eval_operators(sp, a0, b0, Hbar, par, 'coupling');
[a_star, b_star, ~, pred_it, pred_res] = solve_stage( ...
    sp, a0, a0, b0, ev0.grad_Ee, 1.0, 0.5 * dt, Bc0, cache.th_pred, Hbar, par, cT, opts);

% ---------------- Five main stages (frozen metric at a_star) ----------------
Bc_star = li2d_eval_operators(sp, a_star, b_star, Hbar, par, 'coupling');
A_st = zeros(sp.nconf, 6);
B_st = zeros(sp.nconf, 6);
Ge_st = zeros(sp.nconf, 6);
A_st(:, 1) = a0;
B_st(:, 1) = b0;
Ge_st(:, 1) = ev0.grad_Ee;

stage_its = zeros(5, 1);
stage_res = zeros(5, 1);
stage_th_res = zeros(5, 1);
work_sum = 0.0;
th_cert_sum = 0.0;
diss_sum = 0.0;
L_box = max(sp.domain(2) - sp.domain(1), sp.domain(4) - sp.domain(3));
lam1_N = (pi / L_box)^2;

for m = 1:5
    Sm = tab.S(m);
    g_row = tab.gamma(m, 1:m);
    t_row = tab.theta(m, 1:m);
    a_hat = (A_st(:, 1:m) * g_row') / Sm;
    b_hat = (B_st(:, 1:m) * g_row') / Sm;
    b_hat = b_hat - ((sp.m_vec' * b_hat) / sp.vol) * sp.one_c;
    rhs_Ee = Ge_st(:, 1:m) * t_row';

    % Warm start using previous stage
    a_init = A_st(:, m);
    [am, bm, Rm, it_m, res_m] = solve_stage( ...
        sp, a_init, a_hat, b_hat, rhs_Ee, Sm, dt, Bc_star, cache.th_stage{m}, Hbar, par, cT, opts);

    A_st(:, m+1) = am;
    B_st(:, m+1) = bm;
    ev_m = li2d_eval_operators(sp, am, bm, Hbar, par, 'energy');
    Ge_st(:, m+1) = ev_m.grad_Ee;

    stage_its(m) = it_m;
    stage_res(m) = res_m;

    % Two-component a posteriori residual-work certificate (Theorem 4.2 & Remark 4.1)
    da = am - A_st(:, m);
    rhs_t_m = Sm * (sp.Mc * b_hat) + (Sm * par.K) * proj_zero_load(sp, Bc_star * (am - a_hat));
    r_th_m = (Sm * sp.Mc + (dt * par.D) * sp.Sc) * bm - rhs_t_m;
    r_th_m = proj_zero_load(sp, r_th_m);
    stage_th_res(m) = norm(r_th_m, 2);
    th_cert_m = (cT / (2.0 * par.D * lam1_N * dt * Sm)) * max(0.0, r_th_m' * (sp.Mc_chol \ r_th_m));

    work_sum = work_sum + (Rm' * da) / dt;
    th_cert_sum = th_cert_sum + th_cert_m;
    diss_phase = (Sm / (2.0 * dt)) * par.rho * (da' * (sp.Mc * da));
    diss_sum = diss_sum + diss_phase;
end

a_new = A_st(:, 6);
b_new = B_st(:, 6);
ev_end = li2d_eval_operators(sp, a_new, b_new, Hbar, par, 'energy');
E_end = ev_end.E_I;

% Verify exact integrated enthalpy: T = b_new + (Hbar + K*<h(phi)>) * 1 => int(T - K*h) = vol*Hbar
H_check = sp.m_vec' * (b_new + ev_end.M_T * sp.one_c) - par.K * ev_end.h_int;
H_err = abs(H_check - sp.vol * Hbar);

work_bound = work_sum + th_cert_sum - diss_sum;
pred_converged = isfinite(pred_res) && (pred_res <= opts.tol);
stages_converged = all(isfinite(stage_res)) && all(stage_res <= opts.tol);
energy_ok = isfinite(E_end) && ((E_end - E0) <= 1e-13 * max(1.0, abs(E0)));
enth_ok = isfinite(H_err) && (H_err <= 1e-11 * max(1.0, sp.vol * max(1.0, abs(Hbar))));
cert_ok = isfinite(work_bound) && (work_bound <= 1e-12 * max(1.0, abs(E0)));
step_accepted = pred_converged && stages_converged && energy_ok && enth_ok && cert_ok;

info = struct('E0', E0, 'E1', E_end, 'dE', E_end - E0, ...
    'work_bound', work_bound, 'residual_work', work_sum, 'th_cert', th_cert_sum, 'phase_diss', diss_sum, ...
    'max_th_res', max(stage_th_res), 'max_th_flag', 0, ...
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
    [a_h, b_h, info1, cache_sub] = li2d_csrk_step(sp, a0, b0, Hbar, 0.5 * dt, par, tab, cache_sub, opts_sub);
    [a_2, b_2, info2, ~] = li2d_csrk_step(sp, a_h, b_h, Hbar, 0.5 * dt, par, tab, cache_sub, opts_sub);
    assert(info1.step_accepted && info2.step_accepted, ...
        '2D CSRK step rejected: full step and half-step retry failed acceptance gate.');
    a_new = a_2; b_new = b_2;
    info = info2;
    info.E0 = info1.E0;
    info.dE = info2.E1 - info1.E0;
    info.H_err = max(info1.H_err, info2.H_err);
    info.max_stage_res = max(info1.max_stage_res, info2.max_stage_res);
    info.max_th_res = max(info1.max_th_res, info2.max_th_res);
    info.work_bound = info1.work_bound + info2.work_bound;
    info.residual_work = info1.residual_work + info2.residual_work;
    info.th_cert = info1.th_cert + info2.th_cert;
    info.phase_diss = info1.phase_diss + info2.phase_diss;
    info.retried = true;
end
end

function [a, b, R, it, rel_res] = solve_stage(sp, a_init, a_hat, b_hat, rhs_Ee, Sm, k, Bc, th_chol, Hbar, par, cT, opts)
% Solve strictly convex stage minimization for phase a with exact Schur-eliminated thermal b(a).
% Stage objective J_stage(a) has gradient:
%   R(a) = rho*Sm*Mc*(a - a_hat) + k*cT*K*Bc'*b(a) + k*(grad_Ec(a) - rhs_Ee) = 0,
% where (Sm*Mc + k*D*Sc) b(a) = Sm*Mc*b_hat + Sm*K*P0'(Bc*(a - a_hat)).

a = a_init;
m_hat_rhs = Sm * (sp.Mc * b_hat);
scale_rank2 = k * cT * (par.K^2) / sp.vol;
scale_schur = k * cT * (par.K^2) * Sm;

    function b_val = solve_thermal(a_cur)
        rhs_t = m_hat_rhs + (Sm * par.K) * proj_zero_load(sp, Bc * (a_cur - a_hat));
        b_val = th_chol \ rhs_t;
        b_val = b_val - ((sp.m_vec' * b_val) / sp.vol) * sp.one_c;
    end

    function [obj, R_val, ev_val, b_val] = eval_obj_res(a_cur, need_hess)
        b_val = solve_thermal(a_cur);
        mode = 'energy';
        if need_hess, mode = 'full'; end
        ev_val = li2d_eval_operators(sp, a_cur, b_val, Hbar, par, mode);
        da_h = a_cur - a_hat;
        % Stage convex functional (up to additive constant independent of a):
        % F_stage(a) = 0.5*rho*Sm*||a-a_hat||_M^2 + k*(E_c_phase(a) - rhs_Ee'*a)
        %            + 0.5*k*cT*(b_val'*(Mc*b_val) + (k*D/Sm)*b_val'*(Sc*b_val))
        % Note: thermal part equals 0.5*Sm*||b-b_hat - K*B*(a-a_hat)||_{K_c^-1}^2 + 0.5*k*cT*||b||_M^2
        % Verify exact derivative wrt a:
        % d/da [0.5*(k*cT/Sm)*(Sm*b'*(Mc*b) + k*D*b'*(Sc*b))]? Let's use direct identity:
        % At b = b(a), (Sm*Mc + k*D*Sc)*b = rhs(a), so
        % Phi_th(a) = 0.5*k*cT*(b'*(Mc*b) + (k*D/Sm)*b'*(Sc*b))? Check derivative:
        % dPhi_th/da = (k*cT/Sm) * b' * (Sm*Mc + k*D*Sc) * db/da = (k*cT/Sm) * b' * (Sm*K*P0'*Bc) = k*cT*K * b'*Bc!
        % EXACT!! Because b is zero-mean so b'*P0' = b'!
        E_c_phase = ev_val.E_c - 0.5 * cT * (b_val' * (sp.Mc * b_val));
        Phi_th = 0.5 * k * cT * (b_val' * (sp.Mc * b_val) + (k * par.D / Sm) * (b_val' * (sp.Sc * b_val)));
        obj = 0.5 * par.rho * Sm * (da_h' * (sp.Mc * da_h)) + Phi_th + k * (E_c_phase - rhs_Ee' * a_cur);
        R_val = par.rho * Sm * (sp.Mc * da_h) + (k * cT * par.K) * (Bc' * b_val) + k * (ev_val.grad_Ec - rhs_Ee);
    end

scale_norm = max(1.0, norm(sp.m_vec, 2) * (par.rho * Sm + k / par.eps^2));
[obj, R, ev, b] = eval_obj_res(a, true);
rel_res = norm(R, 2) / scale_norm;

for it = 0:opts.max_newton
    if rel_res <= opts.tol
        break;
    end
    % Build sparse SPD preconditioner P = rho*Sm*Mc + k*H_loc
    P_mat = par.rho * Sm * sp.Mc + k * ev.H_loc;
    P_mat = 0.5 * (P_mat + P_mat');
    P_chol = decomposition(P_mat, 'chol');

    gh = ev.g_h;
    gG = ev.g_G;

    % Exact SPD Hessian matvec: (P_mat + scale_schur*B0'*A_th^-1*B0 + scale_rank2*(gh*gh'+gG*gG'))*v
    H_mv = @(v) apply_stage_hess(v, P_mat, Bc, th_chol, sp, scale_schur, scale_rank2, gh, gG);
    M_pre = @(v) P_chol \ v;

    [step, ~] = pcg(H_mv, -R, opts.pcg_tol, opts.pcg_maxit, M_pre);

    % Ensure descent direction
    slope = R' * step;
    if slope >= 0
        step = -(P_chol \ R);
        slope = R' * step;
    end

    % Armijo backtracking line search on exact strictly convex stage potential
    alpha = 1.0;
    for ls = 1:15
        a_try = a + alpha * step;
        [obj_try, R_try, ev_try, b_try] = eval_obj_res(a_try, false);
        if obj_try <= obj + 1e-4 * alpha * slope || norm(R_try, 2) < 0.99 * norm(R, 2)
            a = a_try;
            obj = obj_try;
            R = R_try;
            b = b_try;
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

function y = apply_stage_hess(v, P_mat, Bc, th_chol, sp, scale_schur, scale_rank2, gh, gG)
y = P_mat * v;
if scale_schur > 0
    z = proj_zero_load(sp, Bc * v);
    w = th_chol \ z;
    w = w - ((sp.m_vec' * w) / sp.vol) * sp.one_c;
    y = y + scale_schur * (Bc' * w);
end
y = y + scale_rank2 * (gh * (gh' * v) + gG * (gG' * v));
end

function z = proj_zero_load(sp, load)
z = load - ((sp.one_c' * load) / sp.vol) * sp.m_vec;
end
