function fig12_ablation_pareto(cmp_dir, fig_dir)
%FIG12_ABLATION_PARETO Generate publication-grade 2x2 log-log Accuracy-vs-Cost
% (Pareto frontier) figure for both 2D (Table 6, L6Q4 ref) and 3D (Table 8, L5Q4 ref)
% equal-condition spatial ablation studies. All sub-titles placed below subplots.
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
if nargin < 1 || isempty(cmp_dir), cmp_dir = fullfile(repo_root, 'results'); end
if nargin < 2 || isempty(fig_dir), fig_dir = fullfile(repo_root, 'figures', 'output'); end
if ~exist(fig_dir, 'dir'), mkdir(fig_dir); end

a2 = jsondecode(fileread(fullfile(cmp_dir, 'equal_condition_accuracy_L6Q4ref.json')));
a3 = jsondecode(fileread(fullfile(cmp_dir, 'equal_condition_3d_ablation.json')));

fig = figure('Visible', 'off', 'Color', 'w', 'Units', 'inches', 'Position', [1, 1, 11.8, 7.8]);
tl = tiledlayout(2, 2, 'TileSpacing', 'compact', 'Padding', 'compact');

c_unif = [0.42, 0.42, 0.46];
c_abl  = [0.58, 0.24, 0.62];
c_par  = [0.00, 0.42, 0.72];
c_star = [0.88, 0.22, 0.12];

%% ==================== PANEL (a): 2D Error vs. DOFs ====================
ax1 = nexttile(tl, 1); hold(ax1, 'on');
u2_dofs = [a2.unif_L4Q2.dofs_avg, a2.unif_L4Q3.dofs_avg, a2.unif_L6Q3.dofs_avg];
u2_err  = [a2.unif_L4Q2.err_phi_l2, a2.unif_L4Q3.err_phi_l2, a2.unif_L6Q3.err_phi_l2];
h_unif = loglog(ax1, u2_dofs, u2_err, '--s', 'Color', c_unif, 'LineWidth', 1.4, ...
    'MarkerSize', 6.5, 'MarkerFaceColor', [0.85, 0.85, 0.88], 'DisplayName', 'Uniform grids');

% Pareto curve in 2D: h-only Q1 -> [-0.90] -> Full hp -> [-0.999] -> h-only Q3
p2_dofs = [a2.h_only_L6Q1.dofs_avg, a2.band_90.dofs_avg, a2.full_hp.dofs_avg, a2.band_999.dofs_avg, a2.h_only_L6Q3.dofs_avg];
p2_err  = [a2.h_only_L6Q1.err_phi_l2, a2.band_90.err_phi_l2, a2.full_hp.err_phi_l2, a2.band_999.err_phi_l2, a2.h_only_L6Q3.err_phi_l2];
h_par = loglog(ax1, p2_dofs, p2_err, '-o', 'Color', c_par, 'LineWidth', 1.8, ...
    'MarkerSize', 5.5, 'MarkerFaceColor', [0.70, 0.86, 0.98], 'DisplayName', '$2{:}1$-balanced $hp$ frontier');

% Stripped / partial variants
s2_dofs = [a2.p_only_L4.dofs_avg, a2.no_halo.dofs_avg];
s2_err  = [a2.p_only_L4.err_phi_l2, a2.no_halo.err_phi_l2];
h_abl = loglog(ax1, s2_dofs, s2_err, 'd', 'Color', c_abl, 'LineWidth', 1.3, ...
    'MarkerSize', 6.5, 'MarkerFaceColor', [0.92, 0.82, 0.95], 'DisplayName', 'Partial ($p$-only / no halo)');

% Highlight Full hp star
h_star = loglog(ax1, a2.full_hp.dofs_avg, a2.full_hp.err_phi_l2, 'p', 'Color', 'k', ...
    'MarkerFaceColor', c_star, 'MarkerSize', 13, 'LineWidth', 1.0, 'DisplayName', 'Proposed Full $hp$ ($[-0.98,0.98]$)');

% Clean non-overlapping labels
text(ax1, a2.unif_L4Q2.dofs_avg*1.12, a2.unif_L4Q2.err_phi_l2*1.25, 'Unif.\ $L_4Q_2$', 'Interpreter', 'latex', 'FontSize', 8.0, 'Color', c_unif);
text(ax1, a2.unif_L4Q3.dofs_avg*1.15, a2.unif_L4Q3.err_phi_l2*1.15, 'Unif.\ $L_4Q_3$', 'Interpreter', 'latex', 'FontSize', 8.0, 'Color', c_unif);
text(ax1, a2.unif_L6Q3.dofs_avg*0.72, a2.unif_L6Q3.err_phi_l2*1.45, 'Unif.\ $L_6Q_3$', 'Interpreter', 'latex', 'FontSize', 8.0, 'Color', c_unif, 'HorizontalAlignment', 'right');
text(ax1, a2.p_only_L4.dofs_avg*0.86, a2.p_only_L4.err_phi_l2*0.62, '$p$-only', 'Interpreter', 'latex', 'FontSize', 8.0, 'Color', c_abl, 'HorizontalAlignment', 'center');
text(ax1, a2.h_only_L6Q1.dofs_avg*1.05, a2.h_only_L6Q1.err_phi_l2*1.55, '$h$-only $Q_1$', 'Interpreter', 'latex', 'FontSize', 8.0, 'Color', c_par);
text(ax1, a2.band_90.dofs_avg*0.82, a2.band_90.err_phi_l2*1.40, '$[-0.90]$', 'Interpreter', 'latex', 'FontSize', 7.8, 'Color', c_par, 'HorizontalAlignment', 'right');
text(ax1, a2.no_halo.dofs_avg*0.80, a2.no_halo.err_phi_l2*0.72, 'no halo', 'Interpreter', 'latex', 'FontSize', 7.8, 'Color', c_abl, 'HorizontalAlignment', 'right');
text(ax1, a2.full_hp.dofs_avg*1.22, a2.full_hp.err_phi_l2*1.32, '\textbf{Full $hp$}', 'Interpreter', 'latex', 'FontSize', 8.5, 'Color', c_star);
text(ax1, a2.band_999.dofs_avg*1.18, a2.band_999.err_phi_l2*1.15, '$[-0.999]$', 'Interpreter', 'latex', 'FontSize', 7.8, 'Color', c_par);
text(ax1, a2.h_only_L6Q3.dofs_avg*1.18, a2.h_only_L6Q3.err_phi_l2*0.82, '$h$-only $Q_3$', 'Interpreter', 'latex', 'FontSize', 8.0, 'Color', c_par);

% Horizontal arrow showing 38x DOF saving at matched L6Q3 accuracy
plot(ax1, [a2.h_only_L6Q3.dofs_avg*1.12, a2.unif_L6Q3.dofs_avg*0.88], [a2.unif_L6Q3.err_phi_l2, a2.unif_L6Q3.err_phi_l2], ...
    ':', 'Color', [0.25 0.25 0.25], 'LineWidth', 1.1);
text(ax1, sqrt(a2.h_only_L6Q3.dofs_avg * a2.unif_L6Q3.dofs_avg), a2.unif_L6Q3.err_phi_l2*0.58, ...
    '$38\times$ fewer DOFs', 'Interpreter', 'latex', 'FontSize', 7.8, 'HorizontalAlignment', 'center', 'Color', [0.2 0.2 0.2]);

set(ax1, 'XScale', 'log', 'YScale', 'log');
xlim(ax1, [80, 7e4]); ylim(ax1, [1e-5, 8e-2]);
grid(ax1, 'on'); box(ax1, 'on');
ylabel(ax1, '2D Phase error $\|\phi-\phi_{\mathrm{ref}}\|_{L^2}$', 'Interpreter', 'latex', 'FontSize', 9.8);
xlabel(ax1, {'Average conforming DOFs $N_{\mathrm{conf}}$', '(a) 2D spatial accuracy vs.\ DOFs ($L_6Q_4$ ref.)'}, 'Interpreter', 'latex', 'FontSize', 9.8);

%% ==================== PANEL (b): 2D Error vs. Wall Time ====================
ax2 = nexttile(tl, 2); hold(ax2, 'on');
u2_w = [a2.unif_L4Q2.wall_s, a2.unif_L4Q3.wall_s, a2.unif_L6Q3.wall_s];
loglog(ax2, u2_w, u2_err, '--s', 'Color', c_unif, 'LineWidth', 1.4, 'MarkerSize', 6.5, 'MarkerFaceColor', [0.85, 0.85, 0.88]);
p2_w = [a2.h_only_L6Q1.wall_s, a2.band_90.wall_s, a2.full_hp.wall_s, a2.band_999.wall_s, a2.h_only_L6Q3.wall_s];
loglog(ax2, p2_w, p2_err, '-o', 'Color', c_par, 'LineWidth', 1.8, 'MarkerSize', 5.5, 'MarkerFaceColor', [0.70, 0.86, 0.98]);
s2_w = [a2.p_only_L4.wall_s, a2.no_halo.wall_s];
loglog(ax2, s2_w, s2_err, 'd', 'Color', c_abl, 'LineWidth', 1.3, 'MarkerSize', 6.5, 'MarkerFaceColor', [0.92, 0.82, 0.95]);
loglog(ax2, a2.full_hp.wall_s, a2.full_hp.err_phi_l2, 'p', 'Color', 'k', 'MarkerFaceColor', c_star, 'MarkerSize', 13, 'LineWidth', 1.0);

text(ax2, a2.unif_L4Q2.wall_s*1.12, a2.unif_L4Q2.err_phi_l2*1.25, 'Unif.\ $L_4Q_2$', 'Interpreter', 'latex', 'FontSize', 8.0, 'Color', c_unif);
text(ax2, a2.unif_L4Q3.wall_s*1.14, a2.unif_L4Q3.err_phi_l2*1.15, 'Unif.\ $L_4Q_3$', 'Interpreter', 'latex', 'FontSize', 8.0, 'Color', c_unif);
text(ax2, a2.unif_L6Q3.wall_s*0.72, a2.unif_L6Q3.err_phi_l2*1.45, 'Unif.\ $L_6Q_3$', 'Interpreter', 'latex', 'FontSize', 8.0, 'Color', c_unif, 'HorizontalAlignment', 'right');
text(ax2, a2.p_only_L4.wall_s*0.92, a2.p_only_L4.err_phi_l2*0.60, '$p$-only', 'Interpreter', 'latex', 'FontSize', 8.0, 'Color', c_abl, 'HorizontalAlignment', 'right');
text(ax2, a2.h_only_L6Q1.wall_s*1.05, a2.h_only_L6Q1.err_phi_l2*1.55, '$h$-only $Q_1$', 'Interpreter', 'latex', 'FontSize', 8.0, 'Color', c_par);
text(ax2, a2.band_90.wall_s*0.88, a2.band_90.err_phi_l2*1.45, '$[-0.90]$', 'Interpreter', 'latex', 'FontSize', 7.8, 'Color', c_par, 'HorizontalAlignment', 'right');
text(ax2, a2.no_halo.wall_s*0.86, a2.no_halo.err_phi_l2*0.72, 'no halo', 'Interpreter', 'latex', 'FontSize', 7.8, 'Color', c_abl, 'HorizontalAlignment', 'right');
text(ax2, a2.full_hp.wall_s*1.18, a2.full_hp.err_phi_l2*1.28, '\textbf{Full $hp$}', 'Interpreter', 'latex', 'FontSize', 8.5, 'Color', c_star);
text(ax2, a2.band_999.wall_s*1.18, a2.band_999.err_phi_l2*1.12, '$[-0.999]$', 'Interpreter', 'latex', 'FontSize', 7.8, 'Color', c_par);
text(ax2, a2.h_only_L6Q3.wall_s*1.18, a2.h_only_L6Q3.err_phi_l2*0.82, '$h$-only $Q_3$', 'Interpreter', 'latex', 'FontSize', 8.0, 'Color', c_par);

% Vertical arrow showing 117x accuracy gain at ~6s equal wall time
plot(ax2, [a2.unif_L4Q2.wall_s, a2.full_hp.wall_s], [a2.unif_L4Q2.err_phi_l2*0.75, a2.full_hp.err_phi_l2*1.45], ...
    ':', 'Color', c_star, 'LineWidth', 1.2);
text(ax2, a2.full_hp.wall_s*1.25, sqrt(a2.unif_L4Q2.err_phi_l2 * a2.full_hp.err_phi_l2)*0.95, ...
    {'$117\times$ lower error', 'at equal $\sim 6$\,s time'}, 'Interpreter', 'latex', 'FontSize', 7.8, 'Color', c_star);
% Horizontal arrow showing 46.5x speedup at matched L6Q3 accuracy
plot(ax2, [a2.h_only_L6Q3.wall_s*1.15, a2.unif_L6Q3.wall_s*0.88], [a2.unif_L6Q3.err_phi_l2, a2.unif_L6Q3.err_phi_l2], ...
    ':', 'Color', [0.25 0.25 0.25], 'LineWidth', 1.1);
text(ax2, sqrt(a2.h_only_L6Q3.wall_s * a2.unif_L6Q3.wall_s), a2.unif_L6Q3.err_phi_l2*0.58, ...
    '$46.5\times$ speedup', 'Interpreter', 'latex', 'FontSize', 7.8, 'HorizontalAlignment', 'center', 'Color', [0.2 0.2 0.2]);

set(ax2, 'XScale', 'log', 'YScale', 'log');
xlim(ax2, [1.5, 600]); ylim(ax2, [1e-5, 8e-2]);
grid(ax2, 'on'); box(ax2, 'on');
ylabel(ax2, '2D Phase error $\|\phi-\phi_{\mathrm{ref}}\|_{L^2}$', 'Interpreter', 'latex', 'FontSize', 9.8);
xlabel(ax2, {'Wall-clock time (s)', '(b) 2D spatial accuracy vs.\ runtime ($L_6Q_4$ ref.)'}, 'Interpreter', 'latex', 'FontSize', 9.8);

%% ==================== PANEL (c): 3D Error vs. DOFs ====================
ax3 = nexttile(tl, 3); hold(ax3, 'on');
u3_dofs = [a3.unif_L3Q2.dofs_avg, a3.unif_L3Q3.dofs_avg];
u3_err  = [a3.unif_L3Q2.err_phi_l2, a3.unif_L3Q3.err_phi_l2];
loglog(ax3, u3_dofs, u3_err, '--s', 'Color', c_unif, 'LineWidth', 1.4, 'MarkerSize', 6.5, 'MarkerFaceColor', [0.85, 0.85, 0.88]);

p3_dofs = [a3.h_only_L5Q1.dofs_avg, a3.band_90.dofs_avg, a3.full_hp.dofs_avg, a3.band_999.dofs_avg, a3.h_only_L5Q3.dofs_avg];
p3_err  = [a3.h_only_L5Q1.err_phi_l2, a3.band_90.err_phi_l2, a3.full_hp.err_phi_l2, a3.band_999.err_phi_l2, a3.h_only_L5Q3.err_phi_l2];
loglog(ax3, p3_dofs, p3_err, '-o', 'Color', c_par, 'LineWidth', 1.8, 'MarkerSize', 5.5, 'MarkerFaceColor', [0.70, 0.86, 0.98]);

s3_dofs = [a3.p_only_L3.dofs_avg, a3.no_halo.dofs_avg];
s3_err  = [a3.p_only_L3.err_phi_l2, a3.no_halo.err_phi_l2];
loglog(ax3, s3_dofs, s3_err, 'd', 'Color', c_abl, 'LineWidth', 1.3, 'MarkerSize', 6.5, 'MarkerFaceColor', [0.92, 0.82, 0.95]);
loglog(ax3, a3.full_hp.dofs_avg, a3.full_hp.err_phi_l2, 'p', 'Color', 'k', 'MarkerFaceColor', c_star, 'MarkerSize', 13, 'LineWidth', 1.0);

text(ax3, a3.unif_L3Q2.dofs_avg*0.95, a3.unif_L3Q2.err_phi_l2*1.28, 'Unif.\ $L_3Q_2$', 'Interpreter', 'latex', 'FontSize', 8.0, 'Color', c_unif, 'HorizontalAlignment', 'center');
text(ax3, a3.unif_L3Q3.dofs_avg*0.95, a3.unif_L3Q3.err_phi_l2*1.32, 'Unif.\ $L_3Q_3$', 'Interpreter', 'latex', 'FontSize', 8.0, 'Color', c_unif, 'HorizontalAlignment', 'right');
text(ax3, a3.p_only_L3.dofs_avg*1.12, a3.p_only_L3.err_phi_l2*1.18, '$p$-only ($L_3$)', 'Interpreter', 'latex', 'FontSize', 8.0, 'Color', c_abl);
text(ax3, a3.h_only_L5Q1.dofs_avg*1.08, a3.h_only_L5Q1.err_phi_l2*1.22, '$h$-only $Q_1$', 'Interpreter', 'latex', 'FontSize', 8.0, 'Color', c_par);
text(ax3, a3.no_halo.dofs_avg*0.86, a3.no_halo.err_phi_l2*1.35, 'no halo', 'Interpreter', 'latex', 'FontSize', 7.8, 'Color', c_abl, 'HorizontalAlignment', 'right');
text(ax3, a3.band_90.dofs_avg*0.82, a3.band_90.err_phi_l2*0.72, '$[-0.90]$', 'Interpreter', 'latex', 'FontSize', 7.8, 'Color', c_par, 'HorizontalAlignment', 'right');
text(ax3, a3.full_hp.dofs_avg*1.02, a3.full_hp.err_phi_l2*0.64, '\textbf{Full $hp$}', 'Interpreter', 'latex', 'FontSize', 8.5, 'Color', c_star, 'HorizontalAlignment', 'center');
text(ax3, a3.band_999.dofs_avg*1.00, a3.band_999.err_phi_l2*1.35, '$[-0.999]$', 'Interpreter', 'latex', 'FontSize', 7.8, 'Color', c_par, 'HorizontalAlignment', 'center');
text(ax3, a3.h_only_L5Q3.dofs_avg*1.08, a3.h_only_L5Q3.err_phi_l2*0.70, '$h$-only $Q_3$', 'Interpreter', 'latex', 'FontSize', 8.0, 'Color', c_par, 'HorizontalAlignment', 'center');

% Callout box highlighting the 3D flat plateau (4.7x fewer DOFs within 0.4% error)
text(ax3, sqrt(a3.full_hp.dofs_avg * a3.h_only_L5Q3.dofs_avg), a3.full_hp.err_phi_l2*2.25, ...
    {'$4.7\times$ fewer DOFs than $h$-only $Q_3$', 'within $0.4\%$ error'}, ...
    'Interpreter', 'latex', 'FontSize', 8.0, 'HorizontalAlignment', 'center', 'Color', c_star, ...
    'BackgroundColor', [1, 0.97, 0.96], 'EdgeColor', c_star, 'Margin', 2.5);

set(ax3, 'XScale', 'log', 'YScale', 'log');
xlim(ax3, [180, 2.8e4]); ylim(ax3, [7e-3, 6e-1]);
grid(ax3, 'on'); box(ax3, 'on');
ylabel(ax3, '3D Phase error $\|\phi-\phi_{\mathrm{ref}}\|_{L^2}$', 'Interpreter', 'latex', 'FontSize', 9.8);
xlabel(ax3, {'Average octant DOFs $N_{\mathrm{oct}}$', '(c) 3D spatial accuracy vs.\ DOFs ($L_5Q_4$ ref.)'}, 'Interpreter', 'latex', 'FontSize', 9.8);

%% ==================== PANEL (d): 3D Error vs. Wall Time ====================
ax4 = nexttile(tl, 4); hold(ax4, 'on');
u3_w = [a3.unif_L3Q2.wall_s, a3.unif_L3Q3.wall_s];
loglog(ax4, u3_w, u3_err, '--s', 'Color', c_unif, 'LineWidth', 1.4, 'MarkerSize', 6.5, 'MarkerFaceColor', [0.85, 0.85, 0.88]);
p3_w = [a3.h_only_L5Q1.wall_s, a3.band_90.wall_s, a3.full_hp.wall_s, a3.band_999.wall_s, a3.h_only_L5Q3.wall_s];
loglog(ax4, p3_w, p3_err, '-o', 'Color', c_par, 'LineWidth', 1.8, 'MarkerSize', 5.5, 'MarkerFaceColor', [0.70, 0.86, 0.98]);
s3_w = [a3.p_only_L3.wall_s, a3.no_halo.wall_s];
loglog(ax4, s3_w, s3_err, 'd', 'Color', c_abl, 'LineWidth', 1.3, 'MarkerSize', 6.5, 'MarkerFaceColor', [0.92, 0.82, 0.95]);
loglog(ax4, a3.full_hp.wall_s, a3.full_hp.err_phi_l2, 'p', 'Color', 'k', 'MarkerFaceColor', c_star, 'MarkerSize', 13, 'LineWidth', 1.0);

text(ax4, a3.unif_L3Q2.wall_s*0.95, a3.unif_L3Q2.err_phi_l2*1.28, 'Unif.\ $L_3Q_2$', 'Interpreter', 'latex', 'FontSize', 8.0, 'Color', c_unif, 'HorizontalAlignment', 'center');
text(ax4, a3.unif_L3Q3.wall_s*0.92, a3.unif_L3Q3.err_phi_l2*1.32, 'Unif.\ $L_3Q_3$', 'Interpreter', 'latex', 'FontSize', 8.0, 'Color', c_unif, 'HorizontalAlignment', 'right');
text(ax4, a3.p_only_L3.wall_s*1.12, a3.p_only_L3.err_phi_l2*1.18, '$p$-only ($L_3$)', 'Interpreter', 'latex', 'FontSize', 8.0, 'Color', c_abl);
text(ax4, a3.h_only_L5Q1.wall_s*1.08, a3.h_only_L5Q1.err_phi_l2*1.22, '$h$-only $Q_1$', 'Interpreter', 'latex', 'FontSize', 8.0, 'Color', c_par);
text(ax4, a3.no_halo.wall_s*0.88, a3.no_halo.err_phi_l2*1.35, 'no halo', 'Interpreter', 'latex', 'FontSize', 7.8, 'Color', c_abl, 'HorizontalAlignment', 'right');
text(ax4, a3.band_90.wall_s*0.86, a3.band_90.err_phi_l2*0.70, '$[-0.90]$', 'Interpreter', 'latex', 'FontSize', 7.8, 'Color', c_par, 'HorizontalAlignment', 'right');
text(ax4, a3.full_hp.wall_s*1.05, a3.full_hp.err_phi_l2*0.64, '\textbf{Full $hp$}', 'Interpreter', 'latex', 'FontSize', 8.5, 'Color', c_star, 'HorizontalAlignment', 'center');
text(ax4, a3.band_999.wall_s*1.02, a3.band_999.err_phi_l2*1.35, '$[-0.999]$', 'Interpreter', 'latex', 'FontSize', 7.8, 'Color', c_par, 'HorizontalAlignment', 'center');
text(ax4, a3.h_only_L5Q3.wall_s*1.10, a3.h_only_L5Q3.err_phi_l2*0.70, '$h$-only $Q_3$', 'Interpreter', 'latex', 'FontSize', 8.0, 'Color', c_par, 'HorizontalAlignment', 'center');

text(ax4, 155, a3.full_hp.err_phi_l2*2.50, ...
    {'$2.8\times$ faster than $h$-only $Q_3$', '$14.7\times$ faster \& $11.8\times$ tighter', 'than Unif.\ $L_3Q_3$'}, ...
    'Interpreter', 'latex', 'FontSize', 7.8, 'HorizontalAlignment', 'center', 'Color', c_star, ...
    'BackgroundColor', [1, 0.97, 0.96], 'EdgeColor', c_star, 'Margin', 2.5);

set(ax4, 'XScale', 'log', 'YScale', 'log');
xlim(ax4, [15, 950]); ylim(ax4, [7e-3, 6e-1]);
grid(ax4, 'on'); box(ax4, 'on');
ylabel(ax4, '3D Phase error $\|\phi-\phi_{\mathrm{ref}}\|_{L^2}$', 'Interpreter', 'latex', 'FontSize', 9.8);
xlabel(ax4, {'Wall-clock time (s)', '(d) 3D spatial accuracy vs.\ runtime ($L_5Q_4$ ref.)'}, 'Interpreter', 'latex', 'FontSize', 9.8);

% Single shared clean legend across the top
lgd = legend(ax1, [h_unif, h_abl, h_par, h_star], 'Interpreter', 'latex', ...
    'NumColumns', 2, 'FontSize', 8.8);
lgd.Layout.Tile = 'north';

out_pdf = fullfile(fig_dir, 'fig_ablation_pareto.pdf');
exportgraphics(fig, out_pdf, 'ContentType', 'vector');
close(fig);
fprintf('Saved Pareto figure to %s\n', out_pdf);
end
