function plot_exp1_figures(mat_path, out_dir)
%PLOT_EXP1_FIGURES Generate publication-quality 3-panel accuracy figure for Example 1.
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
if nargin < 1, mat_path = 'results_exp1/exp1_accuracy_2d.mat'; end
if nargin < 2, out_dir = 'paper_figures'; end
if ~exist(out_dir, 'dir'), mkdir(out_dir); end

S = load(mat_path);
res = S.res;

fig = figure('Units', 'inches', 'Position', [1, 1, 12.2, 3.9], 'Color', 'w', 'Visible', 'off');
tl = tiledlayout(1, 3, 'TileSpacing', 'compact', 'Padding', 'compact');

% Panel (a): Temporal 2nd-order convergence on mixed hp quadtree
nexttile;
tm = res.time.m4;
loglog(tm.dts, tm.err_phi, '-o', 'LineWidth', 1.7, 'MarkerSize', 6, 'Color', [0.00, 0.45, 0.74], 'DisplayName', '$\|\phi-\phi_{\mathrm{ref}}\|_{L^2}$');
hold on;
loglog(tm.dts, tm.err_T, '-s', 'LineWidth', 1.7, 'MarkerSize', 6, 'Color', [0.85, 0.33, 0.10], 'DisplayName', '$\|T-T_{\mathrm{ref}}\|_{L^2}$');
loglog(tm.dts, tm.err_H, '-^', 'LineWidth', 1.7, 'MarkerSize', 6, 'Color', [0.13, 0.55, 0.13], 'DisplayName', '$\|H-H_{\mathrm{ref}}\|_{L^2}$');
% O(k^2) reference slope
dt_ref = [tm.dts(end), tm.dts(1)];
y_ref = 1.6 * tm.err_phi(1) * (dt_ref / tm.dts(1)).^2;
loglog(dt_ref, y_ref, 'k--', 'LineWidth', 1.2, 'DisplayName', '$O(k^2)$');
grid on; box on;
xlabel({'Time step $k$', '(a) Temporal convergence (mixed $hp$ mesh)'}, 'Interpreter', 'latex', 'FontSize', 10.5);
ylabel('$L^2$ error at $T_f = 0.008$', 'Interpreter', 'latex', 'FontSize', 10.5);
legend('Interpreter', 'latex', 'Location', 'southeast', 'FontSize', 8.5, 'Box', 'off');
set(gca, 'FontSize', 9.5);

% Panel (b): Spatial h-refinement (Q2 and Q3)
nexttile;
q2 = res.h_ref.Q2; q3 = res.h_ref.Q3;
loglog(q2.hs, q2.err_phi, '-o', 'LineWidth', 1.7, 'MarkerSize', 6, 'Color', [0.00, 0.45, 0.74], 'DisplayName', '$Q_2:\,\phi$');
hold on;
loglog(q2.hs, q2.err_T, '--o', 'LineWidth', 1.4, 'MarkerSize', 5.5, 'Color', [0.30, 0.65, 0.90], 'DisplayName', '$Q_2:\,T$');
loglog(q3.hs, q3.err_phi, '-s', 'LineWidth', 1.7, 'MarkerSize', 6, 'Color', [0.85, 0.33, 0.10], 'DisplayName', '$Q_3:\,\phi$');
loglog(q3.hs, q3.err_T, '--s', 'LineWidth', 1.4, 'MarkerSize', 5.5, 'Color', [0.93, 0.60, 0.20], 'DisplayName', '$Q_3:\,T$');
% Reference slopes O(h^3) and O(h^4)
h_line = [q2.hs(end), q2.hs(2)];
loglog(h_line, 0.35 * q2.err_phi(2) * (h_line / q2.hs(2)).^3, 'k:', 'LineWidth', 1.2, 'DisplayName', '$O(h^3)$');
loglog(h_line, 0.25 * q3.err_phi(2) * (h_line / q3.hs(2)).^4, 'k-.', 'LineWidth', 1.2, 'DisplayName', '$O(h^4)$');
grid on; box on;
xlabel({'Element size $h$', '(b) Spatial $h$-refinement ($Q_2, Q_3$)'}, 'Interpreter', 'latex', 'FontSize', 10.5);
ylabel('$L^2$ spatial error', 'Interpreter', 'latex', 'FontSize', 10.5);
legend('Interpreter', 'latex', 'Location', 'southeast', 'FontSize', 8, 'NumColumns', 2, 'Box', 'off');
set(gca, 'FontSize', 9.5);

% Panel (c): Spectral p-refinement (2x2 elements, p = 2..8)
nexttile;
pr = res.p_ref;
semilogy(pr.ps, pr.err_phi, '-o', 'LineWidth', 1.8, 'MarkerSize', 6.5, 'Color', [0.00, 0.45, 0.74], 'DisplayName', '$\|\phi_h-\phi_*\|_{L^2}$');
hold on;
semilogy(pr.ps, pr.err_T, '-s', 'LineWidth', 1.8, 'MarkerSize', 6.5, 'Color', [0.85, 0.33, 0.10], 'DisplayName', '$\|T_h-T_*\|_{L^2}$');
grid on; box on;
xlim([1.7, 8.3]);
xticks(2:8);
xlabel({'Polynomial degree $p$', '(c) Spectral $p$-refinement ($2\times 2$ mesh)'}, 'Interpreter', 'latex', 'FontSize', 10.5);
ylabel('$L^2$ spatial error', 'Interpreter', 'latex', 'FontSize', 10.5);
legend('Interpreter', 'latex', 'Location', 'southwest', 'FontSize', 9, 'Box', 'off');
set(gca, 'FontSize', 9.5);

exportgraphics(fig, fullfile(out_dir, 'fig_exp1_accuracy.pdf'), 'ContentType', 'vector');
exportgraphics(fig, fullfile(out_dir, 'fig_exp1_accuracy.png'), 'Resolution', 300);
close(fig);
fprintf('Generated %s/fig_exp1_accuracy.pdf\n', out_dir);
end
