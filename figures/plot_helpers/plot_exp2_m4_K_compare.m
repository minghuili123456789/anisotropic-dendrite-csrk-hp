function plot_exp2_m4_K_compare(out_dir, data_dir)
%PLOT_EXP2_M4_K_COMPARE Plot latent-heat K comparison (K=0.8, 1.0, 1.2) for 2D m=4 needle dendrites
% under homogeneous Neumann BCs, showing morphology sharpening, original discrete energy decay,
% and crystal solid area growth (matching Thesis Figs. 4.5-4.6 with original energy dissipation).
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
if nargin < 1 || isempty(out_dir), out_dir = fullfile('figures', 'output'); end
if nargin < 2 || isempty(data_dir), data_dir = fullfile('results', 'exp2_dendrites'); end
if ~exist(out_dir, 'dir'), mkdir(out_dir); end

files = {fullfile(data_dir, 'exp2_m4_K08_result.mat'), ...
         fullfile(data_dir, 'exp2_m4_K10_result.mat'), ...
         fullfile(data_dir, 'exp2_m4_K12_result.mat')};
Ks = [0.8, 1.0, 1.2];
cols = [0.00, 0.45, 0.74; 0.85, 0.33, 0.10; 0.13, 0.55, 0.13];

R = cell(3, 1);
for i = 1:3
    S = load(files{i});
    R{i} = S.res;
end

fig = figure('Units', 'inches', 'Position', [0.5, 0.5, 12.2, 4.3], 'Color', 'w', 'Visible', 'off');
tiledlayout(1, 3, 'TileSpacing', 'compact', 'Padding', 'compact');

% Panel (a): Overlaid final phi=0 contours for K=0.8, 1.0, 1.2 (showing branch narrowing & tip sharpening)
nexttile; hold on;
L = R{1}.cfg_run.L;
for i = 1:3
    sn = R{i}.snapshots{end};
    [Xg, Yg, Pfull] = sample_full_2d_local(sn, 360);
    contour(Xg, Yg, Pfull', [0, 0], 'Color', cols(i,:), 'LineWidth', 1.8, ...
        'DisplayName', sprintf('$K=%.1f\\;(t=%.1f)\\;$', Ks(i), sn.t));
end
axis equal tight; box on; grid on;
xlim([-L, L]); ylim([-L, L]);
xlabel({'$x$', '(a) Effect of latent heat $K$ on $\{\phi=0\}$'}, 'Interpreter', 'latex', 'FontSize', 10.2);
ylabel('$y$', 'Interpreter', 'latex', 'FontSize', 10.5);
lg1 = legend('Interpreter', 'latex', 'Location', 'southwest', 'FontSize', 7.3);
lg1.ItemTokenSize = [11, 6];
set(gca, 'FontSize', 9.5);

% Panel (b): Original discrete energy decay for all three K values
nexttile; hold on;
for i = 1:3
    h = R{i}.hist;
    plot(h.t, h.E / h.E(1), '-', 'Color', cols(i,:), 'LineWidth', 1.8, ...
        'DisplayName', sprintf('$K=%.1f\\;$', Ks(i)));
end
xlabel({'Time $t$', '(b) Monotone decay of original energy'}, 'Interpreter', 'latex', 'FontSize', 10.2);
ylabel('Normalized original energy $\mathcal{E}_I(t)/\mathcal{E}_I(0)$', 'Interpreter', 'latex', 'FontSize', 10);
grid on; box on;
lg2 = legend('Interpreter', 'latex', 'Location', 'southwest', 'FontSize', 8.0);
lg2.ItemTokenSize = [12, 6];
set(gca, 'FontSize', 9.5);

% Panel (c): Tip radius vs valley radius showing sharper aspect ratio as K increases
nexttile; hold on;
for i = 1:3
    h = R{i}.hist;
    plot(h.t, h.r_tip ./ max(h.r_val, 1e-6), '-', 'Color', cols(i,:), 'LineWidth', 1.8, ...
        'DisplayName', sprintf('$K=%.1f$ (final $%.2f$)\\,\\,', Ks(i), h.r_tip(end)/max(h.r_val(end),1e-6)));
end
xlabel({'Time $t$', '(c) Branch slenderness vs.\ $K$'}, 'Interpreter', 'latex', 'FontSize', 10.2);
ylabel('Anisotropic aspect ratio $r_{\mathrm{tip}}/r_{\mathrm{val}}$', 'Interpreter', 'latex', 'FontSize', 10);
grid on; box on;
lg3 = legend('Interpreter', 'latex', 'Location', 'northwest', 'FontSize', 7.8);
lg3.ItemTokenSize = [12, 6];
set(gca, 'FontSize', 9.5);

exportgraphics(fig, fullfile(out_dir, 'fig_exp2_m4_K_compare.pdf'), 'Resolution', 320);
exportgraphics(fig, fullfile(out_dir, 'fig_exp2_m4_K_compare.png'), 'Resolution', 320);
close(fig);
fprintf('Generated fig_exp2_m4_K_compare in %s\n', out_dir);
end

function [Xg, Yg, Pfull] = sample_full_2d_local(sn, ng)
dom = sn.domain;
xg = linspace(dom(1), dom(2), ng)';
yg = linspace(dom(3), dom(4), ng)';
P = zeros(ng, ng);
cells = sn.cells;
Lx = dom(2) - dom(1); Ly = dom(4) - dom(3);
max_p = max(cells(:, 4));
xis = cell(max_p, 1);
for p = 1:max_p, xis{p} = gll_gauss_tables(p, 0).xi; end
for c = 1:size(cells, 1)
    lev = cells(c, 1); p = cells(c, 4); np = p + 1;
    hx = Lx / 2^lev; hy = Ly / 2^lev;
    x0 = dom(1) + cells(c, 2)*hx; x1 = x0 + hx;
    y0 = dom(3) + cells(c, 3)*hy; y1 = y0 + hy;
    ix = find(xg >= x0 - 1e-12 & xg <= x1 + 1e-12);
    iy = find(yg >= y0 - 1e-12 & yg <= y1 + 1e-12);
    if isempty(ix) || isempty(iy), continue; end
    Mx = bary_loc(xis{p}, -1 + 2*(xg(ix) - x0)/hx);
    My = bary_loc(xis{p}, -1 + 2*(yg(iy) - y0)/hy);
    off = sn.offsets(c);
    Up = reshape(sn.phi_b(off+1 : off+np^2), np, np);
    P(ix, iy) = Mx * Up * My';
end
Xg = [-flipud(xg(2:end)); xg];
Yg = [-flipud(yg(2:end)); yg];
Pt = [flipud(P(2:end, :)); P];
Pfull = [fliplr(Pt(:, 2:end)), Pt];
end

function M = bary_loc(xs, xd)
ns = numel(xs); nd = numel(xd);
bw = ones(1, ns);
for i = 1:ns, bw(i) = 1.0 / prod(xs(i) - xs([1:i-1, i+1:ns])); end
M = zeros(nd, ns);
for i = 1:nd
    d = xd(i) - xs'; [md, idx] = min(abs(d));
    if md < 1e-14, M(i, idx) = 1.0;
    else, t = bw ./ d; M(i, :) = t / sum(t);
    end
end
end
