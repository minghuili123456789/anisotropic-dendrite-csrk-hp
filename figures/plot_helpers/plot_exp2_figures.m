function plot_exp2_figures(mat_path, prefix, title_label, out_dir)
%PLOT_EXP2_FIGURES Generate publication-quality process & hp-adaptivity diagnostics figures for Example 2 (m=4 or m=6).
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
if nargin < 4, out_dir = 'paper_figures'; end
if ~exist(out_dir, 'dir'), mkdir(out_dir); end

S = load(mat_path);
res = S.res;
snaps = res.snapshots;
ns = numel(snaps);

% Select 6 well-spaced snapshots from t=0 to final developed dendrite
if ns <= 6
    pick = 1:ns;
else
    pick = unique(round(linspace(1, ns, 6)));
    while numel(pick) < 6
        for k = 2:ns-1
            if ~ismember(k, pick), pick(end+1) = k; break; end %#ok<AGROW>
        end
        pick = sort(pick);
    end
end

L = res.cfg_run.L;
is_quad = isfield(res.cfg_run, 'quadrant') && res.cfg_run.quadrant;

%% Figure 1: 2x3 Dendrite Formation Process + Moving 2:1-Balanced Quadtree Mesh
fig1 = figure('Units', 'inches', 'Position', [0.5, 0.5, 11.2, 7.7], 'Color', 'w', 'Visible', 'off');
tl1 = tiledlayout(2, 3, 'TileSpacing', 'compact', 'Padding', 'compact');

% Clean diverging blue-white-crimson colormap
cmap_phi = make_diverging_cmap(256);

for idx = 1:numel(pick)
    sn = snaps{pick(idx)};
    ax = nexttile;
    [Xg, Yg, Pfull] = sample_snap_full_2d(sn, 420, is_quad);
    imagesc(Xg, Yg, Pfull');
    set(gca, 'YDir', 'normal');
    colormap(ax, cmap_phi);
    caxis([-1, 1]);
    hold on;
    % Draw superposed 2:1-balanced quadtree mesh (thin translucent lines)
    draw_quadtree_mesh_2d(sn.cells, sn.domain, is_quad, [0.22, 0.22, 0.22], 0.22);
    % Crisp black phi=0 solid-liquid interface contour
    contour(Xg, Yg, Pfull', [0, 0], 'k-', 'LineWidth', 1.15);
    axis equal tight;
    xlim([-L, L]); ylim([-L, L]);
    xlabel({'$x$', sprintf('(%s) $t = %.1f$ ($N = %d$)', char('a' + idx - 1), sn.t, sn.nconf)}, 'Interpreter', 'latex', 'FontSize', 10.2);
    if mod(idx, 3) == 1, ylabel('$y$', 'Interpreter', 'latex', 'FontSize', 10); end
    set(gca, 'FontSize', 9);
end
cb = colorbar;
cb.Layout.Tile = 'east';
cb.Label.String = 'Phase field $\phi$';
cb.Label.Interpreter = 'latex';
cb.Label.FontSize = 11;

exportgraphics(fig1, fullfile(out_dir, [prefix, '_process.png']), 'Resolution', 320);
exportgraphics(fig1, fullfile(out_dir, [prefix, '_process.pdf']), 'Resolution', 320);
close(fig1);

%% Figure 2: Final hp Degree Distribution, Thermal Field, and Quantitative Diagnostics (1x3)
sn_end = snaps{end};
h = res.hist;

fig2 = figure('Units', 'inches', 'Position', [0.5, 0.5, 12.6, 4.2], 'Color', 'w', 'Visible', 'off');
tiledlayout(1, 3, 'TileSpacing', 'compact', 'Padding', 'compact');

% Panel (a): Degree-colored 2:1-balanced quadtree at final time (quadrant zoom [0, L]^2 for ultra-clarity!)
ax1 = nexttile;
hold on;
deg_colors = [0.87, 0.93, 0.98;   % Q1: pale ice blue (far bulk)
              0.42, 0.76, 0.72;   % Q2: teal (thermal halo)
              0.95, 0.55, 0.22];  % Q3: warm amber-orange ([-0.98, 0.98] interface band)
draw_degree_cells_2d(sn_end.cells, sn_end.domain, deg_colors);
[Xq, Yq, Pq] = sample_snap_quad_2d(sn_end, 420);
contour(Xq, Yq, Pq', [0, 0], 'k-', 'LineWidth', 1.4);
% Legend patches
p1 = patch(nan, nan, deg_colors(1,:), 'EdgeColor', [0.4,0.4,0.4], 'DisplayName', '$Q_1$ (bulk)');
p2 = patch(nan, nan, deg_colors(2,:), 'EdgeColor', [0.4,0.4,0.4], 'DisplayName', '$Q_2$ (halo)');
p3 = patch(nan, nan, deg_colors(3,:), 'EdgeColor', [0.4,0.4,0.4], 'DisplayName', '$Q_3$ ($[-0.98,0.98]$)');
axis equal tight; box on;
xlim([0, L]); ylim([0, L]);
xlabel({'$x$', sprintf('(a) Adaptive $hp$ mesh at $t=%.1f$', sn_end.t)}, 'Interpreter', 'latex', 'FontSize', 10.2);
ylabel('$y$', 'Interpreter', 'latex', 'FontSize', 10.5);
legend([p1, p2, p3], 'Interpreter', 'latex', 'Location', 'northeast', 'FontSize', 8.5, 'Box', 'on');
set(gca, 'FontSize', 9.5);

% Panel (b): Full-domain thermal field T at final time
ax2 = nexttile;
[Xg, Yg, Pfull, Tfull] = sample_snap_full_2d(sn_end, 420, is_quad);
imagesc(Xg, Yg, Tfull');
set(gca, 'YDir', 'normal');
colormap(ax2, parula(256));
hold on;
contour(Xg, Yg, Pfull', [0, 0], 'w-', 'LineWidth', 1.3);
axis equal tight; box on;
xlim([-L, L]); ylim([-L, L]);
xlabel({'$x$', sprintf('(b) Temperature $T$ at $t=%.1f$', sn_end.t)}, 'Interpreter', 'latex', 'FontSize', 10.2);
ylabel('$y$', 'Interpreter', 'latex', 'FontSize', 10.5);
c2 = colorbar; c2.FontSize = 8.5;
set(gca, 'FontSize', 9.5);

% Panel (c): Original Discrete Energy Decay & Tip/DOF History (dual y-axis)
nexttile;
yyaxis left;
plot(h.t, h.E / h.E(1), '-', 'LineWidth', 1.9, 'Color', [0.00, 0.45, 0.74], 'DisplayName', '$\mathcal{E}_I(t)/\mathcal{E}_I(0)$');
ylabel('Normalized energy $\mathcal{E}_I(t)/\mathcal{E}_I(0)$', 'Interpreter', 'latex', 'FontSize', 10);
ylim([min(h.E/h.E(1))*0.96, 1.02]);
yyaxis right;
plot(h.t, h.r_tip, '-', 'LineWidth', 1.6, 'Color', [0.85, 0.33, 0.10], 'DisplayName', '$r_{\mathrm{tip}}(t)$');
hold on;
plot(h.t, h.r_val, '--', 'LineWidth', 1.5, 'Color', [0.13, 0.55, 0.13], 'DisplayName', '$r_{\mathrm{val}}(t)$');
ylabel('Interface radii $r_{\mathrm{tip}},\, r_{\mathrm{val}}$', 'Interpreter', 'latex', 'FontSize', 10);
xlabel({'Time $t$', sprintf('(c) Energy \\& tip kinetics (%s)', title_label)}, 'Interpreter', 'latex', 'FontSize', 10.2);
grid on; box on;
legend('Interpreter', 'latex', 'Location', 'south', 'FontSize', 8.5, 'Box', 'on', 'Color', 'w');
set(gca, 'FontSize', 9.5);

exportgraphics(fig2, fullfile(out_dir, [prefix, '_detail.pdf']), 'Resolution', 320);
exportgraphics(fig2, fullfile(out_dir, [prefix, '_detail.png']), 'Resolution', 320);
close(fig2);

fprintf('Generated %s_process and %s_detail in %s\n', prefix, prefix, out_dir);
end

function [Xg, Yg, Pfull, Tfull] = sample_snap_full_2d(sn, nq, is_quad)
[Xq, Yq, Pq, Tq] = sample_snap_quad_2d(sn, nq);
if is_quad
    % Mirror [0, L]^2 smoothly across x=0 and y=0 to [-L, L]^2
    Xg = [-flipud(Xq(2:end)); Xq];
    Yg = [-flipud(Yq(2:end)); Yq];
    P_top = [flipud(Pq(2:end, :)); Pq];
    Pfull = [fliplr(P_top(:, 2:end)), P_top];
    if nargout > 3
        T_top = [flipud(Tq(2:end, :)); Tq];
        Tfull = [fliplr(T_top(:, 2:end)), T_top];
    end
else
    Xg = Xq; Yg = Yq; Pfull = Pq;
    if nargout > 3, Tfull = Tq; end
end
end

function [xg, yg, P, T] = sample_snap_quad_2d(sn, ng)
dom = sn.domain;
xg = linspace(dom(1), dom(2), ng)';
yg = linspace(dom(3), dom(4), ng)';
P = zeros(ng, ng);
need_T = nargout > 3;
if need_T, T = zeros(ng, ng); end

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
    Mx = bary_p(xis{p}, -1 + 2*(xg(ix) - x0)/hx);
    My = bary_p(xis{p}, -1 + 2*(yg(iy) - y0)/hy);
    off = sn.offsets(c);
    Up = reshape(sn.phi_b(off+1 : off+np^2), np, np);
    P(ix, iy) = Mx * Up * My';
    if need_T
        Ut = reshape(sn.T_b(off+1 : off+np^2), np, np);
        T(ix, iy) = Mx * Ut * My';
    end
end
end

function draw_quadtree_mesh_2d(cells, dom, is_quad, col, lw)
Lx = dom(2) - dom(1); Ly = dom(4) - dom(3);
hx = Lx ./ (2.^cells(:, 1)); hy = Ly ./ (2.^cells(:, 1));
x0 = dom(1) + cells(:, 2).*hx; x1 = x0 + hx;
y0 = dom(3) + cells(:, 3).*hy; y1 = y0 + hy;
nc = size(cells, 1);
% Build NaN-separated line arrays for instant rendering
X = [x0'; x1'; x1'; x0'; x0'; nan(1, nc)];
Y = [y0'; y0'; y1'; y1'; y0'; nan(1, nc)];
if is_quad
    for sx = [-1, 1]
        for sy = [-1, 1]
            plot(sx * X(:), sy * Y(:), '-', 'Color', [col, 0.35], 'LineWidth', lw);
        end
    end
else
    plot(X(:), Y(:), '-', 'Color', [col, 0.35], 'LineWidth', lw);
end
end

function draw_degree_cells_2d(cells, dom, deg_colors)
Lx = dom(2) - dom(1); Ly = dom(4) - dom(3);
hx = Lx ./ (2.^cells(:, 1)); hy = Ly ./ (2.^cells(:, 1));
x0 = dom(1) + cells(:, 2).*hx; x1 = x0 + hx;
y0 = dom(3) + cells(:, 3).*hy; y1 = y0 + hy;
for d = 1:3
    idx = find(cells(:, 4) == d);
    if isempty(idx), continue; end
    Xv = [x0(idx)'; x1(idx)'; x1(idx)'; x0(idx)'];
    Yv = [y0(idx)'; y0(idx)'; y1(idx)'; y1(idx)'];
    patch(Xv, Yv, deg_colors(d, :), 'EdgeColor', [0.35, 0.35, 0.35], 'LineWidth', 0.35);
end
end

function cmap = make_diverging_cmap(n)
% Cool deep navy (-1) -> crisp white (0) -> rich crimson (+1)
t = linspace(0, 1, n)';
r = interp1([0, 0.48, 0.5, 0.52, 1], [0.06, 0.72, 0.96, 0.96, 0.68], t);
g = interp1([0, 0.48, 0.5, 0.52, 1], [0.18, 0.84, 0.96, 0.76, 0.08], t);
b = interp1([0, 0.48, 0.5, 0.52, 1], [0.48, 0.96, 0.96, 0.68, 0.14], t);
cmap = [r, g, b];
end

function M = bary_p(xs, xd)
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
