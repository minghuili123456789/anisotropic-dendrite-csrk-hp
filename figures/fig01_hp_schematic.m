function fig01_hp_schematic(fig_dir)
%FIG01_HP_SCHEMATIC Generate crisp vector schematic figure for Section 5:
%  (a) 2:1-balanced nonmatching hanging-edge coarse-to-fine trace injection J
%  (b) Moving-interface [-0.98, 0.98] zoned hp hierarchy (B_0 Q3, B_1\B_0 Q2, B_2, Q1 bulk)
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
if nargin < 1 || isempty(fig_dir), fig_dir = fullfile(repo_root, 'figures', 'output'); end
if ~exist(fig_dir, 'dir'), mkdir(fig_dir); end
out_pdf = fullfile(fig_dir, 'fig_hp_schematic.pdf');

fig = figure('Visible', 'off', 'Color', 'w', 'Units', 'inches', 'Position', [1, 1, 11.4, 4.75]);
tl = tiledlayout(1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
tl.OuterPosition = [0.0, 0.085, 1.0, 0.915];

%% Panel (a): 2:1-balanced coarse-to-fine trace injection J
ax1 = nexttile(tl, 1); hold(ax1, 'on');
c_q1 = [0.87, 0.93, 0.99];
c_q2 = [0.55, 0.82, 0.78];
c_q3 = [0.97, 0.65, 0.40];

% Coarse master cell on left [0, 1] x [0, 1] (degree Q2)
patch(ax1, [0, 1, 1, 0], [0, 0, 1, 1], c_q2, 'FaceAlpha', 0.45, 'EdgeColor', [0.15, 0.15, 0.15], 'LineWidth', 1.4);
% Two fine child cells on right [1, 1.5] x [0, 0.5] and [1, 1.5] x [0.5, 1] (degree Q3)
patch(ax1, [1, 1.5, 1.5, 1], [0, 0, 0.5, 0.5], c_q3, 'FaceAlpha', 0.45, 'EdgeColor', [0.15, 0.15, 0.15], 'LineWidth', 1.4);
patch(ax1, [1, 1.5, 1.5, 1], [0.5, 0.5, 1, 1], c_q3, 'FaceAlpha', 0.45, 'EdgeColor', [0.15, 0.15, 0.15], 'LineWidth', 1.4);

% Highlight shared maximal coarse edge E at x=1
plot(ax1, [1, 1], [0, 1], '-', 'Color', [0.00, 0.35, 0.75], 'LineWidth', 3.0);

% GLL nodes for Q2 (3 pts: 0, 0.5, 1) and Q3 (4 pts: 0, 0.2764, 0.7236, 1)
g2 = [0.0, 0.5, 1.0];
g3 = 0.5 * (1.0 + [-1.0, -sqrt(1/5), sqrt(1/5), 1.0]);

% Plot free interior GLL nodes in coarse cell & fine cells
[Xc, Yc] = ndgrid(g2(2), g2(2));
h_int = plot(ax1, Xc(:), Yc(:), 'o', 'MarkerSize', 6.5, 'MarkerFaceColor', [0.95, 0.95, 0.95], ...
    'MarkerEdgeColor', [0.25, 0.25, 0.25], 'LineWidth', 1.1);
for yoff = [0.0, 0.5]
    [Xf, Yf] = ndgrid(1.0 + 0.5*g3(2:3), yoff + 0.5*g3(2:3));
    plot(ax1, Xf(:), Yf(:), 'o', 'MarkerSize', 5.5, 'MarkerFaceColor', [0.95, 0.95, 0.95], ...
        'MarkerEdgeColor', [0.25, 0.25, 0.25], 'LineWidth', 1.0);
end

% Master trace GLL nodes on maximal coarse edge E (q_E = min(2,3) = 2 -> 3 master nodes)
h_mst = plot(ax1, ones(size(g2)), g2, 's', 'MarkerSize', 9.5, 'MarkerFaceColor', [0.00, 0.40, 0.82], ...
    'MarkerEdgeColor', 'k', 'LineWidth', 1.2);

% Child-edge slave GLL nodes on x=1 (interpolated by 1D barycentric Lagrange from master)
ys_bot = 0.5 * g3(2:3);
ys_top = 0.5 + 0.5 * g3(2:3);
ys_slave = [ys_bot, ys_top];
h_slv = plot(ax1, ones(size(ys_slave)) + 0.025, ys_slave, '^', 'MarkerSize', 7.5, ...
    'MarkerFaceColor', [0.85, 0.20, 0.15], 'MarkerEdgeColor', 'k', 'LineWidth', 0.9);

% Hanging vertex highlight at (1, 0.5)
h_hng = plot(ax1, 1.0, 0.5, 'p', 'MarkerSize', 12, 'MarkerFaceColor', [1.0, 0.80, 0.10], ...
    'MarkerEdgeColor', 'k', 'LineWidth', 1.1);

% Curved arrows showing coarse-to-fine interpolation into slave nodes
for yy = ys_slave
    quiver(ax1, 0.90, 0.5, 0.085, (yy - 0.5)*0.92, 0, 'Color', [0.75, 0.15, 0.10], ...
        'LineWidth', 0.9, 'MaxHeadSize', 0.45);
end

% Labels inside elements (cleanly clear of GLL circles)
text(ax1, 0.46, 0.84, 'Coarse cell ($L{-}1$, $Q_2$)', 'Interpreter', 'latex', 'FontSize', 9.5, 'HorizontalAlignment', 'center');
text(ax1, 0.46, 0.16, 'Interior GLL free', 'Interpreter', 'latex', 'FontSize', 8.5, 'HorizontalAlignment', 'center', 'Color', [0.3 0.3 0.3]);
text(ax1, 1.25, 0.75, 'Fine ($L$, $Q_3$)', 'Interpreter', 'latex', 'FontSize', 8.5, 'HorizontalAlignment', 'center');
text(ax1, 1.25, 0.25, 'Fine ($L$, $Q_3$)', 'Interpreter', 'latex', 'FontSize', 8.5, 'HorizontalAlignment', 'center');
text(ax1, 0.97, 1.07, 'Master edge $E$: $q_E=\min(r_K)=2$', 'Interpreter', 'latex', 'FontSize', 9.0, ...
    'Color', [0.00, 0.32, 0.70], 'HorizontalAlignment', 'center');
text(ax1, 1.56, 0.50, {'1D barycentric', 'Lagrange', 'injection $J$', '(no recursion)'}, ...
    'Interpreter', 'latex', 'FontSize', 8.5, 'Color', [0.70, 0.12, 0.10], 'VerticalAlignment', 'middle');

legend(ax1, [h_mst, h_hng, h_slv, h_int], ...
    {'Master trace DOFs ($q_E{+}1$)', 'Hanging midpoint vertex', 'Interpolated child nodes', 'Free interior GLL nodes'}, ...
    'Interpreter', 'latex', 'Location', 'southoutside', 'NumColumns', 2, 'FontSize', 8.0);
axis(ax1, 'equal'); xlim(ax1, [-0.08, 1.98]); ylim(ax1, [-0.08, 1.15]);
axis(ax1, 'off');

%% Panel (b): Zoned moving-interface [-0.98, 0.98] hp hierarchy
ax2 = nexttile(tl, 2); hold(ax2, 'on');
% Build a clean 2:1-balanced quadtree around a quarter dendritic tip curve
% Curve: r(th) = 0.34 + 0.14*cos(4*th) on [0, 1]^2
dom = [0, 1, 0, 1];
phi_fn = @(x,y) tanh((0.46 + 0.14*cos(4*atan2(y,x)) - hypot(x,y)) / (sqrt(2)*0.032));

% Build Lmin=2..Lmax=4 2:1-balanced cells
cells = [2,0,0,1; 2,1,0,1; 2,2,0,1; 2,3,0,1; ...
         2,0,1,1; 2,1,1,1; 2,2,1,1; 2,3,1,1; ...
         2,0,2,1; 2,1,2,1; 2,2,2,1; 2,3,2,1; ...
         2,0,3,1; 2,1,3,1; 2,2,3,1; 2,3,3,1];
for lv = 2:3
    nc = size(cells, 1); ref = false(nc, 1);
    for c = 1:nc
        if cells(c,1) ~= lv, continue; end
        h = 1/2^lv; x0 = cells(c,2)*h; y0 = cells(c,3)*h;
        [xx, yy] = ndgrid(linspace(x0, x0+h, 5), linspace(y0, y0+h, 5));
        pv = phi_fn(xx, yy);
        if max(pv(:)) >= -0.98 && min(pv(:)) <= 0.98, ref(c) = true; end
    end
    cells = split_cells_loc(cells, ref);
end
% Enforce 2:1 balance
while true
    nc = size(cells, 1); ref = false(nc, 1);
    for c = 1:nc
        lv = cells(c,1); h = 1/2^lv; x0 = cells(c,2)*h; y0 = cells(c,3)*h;
        hi = find(cells(:,1) >= lv + 2);
        for jj = 1:numel(hi)
            c2 = hi(jj); h2 = 1/2^cells(c2,1); u0 = cells(c2,2)*h2; v0 = cells(c2,3)*h2;
            if max(x0, u0) <= min(x0+h, u0+h2)+1e-12 && max(y0, v0) <= min(y0+h, v0+h2)+1e-12
                ref(c) = true; break;
            end
        end
    end
    if ~any(ref), break; end
    cells = split_cells_loc(cells, ref);
end

% Classify B0 (interface band), B1\B0 (one-ring halo), B2\B1 (coarsening buffer), bulk
nc = size(cells, 1);
B0 = false(nc, 1);
boxes = zeros(nc, 4);
for c = 1:nc
    h = 1/2^cells(c,1); x0 = cells(c,2)*h; y0 = cells(c,3)*h;
    boxes(c, :) = [x0, x0+h, y0, y0+h];
    [xx, yy] = ndgrid(linspace(x0, x0+h, 6), linspace(y0, y0+h, 6));
    pv = phi_fn(xx, yy);
    if max(pv(:)) >= -0.98 && min(pv(:)) <= 0.98, B0(c) = true; end
end
B1 = dilate_ring(boxes, B0);
B2 = dilate_ring(boxes, B1);

c_buf = [0.76, 0.87, 0.96]; % subtle mid-blue for B2\B1 protection ring
for c = 1:nc
    bx = boxes(c, :);
    if B0(c)
        fc = c_q3;
    elseif B1(c)
        fc = c_q2;
    elseif B2(c)
        fc = c_buf;
    else
        fc = c_q1;
    end
    patch(ax2, [bx(1), bx(2), bx(2), bx(1)], [bx(3), bx(3), bx(4), bx(4)], fc, ...
        'EdgeColor', [0.25, 0.25, 0.25], 'LineWidth', 0.65);
end

% Overlay phi=0 and phi=+-0.98 contours
[XX, YY] = meshgrid(linspace(0, 1, 240), linspace(0, 1, 240));
PP = phi_fn(XX, YY);
contour(ax2, XX, YY, PP, [-0.98, 0.98], '--', 'Color', [0.35, 0.12, 0.05], 'LineWidth', 0.9);
h_iso = contour(ax2, XX, YY, PP, [0, 0], 'k-', 'LineWidth', 1.8);

% Legend proxies
p0 = patch(ax2, NaN, NaN, c_q3,  'EdgeColor', [0.25 0.25 0.25]);
p1 = patch(ax2, NaN, NaN, c_q2,  'EdgeColor', [0.25 0.25 0.25]);
p2 = patch(ax2, NaN, NaN, c_buf, 'EdgeColor', [0.25 0.25 0.25]);
p3 = patch(ax2, NaN, NaN, c_q1,  'EdgeColor', [0.25 0.25 0.25]);
legend(ax2, [p0, p1, p2, p3], ...
    {'$\mathcal{B}_0$: $Q_3$ band ($\phi\in[-0.98,0.98]$)', '$\mathcal{B}_1\setminus\mathcal{B}_0$: one-ring $Q_2$ halo', ...
     '$\mathcal{B}_2\setminus\mathcal{B}_1$: $Q_1$ buffer (no coarsening)', 'Outer bulk: $2{:}1$-graded $Q_1$'}, ...
    'Interpreter', 'latex', 'Location', 'southoutside', 'NumColumns', 2, 'FontSize', 8.0);

text(ax2, 0.04, 0.09, {'Solid', '($\phi\approx +1$)'}, 'Interpreter', 'latex', 'FontSize', 8.2, ...
    'BackgroundColor', [1, 1, 1, 0.75], 'Margin', 2);
text(ax2, 0.63, 0.86, {'Undercooled melt', '($\phi\approx -1$)'}, 'Interpreter', 'latex', 'FontSize', 8.5, ...
    'BackgroundColor', [1, 1, 1, 0.65], 'Margin', 2);
axis(ax2, 'equal', 'tight'); xlim(ax2, [0, 1]); ylim(ax2, [0, 1]);
box(ax2, 'on');
set(ax2, 'XTick', [0, 0.5, 1], 'YTick', [0, 0.5, 1]);

drawnow;
p1 = ax1.Position;
p2 = ax2.Position;
annotation(fig, 'textbox', [max(0.005, p1(1) - 0.04), 0.005, min(0.49, p1(3) + 0.08), 0.075], ...
    'String', '(a) Explicit $O(N)$ coarse-to-fine trace injection under $2{:}1$ balance', ...
    'Interpreter', 'latex', 'EdgeColor', 'none', 'HorizontalAlignment', 'center', ...
    'VerticalAlignment', 'middle', 'FontSize', 9.8);
annotation(fig, 'textbox', [max(0.50, p2(1) - 0.12), 0.005, min(0.495, p2(3) + 0.24), 0.075], ...
    'String', '(b) Nested moving-interface zones $\mathcal{B}_0\subset\mathcal{B}_1\subset\mathcal{B}_2$ (solid line: $\phi=0$)', ...
    'Interpreter', 'latex', 'EdgeColor', 'none', 'HorizontalAlignment', 'center', ...
    'VerticalAlignment', 'middle', 'FontSize', 9.8);

exportgraphics(fig, out_pdf, 'ContentType', 'vector');
close(fig);
fprintf('Saved schematic to %s\n', out_pdf);
end

function cells = split_cells_loc(cells, ref)
if ~any(ref), return; end
keep = cells(~ref, :);
idx = find(ref);
kids = zeros(4*numel(idx), 4);
k = 0;
for ii = 1:numel(idx)
    c = idx(ii); lv1 = cells(c,1)+1; ix1 = 2*cells(c,2); iy1 = 2*cells(c,3);
    kids(k+1,:) = [lv1, ix1,   iy1,   1];
    kids(k+2,:) = [lv1, ix1+1, iy1,   1];
    kids(k+3,:) = [lv1, ix1,   iy1+1, 1];
    kids(k+4,:) = [lv1, ix1+1, iy1+1, 1];
    k = k + 4;
end
cells = [keep; kids];
end

function out = dilate_ring(boxes, mask)
out = mask;
src = find(mask);
for c = 1:size(boxes, 1)
    if out(c), continue; end
    b1 = boxes(c, :);
    for jj = 1:numel(src)
        b2 = boxes(src(jj), :);
        if max(b1(1), b2(1)) <= min(b1(2), b2(2)) + 1e-12 && ...
           max(b1(3), b2(3)) <= min(b1(4), b2(4)) + 1e-12
            out(c) = true; break;
        end
    end
end
end
