function plot_exp3_figures(mat_path, out_dir)
%PLOT_EXP3_FIGURES Generate publication-quality 3D dendritic growth process & hp-octree diagnostics figures.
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
if nargin < 1, mat_path = 'results_exp3/exp3_cubic3d_hp_result.mat'; end
if nargin < 2, out_dir = 'paper_figures'; end
if ~exist(out_dir, 'dir'), mkdir(out_dir); end

S = load(mat_path);
res = S.res;
snaps = res.snapshots;
ns = numel(snaps);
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

%% Figure 1: 2x3 Full-Cube 3D Dendrite Formation Isosurfaces (phi = 0)
fig1 = figure('Units', 'inches', 'Position', [0.5, 0.5, 11.4, 8.2], 'Color', 'w', 'Visible', 'off');
tl1 = tiledlayout(2, 3, 'TileSpacing', 'loose', 'Padding', 'compact');
tl1.OuterPosition = [0, 0.055, 1, 0.945];

for idx = 1:numel(pick)
    sn = snaps{pick(idx)};
    ax = nexttile;
    g1 = sn.grid_1d(:);
    P_oct = double(sn.phi_grid);
    % Reflect octant [0, L]^3 symmetrically to full cube [-L, L]^3
    gf = [-flipud(g1(2:end)); g1];
    Px = cat(1, flip(P_oct(2:end, :, :), 1), P_oct);
    Py = cat(2, flip(Px(:, 2:end, :), 2), Px);
    Pf = cat(3, flip(Py(:, :, 2:end), 3), Py);
    % Smooth tiny interpolation ripple for clean marching cubes normals (does not alter data!)
    [X, Y, Z] = meshgrid(gf, gf, gf);
    Pf_p = permute(Pf, [2, 1, 3]);
    fv = isosurface(X, Y, Z, Pf_p, 0.0);
    p = patch(fv);
    isonormals(X, Y, Z, Pf_p, p);
    p.FaceColor = [0.09, 0.54, 0.42];
    p.EdgeColor = 'none';
    p.FaceLighting = 'gouraud';
    p.AmbientStrength = 0.38;
    p.DiffuseStrength = 0.76;
    p.SpecularStrength = 0.42;
    p.SpecularExponent = 24;
    daspect([1, 1, 1]);
    view(36, 26);
    xlim([-L, L]); ylim([-L, L]); zlim([-L, L]);
    camlight('headlight');
    camlight(40, 60);
    grid on; box on;
    xlabel('$x$', 'Interpreter', 'latex', 'FontSize', 9.5);
    ylabel('$y$', 'Interpreter', 'latex', 'FontSize', 9.5);
    zlabel('$z$', 'Interpreter', 'latex', 'FontSize', 9.5);
    text(ax, 0.5, -0.14, sprintf('(%s) $t = %.1f$ ($N_{\\mathrm{oct}} = %d$)', char('a' + idx - 1), sn.t, sn.nconf), ...
        'Units', 'normalized', 'HorizontalAlignment', 'center', 'VerticalAlignment', 'top', ...
        'Interpreter', 'latex', 'FontSize', 10.5);
    set(gca, 'FontSize', 8.5);
end

exportgraphics(fig1, fullfile(out_dir, 'fig_exp3_3d_process.png'), 'Resolution', 320);
exportgraphics(fig1, fullfile(out_dir, 'fig_exp3_3d_process.pdf'), 'Resolution', 320);
close(fig1);

%% Figure 2: 3D Octree z=0 Slice, Original Energy Monotonicity, and Tip/DOF Efficiency
sn_end = snaps{end};
h = res.hist;

fig2 = figure('Units', 'inches', 'Position', [0.5, 0.5, 12.6, 4.2], 'Color', 'w', 'Visible', 'off');
tiledlayout(1, 3, 'TileSpacing', 'compact', 'Padding', 'compact');

% Panel (a): z=0 slice of 3D 2:1-balanced octree colored by polynomial degree Q1/Q2/Q3
nexttile;
hold on;
deg_colors = [0.87, 0.93, 0.98;
              0.42, 0.76, 0.72;
              0.95, 0.55, 0.22];
cells = sn_end.cells;
% Cells touching z = 0 plane have iz == 0
z0_idx = find(cells(:, 4) == 0);
c_slice = cells(z0_idx, :);
hx = L ./ (2.^c_slice(:, 1));
x0 = c_slice(:, 2) .* hx; x1 = x0 + hx;
y0 = c_slice(:, 3) .* hx; y1 = y0 + hx;
for d = 1:3
    ii = find(c_slice(:, 5) == d);
    if isempty(ii), continue; end
    Xv = [x0(ii)'; x1(ii)'; x1(ii)'; x0(ii)'];
    Yv = [y0(ii)'; y0(ii)'; y1(ii)'; y1(ii)'];
    patch(Xv, Yv, deg_colors(d, :), 'EdgeColor', [0.35, 0.35, 0.35], 'LineWidth', 0.4);
end
% Superpose z=0 zero contour from stored 3D grid
g1 = sn_end.grid_1d(:);
P_z0 = double(sn_end.phi_grid(:, :, 1));
contour(g1, g1, P_z0', [0, 0], 'k-', 'LineWidth', 1.8);
p1 = patch(nan, nan, deg_colors(1,:), 'EdgeColor', [0.4,0.4,0.4], 'DisplayName', '$Q_1$ (bulk)');
p2 = patch(nan, nan, deg_colors(2,:), 'EdgeColor', [0.4,0.4,0.4], 'DisplayName', '$Q_2$ (halo)');
p3 = patch(nan, nan, deg_colors(3,:), 'EdgeColor', [0.4,0.4,0.4], 'DisplayName', '$Q_3$ ($[-0.98,0.98]$)');
axis equal tight; box on;
xlim([0, L]); ylim([0, L]);
xlabel({'$x$', sprintf('(a) $z=0$ octree slice at $t=%.1f$', sn_end.t)}, 'Interpreter', 'latex', 'FontSize', 10.2);
ylabel('$y$', 'Interpreter', 'latex', 'FontSize', 10.5);
legend([p1, p2, p3], 'Interpreter', 'latex', 'Location', 'northeast', 'FontSize', 8.5, 'Box', 'on');
set(gca, 'FontSize', 9.5);

% Panel (b): Original discrete energy decay & enthalpy conservation
nexttile;
yyaxis left;
plot(h.t, h.E / h.E(1), '-', 'LineWidth', 1.9, 'Color', [0.00, 0.45, 0.74], 'DisplayName', '$\mathcal{E}_I(t)/\mathcal{E}_I(0)$');
ylabel('Normalized energy $\mathcal{E}_I(t)/\mathcal{E}_I(0)$', 'Interpreter', 'latex', 'FontSize', 10);
yyaxis right;
semilogy(h.t(2:end), max(h.H_err(2:end), 1e-17), '.', 'MarkerSize', 5, 'Color', [0.49, 0.18, 0.56], 'DisplayName', '$|\mathcal{H}(t)-\mathcal{H}(0)|$');
ylim([1e-17, 1e-12]);
ylabel('Enthalpy error $|\mathcal{H}(t)-\mathcal{H}(0)|$', 'Interpreter', 'latex', 'FontSize', 10);
xlabel({'Time $t$', '(b) 3D energy decay \& enthalpy'}, 'Interpreter', 'latex', 'FontSize', 10.2);
grid on; box on;
set(gca, 'FontSize', 9.5);

% Panel (c): 3D Axial vs Body-Diagonal radii & DOF compression ratio
nexttile;
yyaxis left;
plot(h.t, h.r_ax, '-', 'LineWidth', 1.8, 'Color', [0.85, 0.33, 0.10], 'DisplayName', '$r_{\mathrm{ax}}(t)$ ($[100]$)');
hold on;
plot(h.t, h.r_diag, '--', 'LineWidth', 1.6, 'Color', [0.13, 0.55, 0.13], 'DisplayName', '$r_{\mathrm{diag}}(t)$ ($[111]$)');
ylabel('Interface radii', 'Interpreter', 'latex', 'FontSize', 10);
yyaxis right;
plot(h.t, h.nconf / 1000.0, '-', 'LineWidth', 1.6, 'Color', [0.00, 0.45, 0.74], 'DisplayName', '$N_{\mathrm{oct}}$ ($\times 10^3$)');
ylabel('Octant DOFs ($\times 10^3$)', 'Interpreter', 'latex', 'FontSize', 10);
xlabel({'Time $t$', sprintf('(c) 3D growth (unif.\\ $L_%d Q_%d$: $%.1f\\times 10^3$)', ...
    res.cfg_run.Lmax, res.cfg_run.p_high, res.n_unif_dofs / 1000.0)}, 'Interpreter', 'latex', 'FontSize', 10.2);
grid on; box on;
legend('Interpreter', 'latex', 'Location', 'northwest', 'FontSize', 8.5, 'Box', 'off');
set(gca, 'FontSize', 9.5);

exportgraphics(fig2, fullfile(out_dir, 'fig_exp3_3d_detail.pdf'), 'Resolution', 320);
exportgraphics(fig2, fullfile(out_dir, 'fig_exp3_3d_detail.png'), 'Resolution', 320);
close(fig2);

fprintf('Generated fig_exp3_3d_process and fig_exp3_3d_detail in %s\n', out_dir);
end
