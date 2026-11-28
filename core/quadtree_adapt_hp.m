function [sp_new, a_new, b_new, tr_info] = quadtree_adapt_hp(sp_old, a_old, b_old, Hbar, par, cfg)
%QUADTREE_ADAPT_HP Moving-interface [-0.98, 0.98] hp-refinement on a 2:1-balanced quadtree
% with exact enthalpy-conserving, energy-nonincreasing inter-mesh transfer (Proposition 5.1).
%
% cfg fields:
%   Lmin, Lmax: min and max quadtree levels
%   p_low, p_mid, p_high: polynomial degrees in bulk, thermal halo, and interface band [-0.98, 0.98]
%   band: [lo, hi], default [-0.98, 0.98]
%   halo_rings: integer number of neighbor rings kept at high/mid resolution (default 1)
%   quad_extra: extra Gauss points above 3*p+1 (default 0)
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

if ~isfield(cfg, 'band'), cfg.band = [-0.98, 0.98]; end
if ~isfield(cfg, 'halo_rings'), cfg.halo_rings = 1; end
if ~isfield(cfg, 'quad_extra'), cfg.quad_extra = sp_old.quad_extra; end

cT = par.lam / (par.eps * par.K);
ev_old = li2d_eval_operators(sp_old, a_old, b_old, Hbar, par, 'energy');
E_old = ev_old.E_I;
T_old_c = b_old + ev_old.M_T * sp_old.one_c;

% Step 1: Evaluate phase min/max on every cell (both GLL nodes and Gauss points)
phi_b_old = sp_old.J * a_old;
nc_old = sp_old.nc;
in_band = false(nc_old, 1);
for g = 1:numel(sp_old.groups)
    gr = sp_old.groups{g};
    Phi_loc = reshape(phi_b_old(gr.dofs), gr.np, gr.np, gr.nc);
    Phi_q = pagemtimes(pagemtimes(gr.ref.V, Phi_loc), gr.ref.V');
    pmin = min(min(min(Phi_loc, [], 1), [], 2), min(min(Phi_q, [], 1), [], 2));
    pmax = max(max(max(Phi_loc, [], 1), [], 2), max(max(Phi_q, [], 1), [], 2));
    pmin = squeeze(pmin); pmax = squeeze(pmax);
    % Cell intersects [band(1), band(2)] iff pmax >= band(1) && pmin <= band(2)
    in_band(gr.cids) = (pmax >= cfg.band(1)) & (pmin <= cfg.band(2));
end

% Step 2: Expand safety halo around the [-0.98, 0.98] interface band
cells = sp_old.cells;
is_halo = mark_neighbors(cells, in_band, cfg.halo_rings);

% Step 3: Refine marked interface cells (and halo if needed) up to Lmax
cells_work = cells;
mark_ref = in_band;
while true
    to_split = mark_ref & (cells_work(:, 1) < cfg.Lmax);
    if ~any(to_split), break; end
    keep = cells_work(~to_split, :);
    keep_m = mark_ref(~to_split);
    sp_c = cells_work(to_split, :);
    ns = size(sp_c, 1);
    children = zeros(4*ns, 4);
    for k = 1:ns
        l = sp_c(k, 1) + 1;
        ix = 2 * sp_c(k, 2);
        iy = 2 * sp_c(k, 3);
        children(4*(k-1)+1 : 4*k, :) = [l, ix, iy, cfg.p_high; ...
            l, ix+1, iy, cfg.p_high; l, ix, iy+1, cfg.p_high; l, ix+1, iy+1, cfg.p_high];
    end
    cells_work = [keep; children];
    % Re-mark children using exact polynomial evaluation from sp_old
    child_band = eval_cells_in_band(sp_old, phi_b_old, children, cfg.band);
    mark_ref = [keep_m; child_band];
end

% Step 4: Coarsen 4-sibling families strictly outside the interface band + halo
% (one coarsening pass per adaptation to keep mesh smooth)
in_band_w = eval_cells_in_band(sp_old, phi_b_old, cells_work, cfg.band);
protect_w = mark_neighbors(cells_work, in_band_w, cfg.halo_rings + 1);
cells_work = coarsen_siblings(cells_work, ~protect_w, cfg.Lmin, cfg.p_low);

% Step 5: Enforce 2:1 balance (preliminary) then assign hp polynomial degrees
% Compute 2:1-balanced cell geometry first, then set p_K cleanly:
%   - cells intersecting [-0.98, 0.98] => p_high
%   - 1-ring thermal halo around band  => p_mid
%   - far-field bulk                   => p_low
sp_tmp = quadtree_build_space(cells_work, sp_old.domain, cfg.quad_extra, false);
cells_bal = sp_tmp.cells;
band_bal = eval_cells_in_band(sp_old, phi_b_old, cells_bal, cfg.band);
halo_bal = mark_neighbors(cells_bal, band_bal, cfg.halo_rings);

degs_new = repmat(cfg.p_low, size(cells_bal, 1), 1);
degs_new(halo_bal) = cfg.p_mid;
degs_new(band_bal) = cfg.p_high;
cells_bal(:, 4) = degs_new;

% Check if mesh actually changed
if isequal(cells_bal, sp_old.cells)
    sp_new = sp_old;
    a_new = a_old;
    b_new = b_old;
    tr_info = struct('changed', false, 'accepted', true, 'rejected', false, 'dE_raw', 0, 'dE_final', 0, 'alpha_T', 1.0, 'H_err', 0);
    return;
end

% Build new conforming hp space (with full conformity verification)
sp_new = quadtree_build_space(cells_bal, sp_old.domain, cfg.quad_extra, true);

% Step 6: Exact common-subdivision L2 mass projection of (phi, T) onto sp_new
[a_new, T_new_proj] = transfer_l2_project(sp_old, sp_new, phi_b_old, sp_old.J * T_old_c);

% Step 7: Restore EXACT integrated enthalpy via constant shift on T_new
ev_tmp = li2d_eval_operators(sp_new, a_new, zeros(sp_new.nconf, 1), Hbar, par, 'energy');
M_T_new = ev_tmp.M_T;
T_mean_proj = (sp_new.m_vec' * T_new_proj) / sp_new.vol;
b_new = T_new_proj - T_mean_proj * sp_new.one_c;

ev_raw = li2d_eval_operators(sp_new, a_new, b_new, Hbar, par, 'energy');
dE_raw = ev_raw.E_I - E_old;

% Step 8: Proposition 5.1 energy-safe radial contraction of mean-zero w if dE_raw > 0
alpha_T = 1.0;
feasible = true;
if dE_raw > 0
    E_base = ev_tmp.E_I; % Energy at (a_new, w=0) with exact M_T_new
    w_norm2 = b_new' * (sp_new.Mc * b_new);
    if isfinite(E_base) && E_old >= E_base && w_norm2 > 1e-30
        target_w2 = max(0.0, 2.0 * (E_old - E_base) / cT);
        alpha_T = min(1.0, sqrt(target_w2 / w_norm2));
        b_new = alpha_T * b_new;
    else
        feasible = false;
    end
end

ev_fin = li2d_eval_operators(sp_new, a_new, b_new, Hbar, par, 'energy');
dE_final = ev_fin.E_I - E_old;
H_check = sp_new.m_vec' * (b_new + ev_fin.M_T * sp_new.one_c) - par.K * ev_fin.h_int;
H_err = abs(H_check - sp_new.vol * Hbar);

% Step 9: Strict acceptance & fallback guard (reject candidate mesh if infeasible or energy/enthalpy violated)
E_tol = 1e-13 * max(1.0, abs(E_old));
H_tol = 1e-11 * max(1.0, sp_new.vol * max(1.0, abs(Hbar)));
accepted = feasible && isfinite(ev_fin.E_I) && isfinite(H_err) && (dE_final <= E_tol) && (H_err <= H_tol);
if ~accepted
    sp_new = sp_old;
    a_new = a_old;
    b_new = b_old;
    tr_info = struct('changed', false, 'accepted', false, 'rejected', true, 'nc_old', sp_old.nc, 'nc_new', sp_old.nc, ...
        'nconf_old', sp_old.nconf, 'nconf_new', sp_old.nconf, ...
        'n_band', sum(band_bal), 'n_halo', sum(halo_bal & ~band_bal), ...
        'dE_raw', dE_raw, 'dE_final', 0.0, 'alpha_T', alpha_T, 'H_err', H_err);
    return;
end

tr_info = struct('changed', true, 'accepted', true, 'rejected', false, 'nc_old', sp_old.nc, 'nc_new', sp_new.nc, ...
    'nconf_old', sp_old.nconf, 'nconf_new', sp_new.nconf, ...
    'n_band', sum(band_bal), 'n_halo', sum(halo_bal & ~band_bal), ...
    'dE_raw', dE_raw, 'dE_final', dE_final, 'alpha_T', alpha_T, 'H_err', H_err);
end

function marked = mark_neighbors(cells, seed_mask, nrings)
marked = seed_mask;
if nrings <= 0 || ~any(marked), return; end
nc = size(cells, 1);
Lmax = max(cells(:, 1));
step = 2.^(Lmax - cells(:, 1));
X0 = cells(:, 2) .* step; X1 = X0 + step;
Y0 = cells(:, 3) .* step; Y1 = Y0 + step;
for r = 1:nrings
    idx = find(marked);
    % Vectorized bounding-box adjacency test (edge or corner touch)
    for k = 1:numel(idx)
        c = idx(k);
        touch = (X0 <= X1(c)) & (X1 >= X0(c)) & (Y0 <= Y1(c)) & (Y1 >= Y0(c));
        marked = marked | touch;
    end
end
end

function in_b = eval_cells_in_band(sp_old, phi_b_old, target_cells, band)
% Evaluate old polynomial field on a 5x5 grid inside each target cell to test [-0.98, 0.98]
nt = size(target_cells, 1);
in_b = false(nt, 1);
if nt == 0, return; end

% Build lookup of old cells by dyadic box
Lref = max(sp_old.Lmax, max(target_cells(:, 1)));
old_c = sp_old.cells;
st_old = 2.^(Lref - old_c(:, 1));
oX0 = old_c(:, 2) .* st_old; oX1 = oX0 + st_old;
oY0 = old_c(:, 3) .* st_old; oY1 = oY0 + st_old;

st_t = 2.^(Lref - target_cells(:, 1));
tX0 = target_cells(:, 2) .* st_t; tX1 = tX0 + st_t;
tY0 = target_cells(:, 3) .* st_t; tY1 = tY0 + st_t;

s5 = linspace(-1, 1, 5)';
for k = 1:nt
    % Find all old cells intersecting target cell k (either 1 ancestor/equal, or multiple children)
    ov = find((oX0 < tX1(k)) & (oX1 > tX0(k)) & (oY0 < tY1(k)) & (oY1 > tY0(k)));
    pmin = inf; pmax = -inf;
    for j = 1:numel(ov)
        oc = ov(j);
        % Intersection box in Lref integer coords
        ix0 = max(tX0(k), oX0(oc)); ix1 = min(tX1(k), oX1(oc));
        iy0 = max(tY0(k), oY0(oc)); iy1 = min(tY1(k), oY1(oc));
        % Map 5x5 points of intersection into old cell reference coords [-1, 1]
        xi_lo = -1 + 2 * (ix0 - oX0(oc)) / st_old(oc);
        xi_hi = -1 + 2 * (ix1 - oX0(oc)) / st_old(oc);
        et_lo = -1 + 2 * (iy0 - oY0(oc)) / st_old(oc);
        et_hi = -1 + 2 * (iy1 - oY0(oc)) / st_old(oc);
        xi_pts = 0.5*(xi_lo + xi_hi) + 0.5*(xi_hi - xi_lo) * s5;
        et_pts = 0.5*(et_lo + et_hi) + 0.5*(et_hi - et_lo) * s5;
        p = old_c(oc, 4);
        np = p + 1;
        Phi = reshape(phi_b_old(sp_old.offsets(oc)+1 : sp_old.offsets(oc+1)), np, np);
        Ix = bary_mat_local(sp_old.refs{p}.xi, xi_pts);
        Iy = bary_mat_local(sp_old.refs{p}.xi, et_pts);
        vals = Ix * Phi * Iy';
        pmin = min(pmin, min(vals(:)));
        pmax = max(pmax, max(vals(:)));
    end
    in_b(k) = (pmax >= band(1)) && (pmin <= band(2));
end
end

function cells_out = coarsen_siblings(cells, eligible, Lmin, p_low)
nc = size(cells, 1);
ckey = @(lev, ix, iy) bitshift(uint64(lev), 40) + bitshift(uint64(iy), 20) + uint64(ix);
cmap = containers.Map('KeyType', 'uint64', 'ValueType', 'int32');
for c = 1:nc
    cmap(ckey(cells(c,1), cells(c,2), cells(c,3))) = int32(c);
end
removed = false(nc, 1);
merged = zeros(0, 4);
for c = 1:nc
    if removed(c) || ~eligible(c) || cells(c, 1) <= Lmin, continue; end
    lev = cells(c, 1);
    ix = cells(c, 2); iy = cells(c, 3);
    % Check if (ix, iy) is the lower-left sibling (even, even)
    if mod(ix, 2) ~= 0 || mod(iy, 2) ~= 0, continue; end
    k1 = ckey(lev, ix+1, iy);
    k2 = ckey(lev, ix, iy+1);
    k3 = ckey(lev, ix+1, iy+1);
    if isKey(cmap, k1) && isKey(cmap, k2) && isKey(cmap, k3)
        c1 = cmap(k1); c2 = cmap(k2); c3 = cmap(k3);
        if eligible(c1) && eligible(c2) && eligible(c3)
            removed([c, c1, c2, c3]) = true;
            merged(end+1, :) = [lev - 1, ix/2, iy/2, p_low]; %#ok<AGROW>
        end
    end
end
cells_out = [cells(~removed, :); merged];
end

function [a_new, T_new] = transfer_l2_project(sp_old, sp_new, phi_b_old, T_b_old)
% Exact common-subdivision Gauss integration of (phi_old, v_new) and (T_old, v_new).
Lref = max(sp_old.Lmax, sp_new.Lmax);
oc = sp_old.cells; nc_cells = sp_new.cells;
st_old = 2.^(Lref - oc(:, 1));
oX0 = oc(:, 2) .* st_old; oX1 = oX0 + st_old;
oY0 = oc(:, 3) .* st_old; oY1 = oY0 + st_old;

st_new = 2.^(Lref - nc_cells(:, 1));
nX0 = nc_cells(:, 2) .* st_new; nX1 = nX0 + st_new;
nY0 = nc_cells(:, 3) .* st_new; nY1 = nY0 + st_new;

Lx = sp_new.domain(2) - sp_new.domain(1);
Ly = sp_new.domain(4) - sp_new.domain(3);
scale_x = Lx / 2^Lref;
scale_y = Ly / 2^Lref;

rhs_phi_b = zeros(sp_new.nbroken, 1);
rhs_T_b   = zeros(sp_new.nbroken, 1);

% Precompute Gauss rules up to max needed order
max_p = max(max(oc(:, 4)), max(nc_cells(:, 4)));
gq = cell(max_p + 2, 1);
for q = 2:(max_p + 2)
    % Golub-Welsch
    i = (1:q-1)'; beta = i ./ sqrt(4*i.^2 - 1);
    [V, D] = eig(diag(beta, 1) + diag(beta, -1));
    [xq, idx] = sort(diag(D)); wq = 2 * (V(1, idx)').^2;
    gq{q} = struct('x', xq, 'w', wq);
end

% Build O(N_old) dyadic leaf & ancestor-to-descendant hash maps (avoiding O(N_old*N_new) scan)
leaf_map = containers.Map('KeyType', 'uint64', 'ValueType', 'double');
desc_map = containers.Map('KeyType', 'uint64', 'ValueType', 'any');
Lmin_all = min(min(oc(:, 1)), min(nc_cells(:, 1)));
pack2d = @(lv, ix, iy) bitor(bitor(bitshift(uint64(lv), 44), bitshift(uint64(ix), 22)), uint64(iy));
for c = 1:sp_old.nc
    lv = oc(c, 1); ix = oc(c, 2); iy = oc(c, 3);
    leaf_map(pack2d(lv, ix, iy)) = c;
    for lva = Lmin_all:(lv - 1)
        sh = lv - lva;
        ka = pack2d(lva, floor(ix / 2^sh), floor(iy / 2^sh));
        if isKey(desc_map, ka)
            desc_map(ka) = [desc_map(ka), c];
        else
            desc_map(ka) = c;
        end
    end
end

for k = 1:sp_new.nc
    pn = nc_cells(k, 4); npn = pn + 1;
    lvn = nc_cells(k, 1); ixn = nc_cells(k, 2); iyn = nc_cells(k, 3);
    ov = [];
    for lva = lvn:-1:Lmin_all
        sh = lvn - lva;
        ka = pack2d(lva, floor(ixn / 2^sh), floor(iyn / 2^sh));
        if isKey(leaf_map, ka)
            ov = leaf_map(ka);
            break;
        end
    end
    if isempty(ov)
        kn = pack2d(lvn, ixn, iyn);
        if isKey(desc_map, kn), ov = desc_map(kn); end
    end
    loc_phi = zeros(npn, npn);
    loc_T   = zeros(npn, npn);
    for j = 1:numel(ov)
        c = ov(j);
        po = oc(c, 4); npo = po + 1;
        ix0 = max(nX0(k), oX0(c)); ix1 = min(nX1(k), oX1(c));
        iy0 = max(nY0(k), oY0(c)); iy1 = min(nY1(k), oY1(c));

        % Exact Gauss order for polynomial degree po + pn is ceil((po+pn+1)/2) <= max(po,pn)+1
        nq = max(po, pn) + 1;
        xq = gq{nq}.x; wq = gq{nq}.w;
        J_sub = 0.25 * ((ix1 - ix0) * scale_x) * ((iy1 - iy0) * scale_y);
        W2 = J_sub * (wq * wq');

        % Map Gauss points to old and new cell reference coords [-1, 1]
        ox_lo = -1 + 2*(ix0 - oX0(c))/st_old(c); ox_hi = -1 + 2*(ix1 - oX0(c))/st_old(c);
        oy_lo = -1 + 2*(iy0 - oY0(c))/st_old(c); oy_hi = -1 + 2*(iy1 - oY0(c))/st_old(c);
        nx_lo = -1 + 2*(ix0 - nX0(k))/st_new(k); nx_hi = -1 + 2*(ix1 - nX0(k))/st_new(k);
        ny_lo = -1 + 2*(iy0 - nY0(k))/st_new(k); ny_hi = -1 + 2*(iy1 - nY0(k))/st_new(k);

        Vox = bary_mat_local(sp_old.refs{po}.xi, 0.5*(ox_lo+ox_hi) + 0.5*(ox_hi-ox_lo)*xq);
        Voy = bary_mat_local(sp_old.refs{po}.xi, 0.5*(oy_lo+oy_hi) + 0.5*(oy_hi-oy_lo)*xq);
        Vnx = bary_mat_local(sp_new.refs{pn}.xi, 0.5*(nx_lo+nx_hi) + 0.5*(nx_hi-nx_lo)*xq);
        Vny = bary_mat_local(sp_new.refs{pn}.xi, 0.5*(ny_lo+ny_hi) + 0.5*(ny_hi-ny_lo)*xq);

        Phi_o = reshape(phi_b_old(sp_old.offsets(c)+1 : sp_old.offsets(c+1)), npo, npo);
        T_o   = reshape(T_b_old(sp_old.offsets(c)+1   : sp_old.offsets(c+1)),   npo, npo);

        phi_q = Vox * Phi_o * Voy';
        T_q   = Vox * T_o   * Voy';

        loc_phi = loc_phi + Vnx' * (W2 .* phi_q) * Vny;
        loc_T   = loc_T   + Vnx' * (W2 .* T_q)   * Vny;
    end
    idx_n = sp_new.offsets(k)+1 : sp_new.offsets(k+1);
    rhs_phi_b(idx_n) = loc_phi(:);
    rhs_T_b(idx_n)   = loc_T(:);
end

a_new = sp_new.Mc_chol \ (sp_new.J' * rhs_phi_b);
T_new = sp_new.Mc_chol \ (sp_new.J' * rhs_T_b);
end

function M = bary_mat_local(x_src, x_dst)
ns = numel(x_src); nd = numel(x_dst);
bw = ones(1, ns);
for i = 1:ns
    bw(i) = 1.0 / prod(x_src(i) - x_src([1:i-1, i+1:ns]));
end
M = zeros(nd, ns);
for i = 1:nd
    d = x_dst(i) - x_src';
    [md, idx] = min(abs(d));
    if md < 1e-14
        M(i, idx) = 1.0;
    else
        t = bw ./ d;
        M(i, :) = t / sum(t);
    end
end
end
