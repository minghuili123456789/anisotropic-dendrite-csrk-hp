function [sp_new, a_new, b_new, tr_info] = octree_adapt_hp(sp_old, a_old, b_old, Hbar, par, cfg)
%OCTREE_ADAPT_HP Moving-interface [-0.98, 0.98] hp-refinement on a 2:1-balanced 3D octree
% with exact enthalpy-conserving, energy-nonincreasing inter-mesh transfer (Proposition 5.1).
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
ev_old = li3d_eval_operators(sp_old, a_old, b_old, Hbar, par, 'energy');
E_old = ev_old.E_I;
T_old_c = b_old + ev_old.M_T * sp_old.one_c;

phi_b_old = sp_old.J * a_old;
nc_old = sp_old.nc;
in_band = false(nc_old, 1);
for g = 1:numel(sp_old.groups)
    gr = sp_old.groups{g};
    Phi_loc = reshape(phi_b_old(gr.dofs), gr.np^3, gr.nc);
    pmin = min(Phi_loc, [], 1)';
    pmax = max(Phi_loc, [], 1)';
    in_band(gr.cids) = (pmax >= cfg.band(1)) & (pmin <= cfg.band(2));
end

% Refine cells intersecting [-0.98, 0.98] up to Lmax
cells_work = sp_old.cells;
mark_ref = in_band;
while true
    to_split = mark_ref & (cells_work(:, 1) < cfg.Lmax);
    if ~any(to_split), break; end
    keep = cells_work(~to_split, :);
    keep_m = mark_ref(~to_split);
    sp_c = cells_work(to_split, :);
    ns = size(sp_c, 1);
    ch = zeros(8*ns, 5);
    ptr = 0;
    for k = 1:ns
        l = sp_c(k,1) + 1; ix = 2*sp_c(k,2); iy = 2*sp_c(k,3); iz = 2*sp_c(k,4);
        for dz = 0:1
            for dy = 0:1
                for dx = 0:1
                    ptr = ptr + 1;
                    ch(ptr, :) = [l, ix+dx, iy+dy, iz+dz, cfg.p_high];
                end
            end
        end
    end
    cells_work = [keep; ch];
    child_band = eval_cells_in_band_3d(sp_old, phi_b_old, ch, cfg.band);
    mark_ref = [keep_m; child_band];
end

% Coarsen 8-sibling families strictly outside band + halo
in_band_w = eval_cells_in_band_3d(sp_old, phi_b_old, cells_work, cfg.band);
protect_w = mark_neighbors_3d(cells_work, in_band_w, cfg.halo_rings + 1);
cells_work = coarsen_siblings_3d(cells_work, ~protect_w, cfg.Lmin, cfg.p_low);

% Enforce 2:1 balance, then set degrees cleanly: band => p_high, halo => p_mid, bulk => p_low
sp_tmp = octree_build_space(cells_work, sp_old.domain, cfg.quad_extra, false);
cells_bal = sp_tmp.cells;
band_bal = eval_cells_in_band_3d(sp_old, phi_b_old, cells_bal, cfg.band);
halo_bal = mark_neighbors_3d(cells_bal, band_bal, cfg.halo_rings);

degs_new = repmat(cfg.p_low, size(cells_bal, 1), 1);
degs_new(halo_bal) = cfg.p_mid;
degs_new(band_bal) = cfg.p_high;
cells_bal(:, 5) = degs_new;

if isequal(cells_bal, sp_old.cells)
    sp_new = sp_old; a_new = a_old; b_new = b_old;
    tr_info = struct('changed', false, 'accepted', true, 'rejected', false, 'dE_raw', 0, 'dE_final', 0, 'alpha_T', 1.0, 'H_err', 0);
    return;
end

sp_new = octree_build_space(cells_bal, sp_old.domain, cfg.quad_extra, true);
[a_new, T_new_proj] = transfer_l2_project_3d(sp_old, sp_new, phi_b_old, sp_old.J * T_old_c);

ev_tmp = li3d_eval_operators(sp_new, a_new, zeros(sp_new.nconf, 1), Hbar, par, 'energy');
T_mean_proj = (sp_new.m_vec' * T_new_proj) / sp_new.vol;
b_new = T_new_proj - T_mean_proj * sp_new.one_c;

ev_raw = li3d_eval_operators(sp_new, a_new, b_new, Hbar, par, 'energy');
dE_raw = ev_raw.E_I - E_old;

alpha_T = 1.0;
feasible = true;
if dE_raw > 0
    E_base = ev_tmp.E_I;
    w_norm2 = b_new' * (sp_new.Mc * b_new);
    if isfinite(E_base) && E_old >= E_base && w_norm2 > 1e-30
        target_w2 = max(0.0, 2.0 * (E_old - E_base) / cT);
        alpha_T = min(1.0, sqrt(target_w2 / w_norm2));
        b_new = alpha_T * b_new;
    else
        feasible = false;
    end
end

ev_fin = li3d_eval_operators(sp_new, a_new, b_new, Hbar, par, 'energy');
dE_final = ev_fin.E_I - E_old;
H_check = sp_new.m_vec' * (b_new + ev_fin.M_T * sp_new.one_c) - par.K * ev_fin.h_int;
H_err = abs(H_check - sp_new.vol * Hbar);

% Strict acceptance & fallback guard (reject candidate mesh if infeasible or energy/enthalpy violated)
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

function marked = mark_neighbors_3d(cells, seed_mask, nrings)
marked = seed_mask;
if nrings <= 0 || ~any(marked), return; end
Lmax = max(cells(:, 1));
st = 2.^(Lmax - cells(:, 1));
X0 = cells(:, 2).*st; X1 = X0 + st;
Y0 = cells(:, 3).*st; Y1 = Y0 + st;
Z0 = cells(:, 4).*st; Z1 = Z0 + st;
for r = 1:nrings
    idx = find(marked);
    for k = 1:numel(idx)
        c = idx(k);
        touch = (X0 <= X1(c)) & (X1 >= X0(c)) & (Y0 <= Y1(c)) & (Y1 >= Y0(c)) & (Z0 <= Z1(c)) & (Z1 >= Z0(c));
        marked = marked | touch;
    end
end
end

function in_b = eval_cells_in_band_3d(sp_old, phi_b_old, target_cells, band)
nt = size(target_cells, 1);
in_b = false(nt, 1);
if nt == 0, return; end
Lref = max(sp_old.Lmax, max(target_cells(:, 1)));
oc = sp_old.cells;
st_o = 2.^(Lref - oc(:, 1));
oX0 = oc(:,2).*st_o; oX1 = oX0 + st_o;
oY0 = oc(:,3).*st_o; oY1 = oY0 + st_o;
oZ0 = oc(:,4).*st_o; oZ1 = oZ0 + st_o;

st_t = 2.^(Lref - target_cells(:, 1));
tX0 = target_cells(:,2).*st_t; tX1 = tX0 + st_t;
tY0 = target_cells(:,3).*st_t; tY1 = tY0 + st_t;
tZ0 = target_cells(:,4).*st_t; tZ1 = tZ0 + st_t;

s4 = linspace(-1, 1, 4)';
for k = 1:nt
    ov = find((oX0 < tX1(k)) & (oX1 > tX0(k)) & (oY0 < tY1(k)) & (oY1 > tY0(k)) & (oZ0 < tZ1(k)) & (oZ1 > tZ0(k)));
    pmin = inf; pmax = -inf;
    for j = 1:numel(ov)
        c = ov(j);
        ix0 = max(tX0(k), oX0(c)); ix1 = min(tX1(k), oX1(c));
        iy0 = max(tY0(k), oY0(c)); iy1 = min(tY1(k), oY1(c));
        iz0 = max(tZ0(k), oZ0(c)); iz1 = min(tZ1(k), oZ1(c));
        px = -1 + 2*([ix0, ix1] - oX0(c))/st_o(c);
        py = -1 + 2*([iy0, iy1] - oY0(c))/st_o(c);
        pz = -1 + 2*([iz0, iz1] - oZ0(c))/st_o(c);
        p = oc(c, 5); np = p + 1;
        xi = sp_old.refs{p}.xi;
        Mx = bary3(xi, 0.5*(px(1)+px(2)) + 0.5*(px(2)-px(1))*s4);
        My = bary3(xi, 0.5*(py(1)+py(2)) + 0.5*(py(2)-py(1))*s4);
        Mz = bary3(xi, 0.5*(pz(1)+pz(2)) + 0.5*(pz(2)-pz(1))*s4);
        Phi = reshape(phi_b_old(sp_old.offsets(c)+1 : sp_old.offsets(c+1)), np, np, np);
        vals = t3_single(Phi, Mx, My, Mz);
        pmin = min(pmin, min(vals(:)));
        pmax = max(pmax, max(vals(:)));
    end
    in_b(k) = (pmax >= band(1)) && (pmin <= band(2));
end
end

function cells_out = coarsen_siblings_3d(cells, eligible, Lmin, p_low)
nc = size(cells, 1);
ckey = @(l, x, y, z) bitshift(uint64(l), 45) + bitshift(uint64(z), 30) + bitshift(uint64(y), 15) + uint64(x);
cmap = containers.Map('KeyType', 'uint64', 'ValueType', 'int32');
for c = 1:nc, cmap(ckey(cells(c,1), cells(c,2), cells(c,3), cells(c,4))) = int32(c); end
removed = false(nc, 1);
merged = zeros(0, 5);
for c = 1:nc
    if removed(c) || ~eligible(c) || cells(c, 1) <= Lmin, continue; end
    l = cells(c,1); ix = cells(c,2); iy = cells(c,3); iz = cells(c,4);
    if mod(ix,2)~=0 || mod(iy,2)~=0 || mod(iz,2)~=0, continue; end
    sibs = zeros(8, 1); ok = true; cnt = 0;
    for dz = 0:1
        for dy = 0:1
            for dx = 0:1
                cnt = cnt + 1;
                k = ckey(l, ix+dx, iy+dy, iz+dz);
                if ~isKey(cmap, k) || ~eligible(cmap(k)), ok = false; break; end
                sibs(cnt) = cmap(k);
            end
            if ~ok, break; end
        end
        if ~ok, break; end
    end
    if ok
        removed(sibs) = true;
        merged(end+1, :) = [l - 1, ix/2, iy/2, iz/2, p_low]; %#ok<AGROW>
    end
end
cells_out = [cells(~removed, :); merged];
end

function [a_new, T_new] = transfer_l2_project_3d(sp_old, sp_new, phi_b_old, T_b_old)
Lref = max(sp_old.Lmax, sp_new.Lmax);
oc = sp_old.cells; nc_c = sp_new.cells;
st_o = 2.^(Lref - oc(:, 1));
oX0 = oc(:,2).*st_o; oX1 = oX0 + st_o;
oY0 = oc(:,3).*st_o; oY1 = oY0 + st_o;
oZ0 = oc(:,4).*st_o; oZ1 = oZ0 + st_o;

st_n = 2.^(Lref - nc_c(:, 1));
nX0 = nc_c(:,2).*st_n; nX1 = nX0 + st_n;
nY0 = nc_c(:,3).*st_n; nY1 = nY0 + st_n;
nZ0 = nc_c(:,4).*st_n; nZ1 = nZ0 + st_n;

Lx = sp_new.domain(2) - sp_new.domain(1);
Ly = sp_new.domain(4) - sp_new.domain(3);
Lz = sp_new.domain(6) - sp_new.domain(5);
sx = Lx / 2^Lref; sy = Ly / 2^Lref; sz = Lz / 2^Lref;

max_p = max(max(oc(:, 5)), max(nc_c(:, 5)));
gq = cell(max_p + 2, 1);
for q = 2:(max_p + 2)
    i = (1:q-1)'; beta = i ./ sqrt(4*i.^2 - 1);
    [V, D] = eig(diag(beta, 1) + diag(beta, -1));
    [xq, idx] = sort(diag(D)); wq = 2 * (V(1, idx)').^2;
    gq{q} = struct('x', xq, 'w', wq);
end

rhs_p = zeros(sp_new.nbroken, 1);
rhs_T = zeros(sp_new.nbroken, 1);

% Build O(N_old) 3D dyadic leaf & ancestor-to-descendant hash maps (avoiding O(N_old*N_new) scan)
leaf_map = containers.Map('KeyType', 'uint64', 'ValueType', 'double');
desc_map = containers.Map('KeyType', 'uint64', 'ValueType', 'any');
Lmin_all = min(min(oc(:, 1)), min(nc_c(:, 1)));
pack3d = @(lv, ix, iy, iz) bitor(bitor(bitor(bitshift(uint64(lv), 48), bitshift(uint64(ix), 32)), bitshift(uint64(iy), 16)), uint64(iz));
for c = 1:sp_old.nc
    lv = oc(c, 1); ix = oc(c, 2); iy = oc(c, 3); iz = oc(c, 4);
    leaf_map(pack3d(lv, ix, iy, iz)) = c;
    for lva = Lmin_all:(lv - 1)
        sh = lv - lva;
        ka = pack3d(lva, floor(ix / 2^sh), floor(iy / 2^sh), floor(iz / 2^sh));
        if isKey(desc_map, ka)
            desc_map(ka) = [desc_map(ka), c];
        else
            desc_map(ka) = c;
        end
    end
end

for k = 1:sp_new.nc
    pn = nc_c(k, 5); npn = pn + 1;
    lvn = nc_c(k, 1); ixn = nc_c(k, 2); iyn = nc_c(k, 3); izn = nc_c(k, 4);
    ov = [];
    for lva = lvn:-1:Lmin_all
        sh = lvn - lva;
        ka = pack3d(lva, floor(ixn / 2^sh), floor(iyn / 2^sh), floor(izn / 2^sh));
        if isKey(leaf_map, ka)
            ov = leaf_map(ka);
            break;
        end
    end
    if isempty(ov)
        kn = pack3d(lvn, ixn, iyn, izn);
        if isKey(desc_map, kn), ov = desc_map(kn); end
    end
    loc_p = zeros(npn, npn, npn);
    loc_T = zeros(npn, npn, npn);
    for j = 1:numel(ov)
        c = ov(j); po = oc(c, 5); npo = po + 1;
        ix0 = max(nX0(k), oX0(c)); ix1 = min(nX1(k), oX1(c));
        iy0 = max(nY0(k), oY0(c)); iy1 = min(nY1(k), oY1(c));
        iz0 = max(nZ0(k), oZ0(c)); iz1 = min(nZ1(k), oZ1(c));
        nq = max(po, pn) + 1;
        xq = gq{nq}.x; wq = gq{nq}.w;
        J_sub = 0.125 * ((ix1-ix0)*sx) * ((iy1-iy0)*sy) * ((iz1-iz0)*sz);
        W3 = J_sub * reshape(wq * wq', nq, nq, 1) .* reshape(wq, 1, 1, nq);

        ox = -1 + 2*([ix0,ix1]-oX0(c))/st_o(c); oy = -1 + 2*([iy0,iy1]-oY0(c))/st_o(c); oz = -1 + 2*([iz0,iz1]-oZ0(c))/st_o(c);
        nx = -1 + 2*([ix0,ix1]-nX0(k))/st_n(k); ny = -1 + 2*([iy0,iy1]-nY0(k))/st_n(k); nz = -1 + 2*([iz0,iz1]-nZ0(k))/st_n(k);

        Vox = bary3(sp_old.refs{po}.xi, 0.5*(ox(1)+ox(2)) + 0.5*(ox(2)-ox(1))*xq);
        Voy = bary3(sp_old.refs{po}.xi, 0.5*(oy(1)+oy(2)) + 0.5*(oy(2)-oy(1))*xq);
        Voz = bary3(sp_old.refs{po}.xi, 0.5*(oz(1)+oz(2)) + 0.5*(oz(2)-oz(1))*xq);
        Vnx = bary3(sp_new.refs{pn}.xi, 0.5*(nx(1)+nx(2)) + 0.5*(nx(2)-nx(1))*xq);
        Vny = bary3(sp_new.refs{pn}.xi, 0.5*(ny(1)+ny(2)) + 0.5*(ny(2)-ny(1))*xq);
        Vnz = bary3(sp_new.refs{pn}.xi, 0.5*(nz(1)+nz(2)) + 0.5*(nz(2)-nz(1))*xq);

        Po = reshape(phi_b_old(sp_old.offsets(c)+1 : sp_old.offsets(c+1)), npo, npo, npo);
        To = reshape(T_b_old(sp_old.offsets(c)+1   : sp_old.offsets(c+1)), npo, npo, npo);

        pq = t3_single(Po, Vox, Voy, Voz);
        Tq = t3_single(To, Vox, Voy, Voz);

        loc_p = loc_p + t3_single(W3 .* pq, Vnx', Vny', Vnz');
        loc_T = loc_T + t3_single(W3 .* Tq, Vnx', Vny', Vnz');
    end
    idx = sp_new.offsets(k)+1 : sp_new.offsets(k+1);
    rhs_p(idx) = loc_p(:); rhs_T(idx) = loc_T(:);
end

a_new = sp_new.Mc_chol \ (sp_new.J' * rhs_p);
T_new = sp_new.Mc_chol \ (sp_new.J' * rhs_T);
end

function Y = t3_single(X, Ax, Ay, Az)
[nx, ny, nz] = size(X);
mx = size(Ax, 1); my = size(Ay, 1); mz = size(Az, 1);
T1 = reshape(Ax * reshape(X, nx, ny * nz), mx, ny, nz);
T1p = permute(T1, [2, 1, 3]);
T2p = reshape(Ay * reshape(T1p, ny, mx * nz), my, mx, nz);
T2 = permute(T2p, [2, 1, 3]);
Y = reshape(reshape(T2, mx * my, nz) * Az', mx, my, mz);
end

function M = bary3(x_src, x_dst)
ns = numel(x_src); nd = numel(x_dst);
bw = ones(1, ns);
for i = 1:ns, bw(i) = 1.0 / prod(x_src(i) - x_src([1:i-1, i+1:ns])); end
M = zeros(nd, ns);
for i = 1:nd
    d = x_dst(i) - x_src';
    [md, idx] = min(abs(d));
    if md < 1e-14, M(i, idx) = 1.0;
    else, t = bw ./ d; M(i, :) = t / sum(t);
    end
end
end
