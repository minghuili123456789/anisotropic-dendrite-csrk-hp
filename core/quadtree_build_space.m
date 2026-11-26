function sp = quadtree_build_space(cells, domain, quad_extra, verify)
%QUADTREE_BUILD_SPACE Build conforming nonmatching hp spectral-element space on a 2:1-balanced quadtree.
% cells: Ncell x 4 integer array [level, ix, iy, deg], where 0 <= ix, iy < 2^level.
% domain: [x0, x1, y0, y1].
% quad_extra: extra Gauss points above 3*p + 1 (default 0).
% verify: if true (default), verify constant reproduction and exact trace continuity on a random vector.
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

if nargin < 3 || isempty(quad_extra), quad_extra = 0; end
if nargin < 4, verify = true; end

cells = enforce_2to1_balance(cells);
nc = size(cells, 1);
Lmax = max(cells(:, 1));
S_grid = 2^Lmax;

x0 = domain(1); x1 = domain(2); Lx = x1 - x0;
y0 = domain(3); y1 = domain(4); Ly = y1 - y0;

% Precompute 1D reference tables for all degrees present
degs = unique(cells(:, 4))';
max_deg = max(degs);
refs = cell(max_deg, 1);
for p = 1:max_deg
    refs{p} = gll_gauss_tables(p, quad_extra);
end

% Cell offsets in broken DOF vector (column-major: idx = ix + (p+1)*iy, 0-based)
nloc = (cells(:, 4) + 1).^2;
offsets = [0; cumsum(nloc)];
nbroken = offsets(end);

% Dyadic integer coordinates of each cell: [X0, X1, Y0, Y1]
step = 2.^(Lmax - cells(:, 1));
X0 = cells(:, 2) .* step; X1 = X0 + step;
Y0 = cells(:, 3) .* step; Y1 = Y0 + step;

% Helper to encode a vertex (X, Y) into a unique uint64 key
stride = uint64(S_grid + 1);
vkey = @(X, Y) uint64(X) + stride * uint64(Y);

% Collect all unique cell corner vertices
all_vk = [vkey(X0, Y0); vkey(X1, Y0); vkey(X0, Y1); vkey(X1, Y1)];
uniq_vk = unique(all_vk);
v_map = containers.Map('KeyType', 'uint64', 'ValueType', 'int32');
n_all_v = numel(uniq_vk);
for k = 1:n_all_v
    v_map(uniq_vk(k)) = int32(k);
end

% Helper to encode a directed-canonical horizontal/vertical edge (Xa,Ya)-(Xb,Yb) with (Xa,Ya)<(Xb,Yb)
% key string or uint64 pair -> use containers.Map with char key or double hash; char key is fast for <= 5000 cells,
% even faster: pack (Xa, Ya, is_vert, len) into uint64!
% Max coord <= 2^12 = 4096 (13 bits): Xa(13) | Ya(13) | is_vert(1) | len(13) = 40 bits < 64 bits!
ekey = @(Xa, Ya, isv, len) bitshift(uint64(len), 27) + bitshift(uint64(isv), 26) + ...
    bitshift(uint64(Ya), 13) + uint64(Xa);

% Step 1: Register all cell edges and detect hanging midpoints
% Edge table per cell: 1=Bottom(H), 2=Top(H), 3=Left(V), 4=Right(V)
% Store edge_cells map: ekey -> list of [cell_id, side_id]
edge_info = containers.Map('KeyType', 'uint64', 'ValueType', 'any');
is_hanging_v = false(n_all_v, 1);
hanging_parent_ekey = zeros(n_all_v, 1, 'uint64');

for c = 1:nc
    st = step(c);
    eks = [ekey(X0(c), Y0(c), 0, st), ...
           ekey(X0(c), Y1(c), 0, st), ...
           ekey(X0(c), Y0(c), 1, st), ...
           ekey(X1(c), Y0(c), 1, st)];
    mids = [vkey(X0(c) + st/2, Y0(c)), ...
            vkey(X0(c) + st/2, Y1(c)), ...
            vkey(X0(c), Y0(c) + st/2), ...
            vkey(X1(c), Y0(c) + st/2)];
    for s = 1:4
        ek = eks(s);
        if isKey(edge_info, ek)
            rec = edge_info(ek);
            rec.cells(end+1, :) = [c, s];
            edge_info(ek) = rec;
        else
            % Decode geometry
            if s <= 2
                xa = X0(c); xb = X1(c); ya = Y0(c) + (s == 2)*st; yb = ya; isv = 0;
            else
                xa = X0(c) + (s == 4)*st; xb = xa; ya = Y0(c); yb = Y1(c); isv = 1;
            end
            rec = struct('xa', xa, 'ya', ya, 'xb', xb, 'yb', yb, 'isv', isv, 'len', st, ...
                'cells', [c, s], 'has_mid', false, 'parent_ek', uint64(0), 'half', 0);
            if mod(st, 2) == 0 && isKey(v_map, mids(s))
                rec.has_mid = true;
                vid = v_map(mids(s));
                is_hanging_v(vid) = true;
                hanging_parent_ekey(vid) = ek;
            end
            edge_info(ek) = rec;
        end
    end
end

% Step 2: Link child edges to their parent coarse edge
all_eks = cell2mat(keys(edge_info));
for idx = 1:numel(all_eks)
    ek = all_eks(idx);
    rec = edge_info(ek);
    if rec.has_mid
        half_len = rec.len / 2;
        if rec.isv == 0
            ek_L = ekey(rec.xa, rec.ya, 0, half_len);
            ek_R = ekey(rec.xa + half_len, rec.ya, 0, half_len);
        else
            ek_L = ekey(rec.xa, rec.ya, 1, half_len);
            ek_R = ekey(rec.xa, rec.ya + half_len, 1, half_len);
        end
        for ch = 1:2
            if ch == 1, cek = ek_L; else, cek = ek_R; end
            if isKey(edge_info, cek)
                crec = edge_info(cek);
                crec.parent_ek = ek;
                crec.half = ch; % 1 = [-1, 0], 2 = [0, 1]
                edge_info(cek) = crec;
            end
        end
    end
end

% Step 3: Assign free conforming DOF indices
% (a) Regular (non-hanging) vertices
dof_count = 0;
v_dof = zeros(n_all_v, 1, 'int32');
for vid = 1:n_all_v
    if ~is_hanging_v(vid)
        dof_count = dof_count + 1;
        v_dof(vid) = dof_count;
    end
end

% (b) Maximal edges (edges with parent_ek == 0): compute min degree q_E and allocate (q_E - 1) interior DOFs
edge_master = containers.Map('KeyType', 'uint64', 'ValueType', 'any');
for idx = 1:numel(all_eks)
    ek = all_eks(idx);
    rec = edge_info(ek);
    if rec.parent_ek ~= 0
        continue;
    end
    % Gather minimum degree across all incident cells (including children if has_mid)
    q_E = min(cells(rec.cells(:, 1), 4));
    if rec.has_mid
        half_len = rec.len / 2;
        if rec.isv == 0
            ek_L = ekey(rec.xa, rec.ya, 0, half_len);
            ek_R = ekey(rec.xa + half_len, rec.ya, 0, half_len);
        else
            ek_L = ekey(rec.xa, rec.ya, 1, half_len);
            ek_R = ekey(rec.xa, rec.ya + half_len, 1, half_len);
        end
        if isKey(edge_info, ek_L)
            cL = edge_info(ek_L); q_E = min(q_E, min(cells(cL.cells(:, 1), 4)));
        end
        if isKey(edge_info, ek_R)
            cR = edge_info(ek_R); q_E = min(q_E, min(cells(cR.cells(:, 1), 4)));
        end
    end
    n_int = q_E - 1;
    if n_int > 0
        int_dofs = (dof_count + 1):(dof_count + n_int);
        dof_count = dof_count + n_int;
    else
        int_dofs = zeros(1, 0);
    end
    va_id = v_map(vkey(rec.xa, rec.ya));
    vb_id = v_map(vkey(rec.xb, rec.yb));
    edge_master(ek) = struct('q', q_E, 'va_id', va_id, 'vb_id', vb_id, 'int_dofs', int_dofs);
end

% (c) Cell interior DOFs
cell_int_start = zeros(nc, 1, 'int32');
for c = 1:nc
    p = cells(c, 4);
    n_int = (p - 1)^2;
    if n_int > 0
        cell_int_start(c) = dof_count + 1;
        dof_count = dof_count + n_int;
    end
end
nconf = dof_count;

% Helper: get sparse linear combination (cols, vals) representing vertex vid in terms of FREE DOFs
v_expr_cols = cell(n_all_v, 1);
v_expr_vals = cell(n_all_v, 1);
for vid = 1:n_all_v
    if ~is_hanging_v(vid)
        v_expr_cols{vid} = double(v_dof(vid));
        v_expr_vals{vid} = 1.0;
    else
        pek = hanging_parent_ekey(vid);
        em = edge_master(pek);
        assert(~is_hanging_v(em.va_id) && ~is_hanging_v(em.vb_id), ...
            '2:1 vertex balance violated: hanging vertex parent has hanging endpoint');
        master_dofs = [double(v_dof(em.va_id)), double(em.int_dofs), double(v_dof(em.vb_id))];
        xi_q = refs{em.q}.xi;
        w_mid = eval_bary_row(xi_q, 0.0);
        nz = abs(w_mid) > 1e-15;
        v_expr_cols{vid} = master_dofs(nz);
        v_expr_vals{vid} = w_mid(nz);
    end
end

% Step 4: Assemble sparse trace injection J (nbroken x nconf)
% Pre-estimate nnz generously
est_nnz = nbroken * (max_deg + 2);
I_arr = zeros(est_nnz, 1);
J_arr = zeros(est_nnz, 1);
V_arr = zeros(est_nnz, 1);
ptr = 0;

    function add_entries(row_idx, cols, vals)
        m = numel(cols);
        if ptr + m > numel(I_arr)
            grow = max(numel(I_arr), m + 10000);
            I_arr(end + grow) = 0;
            J_arr(end + grow) = 0;
            V_arr(end + grow) = 0;
        end
        I_arr(ptr+1:ptr+m) = row_idx;
        J_arr(ptr+1:ptr+m) = cols;
        V_arr(ptr+1:ptr+m) = vals;
        ptr = ptr + m;
    end

for c = 1:nc
    p = cells(c, 4);
    np = p + 1;
    off = offsets(c);
    st = step(c);
    xi_p = refs{p}.xi;

    % 1. Four corner vertices: (0,0), (p,0), (0,p), (p,p)
    corners_loc = [1, np, np*(np-1)+1, np*np];
    corners_vid = [v_map(vkey(X0(c), Y0(c))), v_map(vkey(X1(c), Y0(c))), ...
                   v_map(vkey(X0(c), Y1(c))), v_map(vkey(X1(c), Y1(c)))];
    for ic = 1:4
        vid = corners_vid(ic);
        add_entries(off + corners_loc(ic), v_expr_cols{vid}, v_expr_vals{vid});
    end

    % 2. Four open edges (if p >= 2)
    if p >= 2
        eks = [ekey(X0(c), Y0(c), 0, st), ...
               ekey(X0(c), Y1(c), 0, st), ...
               ekey(X0(c), Y0(c), 1, st), ...
               ekey(X1(c), Y0(c), 1, st)];
        % Local broken indices (1-based within cell) of open edge nodes
        edge_locs = { (2:p), ...                      % Bottom: iy=0, ix=1..p-1
                      (np*(np-1) + (2:p)), ...        % Top:    iy=p, ix=1..p-1
                      (1 + np*(1:p-1)), ...           % Left:   ix=0, iy=1..p-1
                      (np + np*(1:p-1)) };            % Right:  ix=p, iy=1..p-1
        for s = 1:4
            ek = eks(s);
            rec = edge_info(ek);
            if rec.parent_ek ~= 0
                % Child of a coarse hanging edge
                em = edge_master(rec.parent_ek);
                if rec.half == 1
                    xi_dst = 0.5 * (xi_p(2:p) - 1.0);
                else
                    xi_dst = 0.5 * (xi_p(2:p) + 1.0);
                end
            else
                em = edge_master(ek);
                xi_dst = xi_p(2:p);
            end
            % Interpolate from degree-q master trace onto xi_dst
            xi_q = refs{em.q}.xi;
            M_int = eval_bary_mat(xi_q, xi_dst); % (p-1) x (q+1)
            % Master trace basis nodes: [va, int_dofs, vb]
            % Expand va and vb (in case va or vb is a hanging vertex!)
            c_va = v_expr_cols{em.va_id}; v_va = v_expr_vals{em.va_id};
            c_vb = v_expr_cols{em.vb_id}; v_vb = v_expr_vals{em.vb_id};
            locs = edge_locs{s};
            for k = 1:(p-1)
                row_idx = off + locs(k);
                w_row = M_int(k, :);
                % Endpoint A contribution
                if abs(w_row(1)) > 1e-15
                    add_entries(row_idx, c_va, w_row(1) * v_va);
                end
                % Interior edge DOFs
                if em.q >= 2
                    wi = w_row(2:em.q);
                    nz = abs(wi) > 1e-15;
                    if any(nz)
                        add_entries(row_idx, double(em.int_dofs(nz)), wi(nz));
                    end
                end
                % Endpoint B contribution
                if abs(w_row(end)) > 1e-15
                    add_entries(row_idx, c_vb, w_row(end) * v_vb);
                end
            end
        end

        % 3. Cell interior DOFs
        id0 = double(cell_int_start(c));
        cnt = 0;
        for jy = 2:p
            for ix = 2:p
                cnt = cnt + 1;
                loc = ix + (jy - 1) * np;
                add_entries(off + loc, id0 + cnt - 1, 1.0);
            end
        end
    end
end

J = sparse(I_arr(1:ptr), J_arr(1:ptr), V_arr(1:ptr), nbroken, nconf);

% Step 5: Group cells by (level, deg) for batched vectorized tensor evaluation
[ug, ~, gid] = unique(cells(:, [1, 4]), 'rows');
ng = size(ug, 1);
groups = cell(ng, 1);

% Assemble exact broken mass M_b and stiffness S_b
Mb_I = cell(ng, 1); Mb_J = cell(ng, 1); Mb_V = cell(ng, 1);
Sb_I = cell(ng, 1); Sb_J = cell(ng, 1); Sb_V = cell(ng, 1);

for g = 1:ng
    lev = ug(g, 1);
    p = ug(g, 2);
    cids = find(gid == g);
    m_c = numel(cids);
    ref = refs{p};
    np = p + 1;
    n2 = np * np;

    hx = Lx / 2^lev;
    hy = Ly / 2^lev;
    Jx = 0.5 * hx;
    Jy = 0.5 * hy;

    % Cell-local broken DOF indices: n2 x m_c
    dofs = zeros(n2, m_c);
    for k = 1:m_c
        dofs(:, k) = (offsets(cids(k)) + 1) : offsets(cids(k) + 1);
    end

    % Physical coordinates of Gauss points (nq x nq x m_c)
    xc0 = x0 + cells(cids, 2)' * hx; % 1 x m_c
    yc0 = y0 + cells(cids, 3)' * hy; % 1 x m_c

    % 2D element mass & stiffness matrices (exact under common rule)
    Me = (Jx * Jy) * kron(ref.M1, ref.M1);
    Se = (Jy / Jx) * kron(ref.M1, ref.K1) + (Jx / Jy) * kron(ref.K1, ref.M1);

    [ii, jj] = ndgrid(1:n2, 1:n2);
    ii = ii(:); jj = jj(:);
    gi = dofs(ii, :);
    gj = dofs(jj, :);
    Mb_I{g} = gi(:); Mb_J{g} = gj(:); Mb_V{g} = repmat(Me(:), m_c, 1);
    Sb_I{g} = gi(:); Sb_J{g} = gj(:); Sb_V{g} = repmat(Se(:), m_c, 1);

    % Quadrature weights matrix W2 = Jx*Jy * (wq * wq') : nq x nq
    W2 = (Jx * Jy) * (ref.wq * ref.wq');

    groups{g} = struct('lev', lev, 'p', p, 'np', np, 'nq', ref.nq, ...
        'cids', cids, 'nc', m_c, 'dofs', dofs, ...
        'hx', hx, 'hy', hy, 'Jx', Jx, 'Jy', Jy, ...
        'xc0', xc0, 'yc0', yc0, 'ref', ref, 'W2', W2);
end

Mb = sparse(vertcat(Mb_I{:}), vertcat(Mb_J{:}), vertcat(Mb_V{:}), nbroken, nbroken);
Sb = sparse(vertcat(Sb_I{:}), vertcat(Sb_J{:}), vertcat(Sb_V{:}), nbroken, nbroken);
Mb = 0.5 * (Mb + Mb');
Sb = 0.5 * (Sb + Sb');

Mc = J' * Mb * J;
Mc = 0.5 * (Mc + Mc');
Sc = J' * Sb * J;
Sc = 0.5 * (Sc + Sc');

vol = Lx * Ly;
one_c = ones(nconf, 1);
m_vec = Mc * one_c;

% Verify conformity & constant reproduction
const_err = max(abs(J * one_c - 1.0));
vol_err = abs(sum(m_vec) - vol) / vol;
max_jump = 0.0;
if verify
    rng(42);
    u_rand = J * randn(nconf, 1);
    max_jump = verify_edge_continuity(u_rand, cells, offsets, edge_info, refs);
    assert(const_err < 1e-13, 'Constant reproduction failed: %.3e', const_err);
    assert(vol_err < 1e-12, 'Volume quadrature error: %.3e', vol_err);
    assert(max_jump < 1e-12, 'Trace continuity failed! max jump = %.3e', max_jump);
end

Mc_chol = decomposition(Mc, 'chol');

sp = struct('cells', cells, 'nc', nc, 'domain', domain, 'vol', vol, ...
    'Lmax', Lmax, 'quad_extra', quad_extra, 'refs', {refs}, ...
    'offsets', offsets, 'nbroken', nbroken, 'nconf', nconf, ...
    'J', J, 'Mb', Mb, 'Sb', Sb, 'Mc', Mc, 'Sc', Sc, 'Mc_chol', Mc_chol, ...
    'one_c', one_c, 'm_vec', m_vec, 'groups', {groups}, ...
    'const_err', const_err, 'max_jump', max_jump);
end

function cells = enforce_2to1_balance(cells)
% Enforce full (edge + corner) 2:1 balance on quadtree leaf array [level, ix, iy, deg]
while true
    nc = size(cells, 1);
    Lmax = max(cells(:, 1));
    if Lmax <= 1, break; end
    % Build map of cell keys at each level
    cmap = containers.Map('KeyType', 'uint64', 'ValueType', 'int32');
    ckey = @(lev, ix, iy) bitshift(uint64(lev), 40) + bitshift(uint64(iy), 20) + uint64(ix);
    for c = 1:nc
        cmap(ckey(cells(c,1), cells(c,2), cells(c,3))) = int32(c);
    end
    to_split = false(nc, 1);
    for c = 1:nc
        lev = cells(c, 1);
        if lev < 2, continue; end
        % Check all 8 neighbors of the PARENT cell (level lev-1); if any neighbor exists at level <= lev-2, split it
        px = floor(cells(c, 2) / 2);
        py = floor(cells(c, 3) / 2);
        plev = lev - 1;
        % Check coarser ancestors at level lev-2 (and coarser) in 3x3 neighborhood of parent
        for dlev = 2:lev
            al = lev - dlev;
            scale = 2^(dlev - 1);
            % Parent occupies [px, px+1] at plev; its 3x3 neighborhood at plev is [px-1..px+1]
            for dx = -1:1
                for dy = -1:1
                    nx = px + dx; ny = py + dy;
                    if nx < 0 || ny < 0 || nx >= 2^plev || ny >= 2^plev, continue; end
                    ax = floor(nx / scale);
                    ay = floor(ny / scale);
                    k = ckey(al, ax, ay);
                    if isKey(cmap, k)
                        to_split(cmap(k)) = true;
                    end
                end
            end
        end
    end
    if ~any(to_split), break; end
    keep = cells(~to_split, :);
    sp_cells = cells(to_split, :);
    ns = size(sp_cells, 1);
    children = zeros(4 * ns, 4);
    for k = 1:ns
        l = sp_cells(k, 1) + 1;
        ix = 2 * sp_cells(k, 2);
        iy = 2 * sp_cells(k, 3);
        d = sp_cells(k, 4);
        children(4*(k-1)+1 : 4*k, :) = [l, ix, iy, d; l, ix+1, iy, d; l, ix, iy+1, d; l, ix+1, iy+1, d];
    end
    cells = [keep; children];
end
% Sort deterministically for reproducibility
cells = sortrows(cells, [1, 2, 3]);
end

function w = eval_bary_row(x_src, x_dst)
ns = numel(x_src);
bw = ones(1, ns);
for i = 1:ns
    bw(i) = 1.0 / prod(x_src(i) - x_src([1:i-1, i+1:ns]));
end
d = x_dst - x_src';
[md, idx] = min(abs(d));
if md < 1e-14
    w = zeros(1, ns); w(idx) = 1.0;
else
    t = bw ./ d;
    w = t / sum(t);
end
end

function M = eval_bary_mat(x_src, x_dst)
M = zeros(numel(x_dst), numel(x_src));
for i = 1:numel(x_dst)
    M(i, :) = eval_bary_row(x_src, x_dst(i));
end
end

function max_jump = verify_edge_continuity(u, cells, offsets, edge_info, refs)
max_jump = 0.0;
eks = cell2mat(keys(edge_info));
for idx = 1:numel(eks)
    rec = edge_info(eks(idx));
    if rec.parent_ek ~= 0
        % Compare child cell(s) against parent coarse cell
        prec = edge_info(rec.parent_ek);
        cp = prec.cells(1, 1); sp_side = prec.cells(1, 2);
        cf = rec.cells(1, 1);  sf_side = rec.cells(1, 2);
        pp = cells(cp, 4); pf = cells(cf, 4);
        ntest = max(pp, pf) + 3;
        t = linspace(-1, 1, ntest)';
        t_parent = (rec.half == 1) * (0.5*(t - 1)) + (rec.half == 2) * (0.5*(t + 1));
        vp = eval_bary_mat(refs{pp}.xi, t_parent) * extract_edge(u, offsets(cp), pp, sp_side);
        vf = eval_bary_mat(refs{pf}.xi, t) * extract_edge(u, offsets(cf), pf, sf_side);
        max_jump = max(max_jump, max(abs(vp - vf)));
    elseif size(rec.cells, 1) == 2
        c1 = rec.cells(1, 1); s1 = rec.cells(1, 2);
        c2 = rec.cells(2, 1); s2 = rec.cells(2, 2);
        p1 = cells(c1, 4); p2 = cells(c2, 4);
        ntest = max(p1, p2) + 3;
        t = linspace(-1, 1, ntest)';
        v1 = eval_bary_mat(refs{p1}.xi, t) * extract_edge(u, offsets(c1), p1, s1);
        v2 = eval_bary_mat(refs{p2}.xi, t) * extract_edge(u, offsets(c2), p2, s2);
        max_jump = max(max_jump, max(abs(v1 - v2)));
    end
end
end

function ev = extract_edge(u, off, p, side)
np = p + 1;
U = reshape(u(off+1 : off+np*np), np, np);
switch side
    case 1, ev = U(:, 1);
    case 2, ev = U(:, np);
    case 3, ev = U(1, :)';
    case 4, ev = U(np, :)';
end
end
