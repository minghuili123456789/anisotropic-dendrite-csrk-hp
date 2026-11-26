function sp = octree_build_space(cells, domain, quad_extra, verify)
%OCTREE_BUILD_SPACE Build conforming nonmatching hp spectral-element space on a 2:1-balanced octree.
% cells: Ncell x 5 integer array [level, ix, iy, iz, deg], where 0 <= ix,iy,iz < 2^level.
% domain: [x0, x1, y0, y1, z0, z1].
% quad_extra: extra Gauss points above 3*p + 1 (default 0).
% verify: if true (default), verify constant reproduction and exact 3D trace continuity.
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

cells = enforce_2to1_balance_3d(cells);
nc = size(cells, 1);
Lmax = max(cells(:, 1));
S_grid = 2^Lmax;
assert(S_grid <= 1024, 'Lmax <= 10 supported by 64-bit integer keys');

x0 = domain(1); x1 = domain(2); Lx = x1 - x0;
y0 = domain(3); y1 = domain(4); Ly = y1 - y0;
z0 = domain(5); z1 = domain(6); Lz = z1 - z0;

max_deg = max(cells(:, 5));
refs = cell(max_deg, 1);
for p = 1:max_deg
    refs{p} = gll_gauss_tables(p, quad_extra);
end

nloc = (cells(:, 5) + 1).^3;
offsets = [0; cumsum(nloc)];
nbroken = offsets(end);

step = 2.^(Lmax - cells(:, 1));
X0 = cells(:, 2) .* step; X1 = X0 + step;
Y0 = cells(:, 3) .* step; Y1 = Y0 + step;
Z0 = cells(:, 4) .* step; Z1 = Z0 + step;

% Bit-packed uint64 keys (11 bits per coord, coords in 0..1024)
vkey = @(X, Y, Z) uint64(X) + bitshift(uint64(Y), 11) + bitshift(uint64(Z), 22);
ekey = @(X, Y, Z, d, len) uint64(X) + bitshift(uint64(Y), 11) + bitshift(uint64(Z), 22) ...
                        + bitshift(uint64(d), 33) + bitshift(uint64(len), 35);
fkey = @(X, Y, Z, d, len) ekey(X, Y, Z, d, len); % separate maps, same packing

% 1. Collect all unique corner vertices
all_vk = [vkey(X0,Y0,Z0); vkey(X1,Y0,Z0); vkey(X0,Y1,Z0); vkey(X1,Y1,Z0); ...
          vkey(X0,Y0,Z1); vkey(X1,Y0,Z1); vkey(X0,Y1,Z1); vkey(X1,Y1,Z1)];
uniq_vk = unique(all_vk);
n_v = numel(uniq_vk);
v_map = containers.Map('KeyType', 'uint64', 'ValueType', 'int32');
for k = 1:n_v, v_map(uniq_vk(k)) = int32(k); end

% 2. Register all cell faces (6 per cell) and detect split faces
face_info = containers.Map('KeyType', 'uint64', 'ValueType', 'any');
v_type = zeros(n_v, 1, 'int8'); % 0=regular, 1=edge-hanging, 2=face-hanging
v_parent = zeros(n_v, 1, 'uint64');
midline_edges = containers.Map('KeyType', 'uint64', 'ValueType', 'any');

for c = 1:nc
    st = step(c);
    f_specs = [X0(c), Y0(c), Z0(c), 0, st;   % 1: x=X0
               X1(c), Y0(c), Z0(c), 0, st;   % 2: x=X1
               X0(c), Y0(c), Z0(c), 1, st;   % 3: y=Y0
               X0(c), Y1(c), Z0(c), 1, st;   % 4: y=Y1
               X0(c), Y0(c), Z0(c), 2, st;   % 5: z=Z0
               X0(c), Y0(c), Z1(c), 2, st];  % 6: z=Z1
    for s = 1:6
        xa = f_specs(s,1); ya = f_specs(s,2); za = f_specs(s,3); nd = f_specs(s,4);
        fk = fkey(xa, ya, za, nd, st);
        if isKey(face_info, fk)
            rec = face_info(fk);
            rec.cells(end+1, :) = [c, s];
            face_info(fk) = rec;
        else
            rec = struct('x', xa, 'y', ya, 'z', za, 'nd', nd, 'len', st, ...
                'cells', [c, s], 'has_center', false, 'parent_fk', uint64(0), 'qa', 0, 'qb', 0);
            if mod(st, 2) == 0
                hs = st / 2;
                [cx, cy, cz] = face_pt(xa, ya, za, nd, hs, hs);
                cvk = vkey(cx, cy, cz);
                if isKey(v_map, cvk)
                    rec.has_center = true;
                    cid = v_map(cvk);
                    v_type(cid) = 2;
                    v_parent(cid) = fk;
                    % Register the 4 interior midline edges of this split face
                    [du, dv] = face_axes(nd);
                    % u-directed midlines at v = hs: (0, hs)-(hs, hs) and (hs, hs)-(st, hs)
                    [mx, my, mz] = face_pt(xa, ya, za, nd, 0, hs);
                    midline_edges(ekey(mx, my, mz, du, hs)) = struct('fk', fk, 'fixed_axis', 2, 'half', 1);
                    midline_edges(ekey(cx, cy, cz, du, hs)) = struct('fk', fk, 'fixed_axis', 2, 'half', 2);
                    % v-directed midlines at u = hs: (hs, 0)-(hs, hs) and (hs, hs)-(hs, st)
                    [nx, ny, nz] = face_pt(xa, ya, za, nd, hs, 0);
                    midline_edges(ekey(nx, ny, nz, dv, hs)) = struct('fk', fk, 'fixed_axis', 1, 'half', 1);
                    midline_edges(ekey(cx, cy, cz, dv, hs)) = struct('fk', fk, 'fixed_axis', 1, 'half', 2);
                end
            end
            face_info(fk) = rec;
        end
    end
end

% Link 4 quadrant child faces to their parent coarse face
all_fks = cell2mat(keys(face_info));
for idx = 1:numel(all_fks)
    fk = all_fks(idx);
    rec = face_info(fk);
    if rec.has_center
        hs = rec.len / 2;
        for qa = 0:1
            for qb = 0:1
                [qx, qy, qz] = face_pt(rec.x, rec.y, rec.z, rec.nd, qa*hs, qb*hs);
                cfk = fkey(qx, qy, qz, rec.nd, hs);
                if isKey(face_info, cfk)
                    crec = face_info(cfk);
                    crec.parent_fk = fk;
                    crec.qa = qa; crec.qb = qb;
                    face_info(cfk) = crec;
                end
            end
        end
    end
end

% 3. Register all cell edges (12 per cell) and detect split edges
edge_info = containers.Map('KeyType', 'uint64', 'ValueType', 'any');
for c = 1:nc
    st = step(c);
    e_specs = [ ...
        X0(c), Y0(c), Z0(c), 0; X0(c), Y1(c), Z0(c), 0; X0(c), Y0(c), Z1(c), 0; X0(c), Y1(c), Z1(c), 0; ...
        X0(c), Y0(c), Z0(c), 1; X1(c), Y0(c), Z0(c), 1; X0(c), Y0(c), Z1(c), 1; X1(c), Y0(c), Z1(c), 1; ...
        X0(c), Y0(c), Z0(c), 2; X1(c), Y0(c), Z0(c), 2; X0(c), Y1(c), Z0(c), 2; X1(c), Y1(c), Z0(c), 2];
    for s = 1:12
        xa = e_specs(s,1); ya = e_specs(s,2); za = e_specs(s,3); d = e_specs(s,4);
        ek = ekey(xa, ya, za, d, st);
        if isKey(edge_info, ek)
            rec = edge_info(ek);
            rec.cells(end+1) = c;
            edge_info(ek) = rec;
        else
            rec = struct('x', xa, 'y', ya, 'z', za, 'd', d, 'len', st, ...
                'cells', c, 'has_mid', false, 'parent_ek', uint64(0), 'half', 0, ...
                'is_midline', isKey(midline_edges, ek));
            if ~rec.is_midline && mod(st, 2) == 0
                hs = st / 2;
                [mx, my, mz] = edge_pt(xa, ya, za, d, hs);
                mvk = vkey(mx, my, mz);
                if isKey(v_map, mvk)
                    rec.has_mid = true;
                    mid = v_map(mvk);
                    if v_type(mid) == 0
                        v_type(mid) = 1;
                        v_parent(mid) = ek;
                    end
                end
            end
            edge_info(ek) = rec;
        end
    end
end

all_eks = cell2mat(keys(edge_info));
for idx = 1:numel(all_eks)
    ek = all_eks(idx);
    rec = edge_info(ek);
    if rec.has_mid
        hs = rec.len / 2;
        ek1 = ekey(rec.x, rec.y, rec.z, rec.d, hs);
        [mx, my, mz] = edge_pt(rec.x, rec.y, rec.z, rec.d, hs);
        ek2 = ekey(mx, my, mz, rec.d, hs);
        for h = 1:2
            if h == 1, cek = ek1; else, cek = ek2; end
            if isKey(edge_info, cek)
                crec = edge_info(cek);
                crec.parent_ek = ek;
                crec.half = h;
                edge_info(cek) = crec;
            end
        end
    end
end

% 4. Allocate free conforming DOFs (compute face & edge degrees with exact trace consistency!)
dof_count = 0;
v_dof = zeros(n_v, 1, 'int32');
for vid = 1:n_v
    if v_type(vid) == 0
        dof_count = dof_count + 1;
        v_dof(vid) = dof_count;
    end
end

% First compute raw minimum cell degrees on maximal edges and maximal faces
edge_q = containers.Map('KeyType', 'uint64', 'ValueType', 'int32');
for idx = 1:numel(all_eks)
    ek = all_eks(idx);
    rec = edge_info(ek);
    if rec.parent_ek ~= 0 || rec.is_midline, continue; end
    qE = min(cells(rec.cells, 5));
    if rec.has_mid
        hs = rec.len / 2;
        ek1 = ekey(rec.x, rec.y, rec.z, rec.d, hs);
        [mx, my, mz] = edge_pt(rec.x, rec.y, rec.z, rec.d, hs);
        ek2 = ekey(mx, my, mz, rec.d, hs);
        if isKey(edge_info, ek1), qE = min(qE, min(cells(edge_info(ek1).cells, 5))); end
        if isKey(edge_info, ek2), qE = min(qE, min(cells(edge_info(ek2).cells, 5))); end
    end
    edge_q(ek) = int32(qE);
end

face_q = containers.Map('KeyType', 'uint64', 'ValueType', 'int32');
face_beks = containers.Map('KeyType', 'uint64', 'ValueType', 'any');
for idx = 1:numel(all_fks)
    fk = all_fks(idx);
    rec = face_info(fk);
    if rec.parent_fk ~= 0, continue; end
    qF = min(cells(rec.cells(:, 1), 5));
    if rec.has_center
        hs = rec.len / 2;
        for qa = 0:1
            for qb = 0:1
                [qx, qy, qz] = face_pt(rec.x, rec.y, rec.z, rec.nd, qa*hs, qb*hs);
                cfk = fkey(qx, qy, qz, rec.nd, hs);
                if isKey(face_info, cfk)
                    qF = min(qF, min(cells(face_info(cfk).cells(:, 1), 5)));
                end
            end
        end
    end
    [du, dv] = face_axes(rec.nd);
    [ux1, uy1, uz1] = face_pt(rec.x, rec.y, rec.z, rec.nd, 0, rec.len);
    [vx1, vy1, vz1] = face_pt(rec.x, rec.y, rec.z, rec.nd, rec.len, 0);
    b_eks = [ekey(rec.x, rec.y, rec.z, du, rec.len), ...
             ekey(ux1, uy1, uz1, du, rec.len), ...
             ekey(rec.x, rec.y, rec.z, dv, rec.len), ...
             ekey(vx1, vy1, vz1, dv, rec.len)];
    face_q(fk) = int32(qF);
    face_beks(fk) = b_eks;
end

% Fixed-point consistency propagation:
% Every boundary edge E of a maximal face F must satisfy deg(master(E)) <= qF!
% (If E is a midline edge of a coarser face F_p, then q_{F_p} <= qF as well.)
fk_list = cell2mat(keys(face_q));
changed_q = true;
while changed_q
    changed_q = false;
    for idx = 1:numel(fk_list)
        fk = fk_list(idx);
        qF = face_q(fk);
        b_eks = face_beks(fk);
        for s = 1:4
            ek = b_eks(s);
            erec = edge_info(ek);
            if erec.is_midline
                pfk = midline_edges(ek).fk;
                if face_q(pfk) > qF
                    face_q(pfk) = qF;
                    changed_q = true;
                end
            else
                mek = ek;
                if erec.parent_ek ~= 0, mek = erec.parent_ek; end
                if edge_q(mek) > qF
                    edge_q(mek) = qF;
                    changed_q = true;
                end
            end
        end
    end
end

% Allocate maximal edge DOFs
edge_master = containers.Map('KeyType', 'uint64', 'ValueType', 'any');
ek_list = cell2mat(keys(edge_q));
for idx = 1:numel(ek_list)
    ek = ek_list(idx);
    rec = edge_info(ek);
    qE = double(edge_q(ek));
    n_int = qE - 1;
    if n_int > 0
        int_dofs = (dof_count + 1):(dof_count + n_int);
        dof_count = dof_count + n_int;
    else
        int_dofs = zeros(1, 0);
    end
    [xb, yb, zb] = edge_pt(rec.x, rec.y, rec.z, rec.d, rec.len);
    edge_master(ek) = struct('q', qE, 'len', rec.len, 'has_mid', rec.has_mid, ...
        'va', v_map(vkey(rec.x, rec.y, rec.z)), 'vb', v_map(vkey(xb, yb, zb)), ...
        'int_dofs', int_dofs, 'x', rec.x, 'y', rec.y, 'z', rec.z, 'd', rec.d);
end

% Allocate maximal face DOFs
face_master = containers.Map('KeyType', 'uint64', 'ValueType', 'any');
for idx = 1:numel(fk_list)
    fk = fk_list(idx);
    rec = face_info(fk);
    qF = double(face_q(fk));
    n_int = (qF - 1)^2;
    if n_int > 0
        int_dofs = (dof_count + 1):(dof_count + n_int);
        dof_count = dof_count + n_int;
    else
        int_dofs = zeros(1, 0);
    end
    face_master(fk) = struct('q', qF, 'len', rec.len, 'has_center', rec.has_center, ...
        'x', rec.x, 'y', rec.y, 'z', rec.z, 'nd', rec.nd, ...
        'b_eks', face_beks(fk), 'int_dofs', int_dofs);
end

% Cell interiors
cell_int_start = zeros(nc, 1, 'int32');
for c = 1:nc
    p = cells(c, 5);
    ni = (p - 1)^3;
    if ni > 0
        cell_int_start(c) = dof_count + 1;
        dof_count = dof_count + ni;
    end
end
nconf = dof_count;

% 5. Coarse-to-fine topological expansion of vertices, maximal edges, and maximal faces
v_expr = cell(n_v, 1);
for vid = 1:n_v
    if v_type(vid) == 0
        v_expr{vid} = struct('c', double(v_dof(vid)), 'v', 1.0);
    end
end

edge_trace = containers.Map('KeyType', 'uint64', 'ValueType', 'any');
face_trace = containers.Map('KeyType', 'uint64', 'ValueType', 'any');

uniq_lens = sort(unique(step), 'descend');
em_keys = cell2mat(keys(edge_master));
fm_keys = cell2mat(keys(face_master));

for li = 1:numel(uniq_lens)
    cur_len = uniq_lens(li);

    % (a) Expand all maximal edges of size cur_len
    for idx = 1:numel(em_keys)
        ek = em_keys(idx);
        em = edge_master(ek);
        if em.len ~= cur_len, continue; end
        q = em.q;
        tr = cell(q + 1, 1);
        tr{1} = v_expr{em.va};
        for k = 1:(q - 1)
            tr{k + 1} = struct('c', double(em.int_dofs(k)), 'v', 1.0);
        end
        tr{q + 1} = v_expr{em.vb};
        edge_trace(ek) = tr;
        if em.has_mid
            [mx, my, mz] = edge_pt(em.x, em.y, em.z, em.d, cur_len / 2);
            mid = v_map(vkey(mx, my, mz));
            w0 = eval_bary_row3(refs{q}.xi, 0.0);
            v_expr{mid} = combine_exprs(w0, tr);
        end
    end

    % (b) Expand all maximal faces of size cur_len
    for idx = 1:numel(fm_keys)
        fk = fm_keys(idx);
        fm = face_master(fk);
        if fm.len ~= cur_len, continue; end
        q = fm.q;
        nq1 = q + 1;
        xi_q = refs{q}.xi;
        F_tr = cell(nq1, nq1); % indexed (iu, iv) in 1..q+1

        % 4 corners
        [c00x, c00y, c00z] = face_pt(fm.x, fm.y, fm.z, fm.nd, 0, 0);
        [c10x, c10y, c10z] = face_pt(fm.x, fm.y, fm.z, fm.nd, cur_len, 0);
        [c01x, c01y, c01z] = face_pt(fm.x, fm.y, fm.z, fm.nd, 0, cur_len);
        [c11x, c11y, c11z] = face_pt(fm.x, fm.y, fm.z, fm.nd, cur_len, cur_len);
        F_tr{1, 1}     = v_expr{v_map(vkey(c00x, c00y, c00z))};
        F_tr{nq1, 1}   = v_expr{v_map(vkey(c10x, c10y, c10z))};
        F_tr{1, nq1}   = v_expr{v_map(vkey(c01x, c01y, c01z))};
        F_tr{nq1, nq1} = v_expr{v_map(vkey(c11x, c11y, c11z))};

        if q >= 2
            % 4 boundary edges evaluated at interior GLL nodes xi_q(2:q)
            % b_eks = [bottom(v=0,u), top(v=len,u), left(u=0,v), right(u=len,v)]
            e_b = eval_edge_at_xi(fm.b_eks(1), xi_q(2:q), edge_info, edge_master, edge_trace, midline_edges, face_master, face_trace, refs);
            e_t = eval_edge_at_xi(fm.b_eks(2), xi_q(2:q), edge_info, edge_master, edge_trace, midline_edges, face_master, face_trace, refs);
            e_l = eval_edge_at_xi(fm.b_eks(3), xi_q(2:q), edge_info, edge_master, edge_trace, midline_edges, face_master, face_trace, refs);
            e_r = eval_edge_at_xi(fm.b_eks(4), xi_q(2:q), edge_info, edge_master, edge_trace, midline_edges, face_master, face_trace, refs);
            for k = 1:(q - 1)
                F_tr{k+1, 1}   = e_b{k};
                F_tr{k+1, nq1} = e_t{k};
                F_tr{1, k+1}   = e_l{k};
                F_tr{nq1, k+1} = e_r{k};
            end
            % Interior face DOFs
            cnt = 0;
            for jv = 2:q
                for iu = 2:q
                    cnt = cnt + 1;
                    F_tr{iu, jv} = struct('c', double(fm.int_dofs(cnt)), 'v', 1.0);
                end
            end
        end

        face_trace(fk) = F_tr;

        if fm.has_center
            [cx, cy, cz] = face_pt(fm.x, fm.y, fm.z, fm.nd, cur_len/2, cur_len/2);
            cid = v_map(vkey(cx, cy, cz));
            w0 = eval_bary_row3(xi_q, 0.0);
            W2 = w0' * w0;
            v_expr{cid} = combine_exprs(W2(:)', F_tr(:));
        end
    end
end

% 6. Assemble sparse trace injection J (nbroken x nconf)
est_nnz = nbroken * (max_deg + 1)^2;
I_arr = zeros(est_nnz, 1);
J_arr = zeros(est_nnz, 1);
V_arr = zeros(est_nnz, 1);
ptr = 0;

    function add_row(row_idx, expr)
        m = numel(expr.c);
        if ptr + m > numel(I_arr)
            grow = max(numel(I_arr), m + 50000);
            I_arr(end + grow) = 0; J_arr(end + grow) = 0; V_arr(end + grow) = 0;
        end
        I_arr(ptr+1:ptr+m) = row_idx;
        J_arr(ptr+1:ptr+m) = expr.c;
        V_arr(ptr+1:ptr+m) = expr.v;
        ptr = ptr + m;
    end

for c = 1:nc
    p = cells(c, 5);
    np = p + 1;
    off = offsets(c);
    st = step(c);
    xi_p = refs{p}.xi;
    filled = false(np, np, np);

    % Fill all 6 faces (this covers all 8 corners, 12 edges, and 6 open faces)
    f_specs = [X0(c), Y0(c), Z0(c), 0;
               X1(c), Y0(c), Z0(c), 0;
               X0(c), Y0(c), Z0(c), 1;
               X0(c), Y1(c), Z0(c), 1;
               X0(c), Y0(c), Z0(c), 2;
               X0(c), Y0(c), Z1(c), 2];
    for s = 1:6
        fk = fkey(f_specs(s,1), f_specs(s,2), f_specs(s,3), f_specs(s,4), st);
        frec = face_info(fk);
        if frec.parent_fk ~= 0
            fm = face_master(frec.parent_fk);
            F_tr = face_trace(frec.parent_fk);
            xi_u = (frec.qa == 0) * (0.5*(xi_p - 1)) + (frec.qa == 1) * (0.5*(xi_p + 1));
            xi_v = (frec.qb == 0) * (0.5*(xi_p - 1)) + (frec.qb == 1) * (0.5*(xi_p + 1));
        else
            fm = face_master(fk);
            F_tr = face_trace(fk);
            xi_u = xi_p; xi_v = xi_p;
        end
        xi_q = refs{fm.q}.xi;
        Mu = eval_bary_mat3(xi_q, xi_u); % np x (q+1)
        Mv = eval_bary_mat3(xi_q, xi_v); % np x (q+1)
        F_flat = F_tr(:);
        for iv = 1:np
            for iu = 1:np
                % Map (iu, iv) on face s to 3D local indices (ix, iy, iz)
                switch s
                    case 1, ix = 1;  iy = iu; iz = iv;
                    case 2, ix = np; iy = iu; iz = iv;
                    case 3, ix = iu; iy = 1;  iz = iv;
                    case 4, ix = iu; iy = np; iz = iv;
                    case 5, ix = iu; iy = iv; iz = 1;
                    case 6, ix = iu; iy = iv; iz = np;
                end
                if filled(ix, iy, iz), continue; end
                filled(ix, iy, iz) = true;
                W2 = Mu(iu, :)' * Mv(iv, :);
                expr = combine_exprs(W2(:)', F_flat);
                loc = ix + np*(iy - 1) + np*np*(iz - 1);
                add_row(off + loc, expr);
            end
        end
    end

    % Fill cell interior DOFs
    if p >= 2
        id0 = double(cell_int_start(c));
        cnt = 0;
        for iz = 2:p
            for iy = 2:p
                for ix = 2:p
                    cnt = cnt + 1;
                    loc = ix + np*(iy - 1) + np*np*(iz - 1);
                    add_row(off + loc, struct('c', id0 + cnt - 1, 'v', 1.0));
                end
            end
        end
    end
end

J = sparse(I_arr(1:ptr), J_arr(1:ptr), V_arr(1:ptr), nbroken, nconf);

% 7. Group cells by (level, deg) and assemble exact broken/conforming mass & stiffness
[ug, ~, gid] = unique(cells(:, [1, 5]), 'rows');
ng = size(ug, 1);
groups = cell(ng, 1);
Mb_I = cell(ng, 1); Mb_J = cell(ng, 1); Mb_V = cell(ng, 1);
Sb_I = cell(ng, 1); Sb_J = cell(ng, 1); Sb_V = cell(ng, 1);

for g = 1:ng
    lev = ug(g, 1);
    p = ug(g, 2);
    cids = find(gid == g);
    m_c = numel(cids);
    ref = refs{p};
    np = p + 1;
    n3 = np^3;

    hx = Lx / 2^lev; hy = Ly / 2^lev; hz = Lz / 2^lev;
    Jx = 0.5 * hx;   Jy = 0.5 * hy;   Jz = 0.5 * hz;

    dofs = zeros(n3, m_c);
    for k = 1:m_c
        dofs(:, k) = (offsets(cids(k)) + 1) : offsets(cids(k) + 1);
    end
    xc0 = x0 + cells(cids, 2)' * hx;
    yc0 = y0 + cells(cids, 3)' * hy;
    zc0 = z0 + cells(cids, 4)' * hz;

    M1 = ref.M1; K1 = ref.K1;
    Me = (Jx * Jy * Jz) * kron(kron(M1, M1), M1);
    Se = (Jy * Jz / Jx) * kron(kron(M1, M1), K1) ...
       + (Jx * Jz / Jy) * kron(kron(M1, K1), M1) ...
       + (Jx * Jy / Jz) * kron(kron(K1, M1), M1);

    [ii, jj] = ndgrid(1:n3, 1:n3);
    gi = dofs(ii(:), :); gj = dofs(jj(:), :);
    Mb_I{g} = gi(:); Mb_J{g} = gj(:); Mb_V{g} = repmat(Me(:), m_c, 1);
    Sb_I{g} = gi(:); Sb_J{g} = gj(:); Sb_V{g} = repmat(Se(:), m_c, 1);

    % 3D quadrature weight tensor: nq x nq x nq
    wq = ref.wq;
    W3 = (Jx * Jy * Jz) * reshape(wq * (wq' ), ref.nq, ref.nq, 1) .* reshape(wq, 1, 1, ref.nq);

    groups{g} = struct('lev', lev, 'p', p, 'np', np, 'nq', ref.nq, ...
        'cids', cids, 'nc', m_c, 'dofs', dofs, ...
        'hx', hx, 'hy', hy, 'hz', hz, 'Jx', Jx, 'Jy', Jy, 'Jz', Jz, ...
        'xc0', xc0, 'yc0', yc0, 'zc0', zc0, 'ref', ref, 'W3', W3);
end

Mb = sparse(vertcat(Mb_I{:}), vertcat(Mb_J{:}), vertcat(Mb_V{:}), nbroken, nbroken);
Sb = sparse(vertcat(Sb_I{:}), vertcat(Sb_J{:}), vertcat(Sb_V{:}), nbroken, nbroken);
Mb = 0.5 * (Mb + Mb'); Sb = 0.5 * (Sb + Sb');
Mc = J' * Mb * J; Mc = 0.5 * (Mc + Mc');
Sc = J' * Sb * J; Sc = 0.5 * (Sc + Sc');

vol = Lx * Ly * Lz;
one_c = ones(nconf, 1);
m_vec = Mc * one_c;
const_err = max(abs(J * one_c - 1.0));
vol_err = abs(sum(m_vec) - vol) / vol;
max_jump = 0.0;
if verify
    rng(42);
    u_rand = J * randn(nconf, 1);
    max_jump = verify_face_continuity_3d(u_rand, cells, offsets, face_info, refs);
    assert(const_err < 1e-13, '3D constant reproduction failed: %.3e', const_err);
    assert(vol_err < 1e-13, '3D volume error: %.3e', vol_err);
    assert(max_jump < 1e-12, '3D face continuity failed! max jump = %.3e', max_jump);
end

Mc_chol = decomposition(Mc, 'chol');
sp = struct('cells', cells, 'nc', nc, 'domain', domain, 'vol', vol, ...
    'Lmax', Lmax, 'quad_extra', quad_extra, 'refs', {refs}, ...
    'offsets', offsets, 'nbroken', nbroken, 'nconf', nconf, ...
    'J', J, 'Mb', Mb, 'Sb', Sb, 'Mc', Mc, 'Sc', Sc, 'Mc_chol', Mc_chol, ...
    'one_c', one_c, 'm_vec', m_vec, 'groups', {groups}, ...
    'const_err', const_err, 'max_jump', max_jump);
end

function cells = enforce_2to1_balance_3d(cells)
while true
    nc = size(cells, 1);
    Lmax = max(cells(:, 1));
    if Lmax <= 1, break; end
    ckey = @(lev, ix, iy, iz) bitshift(uint64(lev), 45) + bitshift(uint64(iz), 30) ...
                            + bitshift(uint64(iy), 15) + uint64(ix);
    cmap = containers.Map('KeyType', 'uint64', 'ValueType', 'int32');
    for c = 1:nc
        cmap(ckey(cells(c,1), cells(c,2), cells(c,3), cells(c,4))) = int32(c);
    end
    to_split = false(nc, 1);
    for c = 1:nc
        lev = cells(c, 1);
        if lev < 2, continue; end
        px = floor(cells(c,2)/2); py = floor(cells(c,3)/2); pz = floor(cells(c,4)/2);
        plev = lev - 1; lim = 2^plev;
        for dlev = 2:lev
            al = lev - dlev; scale = 2^(dlev - 1);
            for dx = -1:1
                nx = px + dx; if nx < 0 || nx >= lim, continue; end
                ax = floor(nx / scale);
                for dy = -1:1
                    ny = py + dy; if ny < 0 || ny >= lim, continue; end
                    ay = floor(ny / scale);
                    for dz = -1:1
                        nz = pz + dz; if nz < 0 || nz >= lim, continue; end
                        k = ckey(al, ax, ay, floor(nz / scale));
                        if isKey(cmap, k), to_split(cmap(k)) = true; end
                    end
                end
            end
        end
    end
    if ~any(to_split), break; end
    keep = cells(~to_split, :);
    sp_c = cells(to_split, :);
    ns = size(sp_c, 1);
    ch = zeros(8*ns, 5);
    ptr = 0;
    for k = 1:ns
        l = sp_c(k,1) + 1; ix = 2*sp_c(k,2); iy = 2*sp_c(k,3); iz = 2*sp_c(k,4); d = sp_c(k,5);
        for dz = 0:1
            for dy = 0:1
                for dx = 0:1
                    ptr = ptr + 1;
                    ch(ptr, :) = [l, ix+dx, iy+dy, iz+dz, d];
                end
            end
        end
    end
    cells = [keep; ch];
end
cells = sortrows(cells, [1, 2, 3, 4]);
end

function [du, dv] = face_axes(nd)
if nd == 0, du = 1; dv = 2;
elseif nd == 1, du = 0; dv = 2;
else, du = 0; dv = 1;
end
end

function [x, y, z] = face_pt(xa, ya, za, nd, u, v)
if nd == 0,     x = xa;     y = ya + u; z = za + v;
elseif nd == 1, x = xa + u; y = ya;     z = za + v;
else,           x = xa + u; y = ya + v; z = za;
end
end

function [x, y, z] = edge_pt(xa, ya, za, d, s)
x = xa + (d == 0)*s;
y = ya + (d == 1)*s;
z = za + (d == 2)*s;
end

function out = eval_edge_at_xi(ek, xi_dst, edge_info, edge_master, edge_trace, midline_edges, face_master, face_trace, refs)
ndst = numel(xi_dst);
out = cell(ndst, 1);
rec = edge_info(ek);
if rec.is_midline
    ml = midline_edges(ek);
    fm = face_master(ml.fk);
    F_tr = face_trace(ml.fk);
    xi_q = refs{fm.q}.xi;
    w0 = eval_bary_row3(xi_q, 0.0);
    xi_half = (ml.half == 1) * (0.5*(xi_dst - 1)) + (ml.half == 2) * (0.5*(xi_dst + 1));
    Mh = eval_bary_mat3(xi_q, xi_half);
    F_flat = F_tr(:);
    for k = 1:ndst
        if ml.fixed_axis == 2
            W2 = Mh(k, :)' * w0;
        else
            W2 = w0' * Mh(k, :);
        end
        out{k} = combine_exprs(W2(:)', F_flat);
    end
elseif rec.parent_ek ~= 0
    em = edge_master(rec.parent_ek);
    tr = edge_trace(rec.parent_ek);
    xi_half = (rec.half == 1) * (0.5*(xi_dst - 1)) + (rec.half == 2) * (0.5*(xi_dst + 1));
    Mh = eval_bary_mat3(refs{em.q}.xi, xi_half);
    for k = 1:ndst
        out{k} = combine_exprs(Mh(k, :), tr);
    end
else
    em = edge_master(ek);
    tr = edge_trace(ek);
    Mh = eval_bary_mat3(refs{em.q}.xi, xi_dst);
    for k = 1:ndst
        out{k} = combine_exprs(Mh(k, :), tr);
    end
end
end

function expr = combine_exprs(weights, expr_list)
nz = abs(weights) > 1e-15;
idx = find(nz);
if isempty(idx)
    expr = struct('c', zeros(1,0), 'v', zeros(1,0));
    return;
end
if numel(idx) == 1
    e = expr_list{idx};
    expr = struct('c', e.c, 'v', weights(idx) * e.v);
    return;
end
% Concatenate and coalesce duplicate columns
tot = 0;
for k = 1:numel(idx), tot = tot + numel(expr_list{idx(k)}.c); end
cols = zeros(1, tot); vals = zeros(1, tot);
p = 0;
for k = 1:numel(idx)
    e = expr_list{idx(k)};
    m = numel(e.c);
    cols(p+1:p+m) = e.c;
    vals(p+1:p+m) = weights(idx(k)) * e.v;
    p = p + m;
end
[sc, ord] = sort(cols);
sv = vals(ord);
% Group identical sorted cols
[uc, ~, ic] = unique(sc);
uv = accumarray(ic, sv(:))';
keep = abs(uv) > 1e-15;
expr = struct('c', uc(keep), 'v', uv(keep));
end

function w = eval_bary_row3(x_src, x_dst)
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
    t = bw ./ d; w = t / sum(t);
end
end

function M = eval_bary_mat3(x_src, x_dst)
M = zeros(numel(x_dst), numel(x_src));
for i = 1:numel(x_dst), M(i, :) = eval_bary_row3(x_src, x_dst(i)); end
end

function max_jump = verify_face_continuity_3d(u, cells, offsets, face_info, refs)
max_jump = 0.0;
fks = cell2mat(keys(face_info));
for idx = 1:numel(fks)
    rec = face_info(fks(idx));
    if rec.parent_fk ~= 0
        prec = face_info(rec.parent_fk);
        cp = prec.cells(1,1); sp_s = prec.cells(1,2);
        cf = rec.cells(1,1);  sf_s = rec.cells(1,2);
        pp = cells(cp, 5); pf = cells(cf, 5);
        t = linspace(-1, 1, max(pp, pf) + 2)';
        tu = (rec.qa == 0)*(0.5*(t - 1)) + (rec.qa == 1)*(0.5*(t + 1));
        tv = (rec.qb == 0)*(0.5*(t - 1)) + (rec.qb == 1)*(0.5*(t + 1));
        Fp = extract_face_3d(u, offsets(cp), pp, sp_s);
        Ff = extract_face_3d(u, offsets(cf), pf, sf_s);
        vp = eval_bary_mat3(refs{pp}.xi, tu) * Fp * eval_bary_mat3(refs{pp}.xi, tv)';
        vf = eval_bary_mat3(refs{pf}.xi, t)  * Ff * eval_bary_mat3(refs{pf}.xi, t)';
        max_jump = max(max_jump, max(abs(vp(:) - vf(:))));
    elseif size(rec.cells, 1) == 2
        c1 = rec.cells(1,1); s1 = rec.cells(1,2);
        c2 = rec.cells(2,1); s2 = rec.cells(2,2);
        p1 = cells(c1, 5); p2 = cells(c2, 5);
        t = linspace(-1, 1, max(p1, p2) + 2)';
        F1 = extract_face_3d(u, offsets(c1), p1, s1);
        F2 = extract_face_3d(u, offsets(c2), p2, s2);
        v1 = eval_bary_mat3(refs{p1}.xi, t) * F1 * eval_bary_mat3(refs{p1}.xi, t)';
        v2 = eval_bary_mat3(refs{p2}.xi, t) * F2 * eval_bary_mat3(refs{p2}.xi, t)';
        max_jump = max(max_jump, max(abs(v1(:) - v2(:))));
    end
end
end

function F = extract_face_3d(u, off, p, side)
np = p + 1;
U = reshape(u(off+1 : off+np^3), np, np, np);
switch side
    case 1, F = squeeze(U(1, :, :));
    case 2, F = squeeze(U(np, :, :));
    case 3, F = squeeze(U(:, 1, :));
    case 4, F = squeeze(U(:, np, :));
    case 5, F = squeeze(U(:, :, 1));
    case 6, F = squeeze(U(:, :, np));
end
end
