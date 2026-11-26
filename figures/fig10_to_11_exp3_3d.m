function fig10_to_11_exp3_3d(mat_path, out_dir)
%FIG10_TO_11_EXP3_3D Generate Figures 10-11 (Example 3 3D cubic dendrite isosurfaces & octree diagnostics).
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
run(fullfile(repo_root, 'setup_paths.m'));
if nargin < 1 || isempty(mat_path)
    mat_path = fullfile(repo_root, 'results', 'exp3_dendrite_3d', 'exp3_cubic3d_K09_result.mat');
end
if nargin < 2 || isempty(out_dir)
    out_dir = fullfile(repo_root, 'figures', 'output');
end
plot_exp3_figures(mat_path, out_dir);
end
