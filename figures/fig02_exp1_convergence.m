function fig02_exp1_convergence(mat_path, out_dir)
%FIG02_EXP1_CONVERGENCE Generate Figure 2 (Example 1 temporal and spatial h/p convergence).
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
    mat_path = fullfile(repo_root, 'results', 'exp1_accuracy_2d.mat');
end
if nargin < 2 || isempty(out_dir)
    out_dir = fullfile(repo_root, 'figures', 'output');
end
plot_exp1_figures(mat_path, out_dir);
end
