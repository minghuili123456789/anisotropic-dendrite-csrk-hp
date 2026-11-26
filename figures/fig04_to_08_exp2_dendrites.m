function fig04_to_08_exp2_dendrites(data_dir, out_dir)
%FIG04_TO_08_EXP2_DENDRITES Generate Figures 4-8 (Example 2 symmetric 2D m=4 and m=6 dendrites).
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
if nargin < 1 || isempty(data_dir)
    data_dir = fullfile(repo_root, 'results', 'exp2_dendrites');
end
if nargin < 2 || isempty(out_dir)
    out_dir = fullfile(repo_root, 'figures', 'output');
end

f_m4 = fullfile(data_dir, 'exp2_m4_K10_result.mat');
if exist(f_m4, 'file')
    plot_exp2_figures(f_m4, 'fig_exp2_m4', 'Fourfold Dendrite ($m=4, \sigma=0.10, K=1.0$)', out_dir);
end

if exist(fullfile(data_dir, 'exp2_m4_K08_result.mat'), 'file') && ...
   exist(f_m4, 'file') && ...
   exist(fullfile(data_dir, 'exp2_m4_K12_result.mat'), 'file')
    plot_exp2_m4_K_compare(out_dir, data_dir);
end

f_m6 = fullfile(data_dir, 'exp2_m6_K09_result.mat');
if exist(f_m6, 'file')
    plot_exp2_figures(f_m6, 'fig_exp2_m6', 'Sixfold Dendrite ($m=6, \sigma=0.04, K=0.90$)', out_dir);
end
end
