%SETUP_PATHS Add core solver, experiment drivers, and figure scripts to the MATLAB path.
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
repo_root = fileparts(mfilename('fullpath'));
addpath(fullfile(repo_root, 'core'));
addpath(fullfile(repo_root, 'core', 'tests'));
addpath(fullfile(repo_root, 'experiments'));
addpath(fullfile(repo_root, 'figures'));
addpath(fullfile(repo_root, 'figures', 'plot_helpers'));
