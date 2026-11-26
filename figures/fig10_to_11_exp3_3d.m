function fig10_to_11_exp3_3d(mat_path, out_dir)
%FIG10_TO_11_EXP3_3D Generate Figures 10-11 (Example 3 3D cubic dendrite isosurfaces & octree diagnostics).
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
