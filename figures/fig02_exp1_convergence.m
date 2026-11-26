function fig02_exp1_convergence(mat_path, out_dir)
%FIG02_EXP1_CONVERGENCE Generate Figure 2 (Example 1 temporal and spatial h/p convergence).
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
