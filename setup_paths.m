%SETUP_PATHS Add core solver, experiment drivers, and figure scripts to the MATLAB path.
repo_root = fileparts(mfilename('fullpath'));
addpath(fullfile(repo_root, 'core'));
addpath(fullfile(repo_root, 'core', 'tests'));
addpath(fullfile(repo_root, 'experiments'));
addpath(fullfile(repo_root, 'figures'));
addpath(fullfile(repo_root, 'figures', 'plot_helpers'));
