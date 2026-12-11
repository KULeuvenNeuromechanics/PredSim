% --------------------------------------------------------------------------
% example01: Fixed Initial Contact
%   Simulate normal walking with initial contact fixed at t = 0 using the
%   ground reaction force constraint.
%
% Original author: Lars D'Hondt & Menthy Denayer
% Original date: 07/December/2024
% --------------------------------------------------------------------------

clear
close all
clc

[pathGRFconDir,~,~] = fileparts(mfilename('fullpath'));
[pathExDir,~,~] = fileparts(pathGRFconDir);
[pathRepo,~,~] = fileparts(pathExDir);
[pathRepoFolder,~,~] = fileparts(pathRepo);

addpath(fullfile(pathRepo,'DefaultSettings'))
addpath(pathRepo)

%% Initialize S
[S] = initializeSettings('gait1018');

%% Settings
% name of the subject
S.subject.name = 'gait1018';

% path to folder where you want to store the results of the OCP
S.misc.result_filename = 'example01_GRFconstraints';
S.misc.save_folder  = fullfile(pathExDir,'ExampleResults','GRFConstraints');  

% either choose "quasi-random" or give the path to a .mot file you want to use as initial guess
S.solver.IG_selection = fullfile(S.misc.main_path,'OCP','IK_Guess_Full_GC.mot');
S.solver.IG_selection_gaitCyclePercent = 100;

% give the path to the osim model of your subject
osim_path = fullfile(pathRepo,'Subjects',S.subject.name,[S.subject.name '.osim']);

%% Add GRF Constraints
% Right leg
S.bounds.GRFConstraints{1}.side = 'r';
S.bounds.GRFConstraints{1}.gait_percent = [0, 20];
S.bounds.GRFConstraints{1}.lower_bound = 0.35;
S.bounds.GRFConstraints{1}.unit = 'BM';

% Left leg
S.bounds.GRFConstraints{2}.side = 'l';
S.bounds.GRFConstraints{2}.gait_percent = [80, 100];
S.bounds.GRFConstraints{2}.upper_bound = 0.35;
S.bounds.GRFConstraints{2}.unit = 'BM';

%% Run predictive simulations
[savename] = runPredSim(S, osim_path);

%% Plot constraints
% Plot to visualize the GRF constraints
load(fullfile(S.misc.save_folder, savename))
plotConstraint(R, model_info)

%% Plot results
% see .\PlotFigures\run_this_file_to_plot_figures.m for more

if (~S.solver.run_as_batch_job)

    % set path to reference result
    result_paths{1} = fullfile(pathRepo,'Examples','GRFconstraints',...
        'ReferenceResults','example01.mat');
    
    % set path to saved result
    result_paths{2} = fullfile(S.misc.save_folder,[savename '.mat']);
    
    % Cell array with legend name for each result
    legend_names = {'Reference result', 'Your first simulation'};
    
    % add path to subfolder with plotting functions
    addpath(fullfile(pathRepo,'PlotFigures'))
    
    figure_settings(1).name = 'all_angles';
    figure_settings(1).dofs = {'all_coords'};
    figure_settings(1).variables = {'Qs'};
    figure_settings(1).savepath = [];
    figure_settings(1).filetype = {};
    
    % call plotting function
    plot_figures(result_paths, legend_names, figure_settings);

end

