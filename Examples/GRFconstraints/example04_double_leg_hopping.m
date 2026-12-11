% --------------------------------------------------------------------------
% example04: Hopping on Two Legs
%   Simulate hopping on two legs
%
%   **Warning**: The constraints in this example are not well-defined, i.e. the
%   solver can fall into several local minima easily. 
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
S.misc.result_filename = 'example04_GRFconstraints';
S.misc.save_folder  = fullfile(pathExDir,'ExampleResults','GRFConstraints');  

% either choose "quasi-random" or give the path to a .mot file you want to use as initial guess
S.solver.IG_selection = 'quasi-random';

% give the path to the osim model of your subject
osim_path = fullfile(pathRepo,'Subjects',S.subject.name,[S.subject.name '.osim']);

%% Add GRF Constraints
S.misc.gaitmotion_type = 'FullGaitCycle';
S.misc.forward_velocity = 1;

S.bounds.GRFConstraints{1}.side = 'r';
S.bounds.GRFConstraints{1}.gait_percent = [0,30];
S.bounds.GRFConstraints{1}.lower_bound = 1/2;
S.bounds.GRFConstraints{1}.unit = 'BW';

S.bounds.GRFConstraints{2}.side = 'l';
S.bounds.GRFConstraints{2}.gait_percent = [0,30];
S.bounds.GRFConstraints{2}.lower_bound = 1/2;
S.bounds.GRFConstraints{2}.unit = 'BW';

S.bounds.GRFConstraints{3}.side = 'r';
S.bounds.GRFConstraints{3}.gait_percent = [40,50];
S.bounds.GRFConstraints{3}.upper_bound = 1/3;
S.bounds.GRFConstraints{3}.unit = 'BM';

S.bounds.GRFConstraints{4}.side = 'l';
S.bounds.GRFConstraints{4}.gait_percent = [40,50];
S.bounds.GRFConstraints{4}.upper_bound = 1/3;
S.bounds.GRFConstraints{4}.unit = 'BM';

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
        'ReferenceResults','example04.mat');
    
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

