% --------------------------------------------------------------------------
% Debug Acceleration at Collocation Points
%   This script shows the accelerations at the collocation points from the
%   OCP problem and the ones saved in the PredSim results structure.
%
% Original author: Menthy Denayer
% Original date: 14/December/2026
% --------------------------------------------------------------------------

clear all
clc
close all

%% Choose Results File
[fileName, fileDir] = uigetfile(".mat", "Choose results file");

%% Read Results
load(fullfile(fileDir, fileName))

%% Load PredSim Limits
[filepath,~,~] = fileparts(mfilename('fullpath'));
[pathOrthoDebug,~,~] = fileparts(filepath);
[pathDebug,~,~] = fileparts(pathOrthoDebug);
[pathTests,~,~] = fileparts(pathDebug);
[pathRepo,~,~] = fileparts(pathTests);
dataFile = fullfile(pathRepo, 'PredSim\OCP\Default_Coordinate_Bounds.csv');
limits_data = importdata(dataFile);

kinHeaders = string(limits_data.textdata(2:end,1));
accLimits = limits_data.data(:,5:6);

%% Define Plot Variables
fig_height = 8.89;  % cm
fig_width = 8.89;   % cm
lineWidth = 1.5;
colors = [ [0, 83, 255]/255; [255, 143, 0]/255; [0, 149, 15]/255];

%% Define Variables
% Time vector
t_coll = R.time.coll(2:end);
t_coll(4:4:end) = [];

% Shifted accelerations from results structure
Qddots_mesh = circshift(R.kinematics.Qddots_rad, R.ground_reaction.idx_GC(end));

%% Reconstruct Collocation Points
Qddots_coll = reconstructCollocationPoints(w_opt, R, model_info, setup);

%% Create Figure
fig = figure;
set(gcf,"Units","centimeters")                                              % cm units for position
set(gcf,"Position",[0 0 fig_width*3 fig_height*2])                            % IEEE 1-column: 8.89cm

t = tiledlayout(4,3,"TileSpacing","tight");
t.InnerPosition = [0.04 0.05 0.94 0.86];

for i = 1:model_info.ExtFunIO.jointi.nq.all
    isLimit = contains(kinHeaders, R.colheaders.coordinates(i));
    limits_Qddots = accLimits(isLimit,:);

    nexttile
    hold on
    plot([0 100], [0 0], "black", "LineWidth", 0.5)
    plot(R.time.mesh_GC(1:end-1)/R.time.mesh_GC(end)*100, Qddots_mesh(:,i), "Color", 0.8 * [1 1 1], "LineWidth", lineWidth)
    plot(t_coll/R.time.coll(end)*50, Qddots_coll.rad(:,i), "Color", "red", "LineWidth", 0.5)
    
    if(i > 9)
        xlabel("Gait Cycle [%]", "FontWeight", "bold")
    end

    if(ismember(i, [1, 4, 7, 10]))
        ylabel("Acceleration [rad/s²]", "FontWeight", "bold")
    end

    ylim([limits_Qddots(1) limits_Qddots(2)])
    title(strrep(R.colheaders.coordinates(i),"_"," "))

end
lg = legend(["", "final acceleration", "acceleration at collocation points"], "Box", "off", "Orientation", "horizontal");
lg.Layout.Tile = "north";

% figure settings
set(findall(fig,'-property','FontSize'),'FontSize',8)                       % font size
set(0,"DefaultFigureColor","w")                                             % white background
set(0,"defaulttextinterpreter","tex")                                       % tex style font
set(0,"DefaultAxesFontName","Helvetica")                                    % times new roman font
set(gca,"Units","centimeters")                                              % cm units for position
set(gca,"Position",[1 0.8 fig_width*2-1.2 fig_height/2-1.9])                % axes position (x, y, w, h)