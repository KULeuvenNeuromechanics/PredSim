% --------------------------------------------------------------------------
% Debug Orthosis Torque at Collocation Points
%   This script shows the orthosis assistance at the mesh and collocation
%   points.
%
% Original author: Menthy Denayer
% Original date: 15/December/2026
% --------------------------------------------------------------------------

clear all
clc
close all

%% Choose Results File
[fileName, fileDir] = uigetfile(".mat", "Choose results file");

%% Read Results
load(fullfile(fileDir, fileName))

%% Define Plot Variables
fig_height = 8.89;  % cm
fig_width = 8.89;   % cm
lineWidth = 1.5;
export = false;
colors = [ [0, 83, 255]/255; [255, 143, 0]/255; [0, 149, 15]/255];

%% Create Collocation Time Vector
% collocation time vector in R has the following shape:
% [m1 c11 c12 c13 m2 c21 c22 c23 m3 c31 c32 c33 m4 ...]
% mi are the mesh points defining the beginning/end of the mesh intervals
% cij are the collocation points. There are 3 collocation points per mesh
% interval, with the last collocation point coinciding with the end of the
% mesh interval, i.e. ci3 = mi+1
t_ortho_coll = R.time.coll(2:end);                                          % exclude first point, since this is a mesh point
t_ortho_coll(4:4:end) = [];                                                 % remove "duplicates" where collocation point = mesh point

%% Define Variables
% Find coordinates for which the assistance is nonzero for at least part of
% the gait cycle
activeCoordinates = any(abs(R.orthosis.combined.T_coord) > 10^(-R.S.solver.tol_ipopt));
activeCoordinatesIdxs = find(activeCoordinates > 0);
NactiveCoordinates = length(activeCoordinatesIdxs);

% Results structure values are at the N first mesh points, and shifted such
% that the right heel strike matches the start of the gait cycle
TexoRes = [];
for i = 1:NactiveCoordinates
    TexoRes = [TexoRes circshift(R.orthosis.combined.T_coord(:,activeCoordinatesIdxs(i)), R.ground_reaction.idx_GC(end))]; 
end

Tmax = max(TexoRes,[],"all")/model_info.mass;
Tmin = min(TexoRes,[],"all")/model_info.mass;

% Find body debug torques different from zero
nonZeroTorqueBody = any(abs(R.orthosis.debug.T_body_coll)' > 10^(-R.S.solver.tol_ipopt));
nonZeroTorqueBodyIdxs = find(nonZeroTorqueBody > 0); 
NnonZeroTorqueBody = length(nonZeroTorqueBodyIdxs);

if(NnonZeroTorqueBody > 1)
    nonZeroTorqueBodyIdxs = circshift(nonZeroTorqueBodyIdxs(2:2:end),1);    % ugly solution for correct plotting
end

% Find coordinate debug torques different from zero
nonZeroTorqueCoord = any(abs(R.orthosis.debug.T_coord_coll)' > 10^(-R.S.solver.tol_ipopt));
nonZeroTorqueCoordIdxs = find(nonZeroTorqueCoord > 0); 
NnonZeroTorqueCoord = length(nonZeroTorqueCoordIdxs);

%% Create Figure
% Create figure
fig = figure;
set(gcf,"Units","centimeters")                                              % cm units for position
set(gcf,"Position",[0 0 fig_width*3 fig_height])                            % IEEE 1-column: 8.89cm

t = tiledlayout(NactiveCoordinates,1,"TileSpacing","tight");
t.InnerPosition = [0.05 0.12 0.93 0.74];

% plot torque
for j = 1:NactiveCoordinates
    nexttile
    hold on
    yline(0,"black", "LineWidth", 0.5)
    for i = 1:length(R.time.mesh)
        xline(R.time.mesh(i), "black", "LineWidth", 0.5, "Alpha", 0.1)
    end
    
    if(NnonZeroTorqueBody > 0)
        plot(t_ortho_coll, R.orthosis.debug.T_body_coll(nonZeroTorqueBodyIdxs(j),:)/model_info.mass, "color", colors(1,:), "LineWidth", lineWidth)
        plot(t_ortho_coll, R.orthosis.debug.T_body_coll(nonZeroTorqueBodyIdxs(j),:)/model_info.mass, "LineStyle", "none", "MarkerFaceColor", colors(2,:), "MarkerSize", 3, "Marker", "o", "Color", colors(2,:))
    end

    if(NnonZeroTorqueCoord > 0)
        plot(t_ortho_coll, R.orthosis.debug.T_coord_coll(nonZeroTorqueCoordIdxs(j),:)/model_info.mass, "color", colors(1,:), "LineWidth", lineWidth)
        plot(t_ortho_coll, R.orthosis.debug.T_coord_coll(nonZeroTorqueCoordIdxs(j),:)/model_info.mass, "LineStyle", "none", "MarkerFaceColor", colors(2,:), "MarkerSize", 3, "Marker", "o", "Color", colors(2,:))
    end

    plot(R.time.mesh_GC(1:end-1), TexoRes(:,j)/model_info.mass, "LineStyle", "none", "MarkerFaceColor", "none", "MarkerSize", 3, "Marker", "o", "Color", colors(3,:), "LineWidth", 1)
    
    xline(R.time.mesh_GC(R.ground_reaction.idx_GC(1)), "black", "LineWidth", 0.5)

    if(j == 1)
        text(R.time.mesh_GC(R.ground_reaction.idx_GC(1)), Tmax+0.2, "Heel Strike", "HorizontalAlignment", "center", "FontSize", 8)
    end

    xlim([0 R.time.mesh(end)])
    ylim([Tmin-0.1 Tmax+0.1])
    ylabel("Torque [Nm/kg]", "FontWeight", "bold")
    
    title(strrep(R.colheaders.coordinates(activeCoordinatesIdxs(j)),"_"," "))
end

xlabel("Gait Cycle [%]", "FontWeight", "bold")
lg = legend(["mesh intervals", repmat("",1,R.S.solver.N_meshes+1), "debug torque", "collocation points", "mesh points"], "Location", "northoutside", "Box","off", "Orientation", "horizontal");
lg.Layout.Tile = "north";

% figure settings
set(findall(fig,'-property','FontSize'),'FontSize',8)                       % font size
set(0,"DefaultFigureColor","w")                                             % white background
set(0,"defaulttextinterpreter","tex")                                       % tex style font
set(0,"DefaultAxesFontName","Helvetica")                                    % times new roman font
set(gca,"Units","centimeters")                                              % cm units for position
set(gca,"Position",[1 0.8 fig_width*2-1.2 fig_height/2-1.9])                % axes position (x, y, w, h)