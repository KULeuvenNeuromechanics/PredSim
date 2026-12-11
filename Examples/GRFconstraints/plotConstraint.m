function plotConstraint(R, model_info)
% --------------------------------------------------------------------------
% plotConstraint 
%   This functions plots and checks the constraints for a succesfull run.
% 
% INPUT:
%   - R -
%   * results structure S
%   
%   - model_info -
%   * model information structure
% 
% Original author: Menthy Denayer
% Original date: 07/December/2026
%
% --------------------------------------------------------------------------
% This file is part of PredSim.
% 
% PredSim: A Framework for Rapid Predictive Simulations of Locomotion
% Copyright (c) 2026 KU Leuven
% 
% PredSim is free software: you can redistribute it and/or modify it under 
% the terms of the GNU Affero General Public License as published by the 
% Free Software Foundation, either version 3 of the License, or (at your 
% option) any later version.
% 
% PredSim is distributed in the hope that it will be useful, but WITHOUT 
% ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or 
% FITNESS FOR A PARTICULAR PURPOSE.  See the GNU Affero General Public 
% License for more details.
% 
% You should have received a copy of the GNU Affero General Public License 
% along with PredSim. If not, see <https://www.gnu.org/licenses/>.
% --------------------------------------------------------------------------

%% Define Variables
S = R.S;                                                                    % settings structure
N = R.S.solver.N_meshes;                                                    % number of meshes                                                                      % number of collocation poin
pct_window = (0:N-1)/N;                                                     % simulated window

% GRFs at the mesh points 
GRFmesh_right = R.ground_reaction.GRF_r(1:N,2); 
GRFmesh_left = R.ground_reaction.GRF_l(1:N,2);  

% Shift to undo the index shifting to align the right heel strike with 
% t = 0, since the constraints are applied on the GRFs at the collocation
% points before shifting
GRFmesh_right_shift = circshift(GRFmesh_right, R.ground_reaction.idx_GC(end));          
GRFmesh_left_shift = circshift(GRFmesh_left, R.ground_reaction.idx_GC(end));  

% Ylimit for graphs
maxGRFLR = max(max(GRFmesh_left, GRFmesh_right)) * 1.1;

%% Get GRF Bounds
tau_root = [0, (4-sqrt(6))/10, (4+sqrt(6))/10, 1];                          % radau collocation points
[upper_bounds, lower_bounds, ~] = getGRFBounds(S, model_info, tau_root);

%% Plot & Check Constraints
fig = figure;
set(gcf,"Units","centimeters")                                              % cm units for position
set(gcf,"Position",[0 0 8.89*3 8.89])                                       % IEEE 1-column: 8.89cm

t = tiledlayout(1,2,"TileSpacing","compact");
t.InnerPosition = [0.04 0.08 0.95 0.75];

for s = 'rl'
    UB = upper_bounds.(s)(3:3:end);
    LB = lower_bounds.(s)(3:3:end);

    UB_active = find(isfinite(UB));
    LB_active = find(isfinite(LB));

    % Choose side
    if(strcmp(s, 'l'))
        GRFmesh = GRFmesh_left_shift;
    elseif(strcmp(s,'r'))
        GRFmesh = GRFmesh_right_shift;
    end

    GRFmesh_con_upper = GRFmesh(UB_active);
    GRFmesh_con_lower = GRFmesh(LB_active);

    % Check lower bound constraints
    if(~isempty(GRFmesh_con_lower))
        assert(all(GRFmesh_con_lower/(model_info.mass*9.81) > LB(LB_active) - 10^(-R.S.solver.constr_viol_tol_ipopt)), 'Lower bound constraint violated!')
    end

    % Check upper bound constraints
    if(~isempty(GRFmesh_con_upper))
        assert(all(GRFmesh_con_upper/(model_info.mass*9.81) < UB(UB_active) + 10^(-R.S.solver.constr_viol_tol_ipopt)), 'Upper bound constraint violated!')
    end

    % Create tiled figure
    nexttile
    hold on
    plotConstraint(LB', UB', pct_window, maxGRFLR, model_info)
    plot(pct_window, GRFmesh, "black", "LineWidth", 1.5)
    plot(pct_window(UB_active), GRFmesh_con_upper, "blue", "LineWidth", 1.5)
    plot(pct_window(LB_active), GRFmesh_con_lower, "blue", "LineWidth", 1.5)
    plot(R.time.mesh_GC(1:N)/R.time.mesh_GC(N+1), circshift(R.ground_reaction.(['GRF_' s])(1:N,2),R.ground_reaction.idx_GC(end)), "Marker", "o", "MarkerFaceColor", "m", "LineStyle", "none", "MarkerSize", 3)
    xlim([0 1])
    ylim([-0.1 maxGRFLR])
    xlabel("Simulated Window [%]", "FontWeight", "bold")
    ylabel("Force [N]", "FontWeight", "bold")
    title(['Vertical Force ' s])
end

% Dummy legend handles
hbounds = fill(NaN, NaN, "red", "FaceAlpha", 0.3, "LineStyle", "none");
hrawForce = plot(NaN, NaN, "black", "LineWidth", 1.5);
hactiveCon = plot(NaN, NaN, "blue", "LineWidth", 1.5);
hmeshPoints = scatter(NaN, NaN, 20, "magenta", "filled" , "Marker", "o");

lg = legend([hbounds hrawForce, hactiveCon, hmeshPoints], ["Bounds","Raw Force", "Active Constraint", "Mesh Points"], "Orientation", "horizontal", "Box", "off");
lg.Layout.Tile = "north";


% figure settings
set(findall(fig,'-property','FontSize'),'FontSize',8)                       % font size
set(0,"DefaultFigureColor","w")                                             % white background
set(0,"defaulttextinterpreter","tex")                                       % tex style font
set(0,"DefaultAxesFontName","Helvetica")                                    % times new roman font
set(gca,"Units","centimeters")                                              % cm units for position

%% Helper Functions
% Function to plot the constrained area
function plotConstraint(lower_bound, upper_bound, gait_percent, ylim, model_info)

    if(~isempty(lower_bound))
        isFinite = isfinite(lower_bound);

        yvals = [lower_bound(isFinite) repmat(0,size(lower_bound(isFinite)))] * model_info.mass * 9.81;
        fill([gait_percent(isFinite) fliplr(gait_percent(isFinite))], yvals, "red", "FaceAlpha", 0.3, "LineStyle", "none")
    end

    if(~isempty(upper_bound))
        isFinite = isfinite(upper_bound);

        yvals = [upper_bound(isFinite) repmat(ylim,size(upper_bound(isFinite)))] * model_info.mass * 9.81; 
        fill([gait_percent(isFinite) fliplr(gait_percent(isFinite))], yvals, "red", "FaceAlpha", 0.3, "LineStyle", "none")
    end

end

end
