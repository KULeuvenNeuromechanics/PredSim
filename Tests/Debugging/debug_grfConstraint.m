%--------------------------------------------------------------------------
% Script to test the ground reaction forces constraint
% Note: The reference result contains the stored GRFs at the collocation
% points for easy debugging, but these are not typically stored inside the 
% PredSim results structure.
%
% Author: Menthy Denayer
% Date: 18/November/2026
%
%--------------------------------------------------------------------------

clear all
clc
close all

%% Add repository to workspace
[pathHere,~,~] = fileparts(mfilename('fullpath'));
[pathTests,~,~] = fileparts(pathHere);
[pathRepo,~,~] = fileparts(pathTests);
addpath([pathRepo '/VariousFunctions'])

%% Load Reference Result
load(fullfile(pathRepo,'Examples','GRFconstraints','ReferenceResults','example01.mat'));

%% Define Variables
S = R.S;                                                                    % settings structure
N = R.S.solver.N_meshes;                                                    % number of meshes
tau_root = [0, (4-sqrt(6))/10, (4+sqrt(6))/10, 1];                          % radau collocation points

tau_c = tau_root(2:end);
pct_window = ((0:N-1) + tau_c(:))/N; pct_window = pct_window(:);            % simulated window percent
pct_window = [0; pct_window(1:end-1)];

% GRFs at the collocation points 
GRFcoll_right = R.ground_reaction.rawGRF(1:2:end); 
GRFcoll_left = R.ground_reaction.rawGRF(2:2:end); 

% Shift to make sure first data point matches first mesh point of the 
% results. Otherwise, the final collocation point (t = 100%), which matches
% the first mesh point, receives the bound for the end of the gait cycle, 
% while it should receive the bound for t = 0 %.
GRFcoll_right_shift = [GRFcoll_left(end), GRFcoll_right(1:end-1)];          
GRFcoll_left_shift = [GRFcoll_right(end), GRFcoll_left(1:end-1)];

%% Get GRF Bounds
tau_root = [0, (4-sqrt(6))/10, (4+sqrt(6))/10, 1];                          % radau collocation points
[upper_bounds, lower_bounds, FGbounds] = getGRFBounds(S, model_info, tau_root);
 
%% Check Constraints
fig = figure;
set(gcf,"Units","centimeters")                                              % cm units for position
set(gcf,"Position",[0 0 8.89*3 8.89])                                       % IEEE 1-column: 8.89cm

t = tiledlayout(1,2,"TileSpacing","compact");
t.InnerPosition = [0.04 0.08 0.95 0.75];

for s = 'rl'
    UB = upper_bounds.(s)';
    LB = lower_bounds.(s)';

    UB_active = find(isfinite(UB));
    LB_active = find(isfinite(LB));

    % Choose side
    if(strcmp(s, 'l'))
        GRFcoll = GRFcoll_left_shift;
    elseif(strcmp(s,'r'))
        GRFcoll = GRFcoll_right_shift;
    end

    GRFcoll_con_upper = GRFcoll(UB_active);
    GRFcoll_con_lower = GRFcoll(LB_active);

    % Check lower bound constraints
    if(~isempty(GRFcoll_con_lower))
        assert(all(GRFcoll_con_lower/(model_info.mass*9.81) > LB(LB_active) - 10^(-R.S.solver.constr_viol_tol_ipopt)))
    end

     % Check upper bound constraints
    if(~isempty(GRFcoll_con_upper))
        assert(all(GRFcoll_con_upper/(model_info.mass*9.81) < UB(UB_active) + 10^(-R.S.solver.constr_viol_tol_ipopt)))
    end

    % Create tiled figure
    nexttile
    hold on
    plotConstraint(LB, UB, pct_window', 1.5 * R.misc.body_weight, model_info)
    plot(pct_window, GRFcoll, "black", "LineWidth", 1.5)
    plot(pct_window(UB_active), GRFcoll_con_upper, "blue", "LineWidth", 1.5)
    plot(pct_window(LB_active), GRFcoll_con_lower, "blue", "LineWidth", 1.5)
    plot(R.time.mesh_GC(1:N)/R.time.mesh_GC(N+1), R.ground_reaction.(['GRF_' s])(1:N,2), "Marker", "o", "MarkerFaceColor", "m", "LineStyle", "none", "MarkerSize", 3)
    xlim([0 1])
    ylim([-0.1 1.5 * R.misc.body_weight])
    xlabel("Simulated Window [%]", "FontWeight", "bold")
    ylabel("Force [N]", "FontWeight", "bold")
    title(['Vertical Force ' s])
    hold off
end

lg = legend(["Bounds","Raw Force", "Active Constraint", "Mesh Points"], "Orientation", "horizontal", "Box", "off");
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
