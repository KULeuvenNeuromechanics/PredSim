function [upper_bounds,lower_bounds,FullGaitBounds] = getGRFBounds(S, model_info, tau_root)
% --------------------------------------------------------------------------
% getGRFBounds 
%   This functions returns the GRF bounds (in BW) at the collocation 
%   points, starting from the first mesh point and ending at the before-
%   last collocation point
% 
% INPUT:
%   - S -
%   * setting structure S
%   
%   - model_info -
%   * model information structure
%
%   - tau_root -
%   * collocation scheme roots
% 
% OUTPUT:
%   - upper_bounds -
%   * upper bounds structure for left/right side
%
%   - lower_bounds -
%   * lower bounds structure for left/right side
%
%   - FullGaitBounds -
%   * bounds over one full gait cycle
% 
% Original author: Menthy Denayer
% Original date: 04/December/2026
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
N = S.solver.N_meshes;
d = S.solver.N_coll;

%% Define Window Percent
% define percent of simulated window
tau_c = tau_root(2:end);                                                    % timing of collocation points
pct_window = ((0:N-1) + tau_c(:))/N; pct_window = pct_window(:);            % percent of the simulated window (first collocation point to last one, 0.00...% --> 100%)
pct_window = [0; pct_window(1:end-1)]*100;                                  % 0 --> 99.99%, first point now matches first mesh point

%% Initialize Bounds
upper_bounds.r = Inf(N*d, 1);
lower_bounds.r = -Inf(N*d, 1);

upper_bounds.l = Inf(N*d, 1);
lower_bounds.l = -Inf(N*d, 1);

%% Loop Over Constraints
for c = 1:numel(S.bounds.GRFConstraints)
    c
    con = S.bounds.GRFConstraints{c};
    conActive = find((pct_window >= con.gait_percent(1)) & (pct_window <= con.gait_percent(2)));

    % Change scale
    if(isfield(con, "unit"))
        if strcmp(con.unit,'BW')
            scale = 1; 
        elseif(strcmp(con.unit,'BM'))
            scale = 1/9.81;
        else
            scale = 1/(model_info.mass*9.81);
            warning(['Unit: ' con.unit ' is not defined, applying default: Newton. Options are: BM (body mass) or BW (body weight).'])
        end
    else
        scale = 1/(model_info.mass*9.81);
    end

    % Choose side
    for s = 1:numel(con.side)
        % Apply lower bound constraints
        % Take the most constraining option (max)
        if isfield(con, "lower_bound")
            lower_bounds.(con.side(s))(conActive) = max(lower_bounds.(con.side(s))(conActive), con.lower_bound * scale);
        end

        % Apply upper bound constraints
        % Take the most constraining option (min)
        if isfield(con, "upper_bound")
            upper_bounds.(con.side(s))(conActive) = min(upper_bounds.(con.side(s))(conActive), con.upper_bound * scale);
        end
    end
end

%% Reconstruct Full Gait Cycle
if(strcmp(S.misc.gaitmotion_type,'HalfGaitCycle'))
    FullGaitBounds{1}.upper = [upper_bounds.r; upper_bounds.l];
    FullGaitBounds{1}.lower = [lower_bounds.r; lower_bounds.l];
    FullGaitBounds{1}.time = [pct_window; pct_window + 100; pct_window(1) + 200];
else
    FullGaitBounds{1}.upper = upper_bounds.r;
    FullGaitBounds{1}.lower = lower_bounds.r;
    FullGaitBounds{1}.time = [pct_window; pct_window(1) + 100];

    FullGaitBounds{2}.upper = upper_bounds.l;
    FullGaitBounds{2}.lower = lower_bounds.l;
    FullGaitBounds{2}.time = [pct_window; pct_window(1) + 100];
end

end