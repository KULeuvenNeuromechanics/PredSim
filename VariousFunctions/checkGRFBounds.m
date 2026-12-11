function checkGRFBounds(S, model_info)
% --------------------------------------------------------------------------
% checkGRFBounds 
%   This functions checks the feasibility of the ground reaction force
%   bounds.
% 
% INPUT:
%   - S -
%   * setting structure S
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

%% Add OCP Path
[pathHere,~,~] = fileparts(mfilename('fullpath'));
[pathRepo,~,~] = fileparts(pathHere);
addpath(fullfile(pathRepo,'OCP'))

%% Define Variables
% Collocation Scheme (copied from OCP_formulation.m)
% We use a pseudospectral direct collocation method, i.e. we use Lagrange
% polynomials to approximate the state derivatives at the collocation
% points in each mesh interval. We use d=3 collocation points per mesh
% interval and Radau collocation points.
method = 'radau'; % collocation method
[tau_root,~,~,~] = CollocationScheme(S.solver.N_coll,method);

%% Check Fields
% Loop Over Constraints
for c = 1:numel(S.bounds.GRFConstraints)
    con = S.bounds.GRFConstraints{c};

    % Check gait percent
    assert(con.gait_percent(1) < con.gait_percent(2), 'Gait percent should be strictly increasing!');

    % Check scale unit
    scaleFields = {'BW', 'BM'};
    if(isfield(con, "unit"))
        if(~contains(con.unit,scaleFields))
            warning(['Unit: ''' con.unit ''' is not defined, applying default: Newton. Options are: ''BM'' (body mass) or ''BW'' (body weight).'])
        end
    end

    % Check side field
    sideFields = {'r', 'l'};
    for s = 1:numel(con.side)
        assert(contains(con.side(s),sideFields), [con.side ' is not a valid side field! Use ''r'' or ''l'' '])
    end
end

%% Get GRF Bounds
[upper_bounds,lower_bounds,FGbounds] = getGRFBounds(S, model_info, tau_root);

%% Assert GRF Bounds Feasibility
assert(all(upper_bounds.r >= lower_bounds.r) && all(upper_bounds.l >= lower_bounds.l), 'Found lower bounds larger than upper bounds for same interval. Check bounds!')

%% Check GRF Rate
% The ground reaction force needs time to increase. This check gives a
% warning when the user asks for a large increase in a very short time,
% which might make the OCP problem infeasible. 

% This max rate corresponds to about 250 N, in 0.01 s, for M = 62 kg 
max_rate = 50; % BW                                                            

% Loop over full gait bounds
for i = 1:numel(FGbounds)
    bounds = FGbounds{i};

    % time increment assuming the final time lands somewhere in the middle
    % of the lower & upper bounds
    dt = diff(bounds.time/100) * (S.bounds.t_final.upper + S.bounds.t_final.lower);   

    % changes in bounds for rising and falling edges
    risingChange = max(0, bounds.lower - circshift(bounds.upper,1));
    fallingChange = max(0, circshift(bounds.lower,1) - bounds.upper);

    % max change in bounds for both the falling and rising edges, at each
    % time point
    maxChange = max(risingChange, fallingChange);
    rate = maxChange ./ dt / (model_info.mass * 9.81);                      % bounds rate in BW

    if(any(rate > max_rate))
        warning('GRF Constraints change with more than %2.f BW/s at point %d. Limit is %.2f.', max(rate), find(rate == max(rate)), max_rate)
    end

end

end