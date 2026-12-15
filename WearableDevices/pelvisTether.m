function [exo] = pelvisTether(init, settings_orthosis)
% --------------------------------------------------------------------------
% pelvisTether
%   Pelvis tether to test the effect of body forces.
%
% INPUT:
%   - init -
%   * struct with information used to initialise the Orthosis object.
% 
%   - settings_orthosis -
%   * struct with information about this orthosis, containing the fields:
%       - function_name = pelvisTether  i.e. name of this function   
%       - isFullGaitCycle               assistance profile for full stride when true, half stride when false. Default is false.
%       - peak_force:                   peak torque in Nm
%       - phase_offset:                 timing of peak as % of stride
%   Values are set via S.orthosis.settings{i} in main.m, with i the index
%   of the orthosis.
%
%
% OUTPUT:
%   - exo -
%   * an object of the class Orthosis
% 
% Original author: Menthy Denayer
% Original date: 30/November/2024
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

%% Create Orthosis object
exo = Orthosis('exo',init,true);                                            % true since time-varying profile

%% Define Mesh Control
if isfield(settings_orthosis,'isFullGaitCycle')
    isFullGaitCycle = settings_orthosis.isFullGaitCycle;
else
    isFullGaitCycle = false;
end

% number of control intervals for simulation
N_control = exo.getNmesh(); 
% number of control intervals for full stride
if isFullGaitCycle
    N_stride = N_control; 
    Tsin = N_control/2;
else
    N_stride = N_control*2;
    Tsin = N_control;
end

% mesh points for control
mesh_control = (1:N_control);

%% Define Force Profile
F_tether = zeros(3, N_control);
F_tether(1,:) = settings_orthosis.peak_force * sin( (2*pi) * (mesh_control-1) / Tsin + settings_orthosis.phase_offset);

%% Apply Tether Force on Pelvis
exo.addBodyForce(F_tether, 'F_tether', 'pelvis', [0,0,0], 'ground')

%% plot figure if wanted
if isfield(settings_orthosis,'plotAssistanceProfile')
    if isa(settings_orthosis.plotAssistanceProfile,'matlab.ui.Figure')
        figure(settings_orthosis.plotAssistanceProfile)
        plotAssistanceProfile = true;
    elseif settings_orthosis.plotAssistanceProfile
        figure();
        plotAssistanceProfile = true;
    else
        plotAssistanceProfile = false;
    end

    if plotAssistanceProfile
        if strcmp(side,'l')
            legName = 'left';
        else
            legName = 'right';
        end
        hold on
        plot((1:N_control)/N_stride*100,F_tether(3,:),'DisplayName',legName)
        xlabel('Stride [%]')
        ylabel('Assistance [N]')
        title('pelvis tether')
        legend('Location','best')

    end

end

end
