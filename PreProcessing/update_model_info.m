function [model_info] = update_model_info(S,osim_path,model_info)
% --------------------------------------------------------------------------
% update_model_info
%   Create additional fields with indices combination in model_info, based 
%   on existing fields. All sets of indices needed outside PreProcessing 
%   should be added here to guarantee consistency.
% 
% INPUT:
%   - S -
%   * setting structure S
%
%   - model_info -
%   * structure with all the model information based on the OpenSim model
% 
% OUTPUT:
%   - model_info -
%   * structure with all the model information based on the OpenSim model
% 
% Original author: Dhruv Gupta and Lars D'Hondt
% Original date: 17/March/2022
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


%% Add crossed coordinates to muscle_info
% This is purely for user convenience, functions use muscle_spanning_joint_info

NMuscle = model_info.muscle_info.NMuscle;
for i=1:NMuscle
    idx_coords_i = find(model_info.muscle_info.muscle_spanning_joint_info(i,:)==1);
    names_coords_i = model_info.ExtFunIO.coord_names.all(idx_coords_i);
    tmpst = [num2str(length(names_coords_i)) ': '];
    for j=1:length(names_coords_i)-1
        tmpst = [tmpst names_coords_i{j} ', '];
    end
    tmpst = [tmpst names_coords_i{end}];
    model_info.muscle_info.parameters(i).coords_crossed_by_muscle = tmpst;
end


%% Coordinate index subsets
Ncoords = length(model_info.ExtFunIO.coord_names.all);

model_info.ExtFunIO.jointi.armsi = sort([model_info.ExtFunIO.jointi.arm_l model_info.ExtFunIO.jointi.arm_r]);
model_info.ExtFunIO.jointi.noarmsi = setdiff(1:Ncoords,model_info.ExtFunIO.jointi.armsi);

model_info = addCoordNames(model_info,'muscleActuated');

%% Number of degrees of freedom for later use
model_info.ExtFunIO.jointi.nq.all          = Ncoords; % all
model_info.ExtFunIO.jointi.nq.arms         = length(model_info.ExtFunIO.jointi.armsi);
model_info.ExtFunIO.jointi.nq.noArms       = length(model_info.ExtFunIO.jointi.noarmsi);
model_info.ExtFunIO.jointi.nq.musAct       = length(model_info.ExtFunIO.jointi.muscleActuated);
model_info.ExtFunIO.jointi.nq.torqAct      = length(model_info.ExtFunIO.jointi.torqueActuated);
model_info.ExtFunIO.jointi.nq.rot          = length(model_info.ExtFunIO.jointi.rotations);
model_info.ExtFunIO.jointi.nq.trnsl        = length(model_info.ExtFunIO.jointi.translations);

%% Model symmetry 
% for half gait cycle simulations
ActOpp = find(ismember(model_info.ExtFunIO.jointi.torqueActuated, model_info.ExtFunIO.symQs.QsOpp(:)) );
ActInvA = setdiff(1:model_info.ExtFunIO.jointi.nq.torqAct,ActOpp);
ActInvB = zeros(size(ActInvA));

for i=1:length(ActInvB)
    idx_i = find(model_info.ExtFunIO.symQs.QsInvA==model_info.ExtFunIO.jointi.torqueActuated(ActInvA(i)));
    ActInvB(i) = find(model_info.ExtFunIO.jointi.torqueActuated==model_info.ExtFunIO.symQs.QsInvB(idx_i));
end
model_info.ExtFunIO.symQs.ActInvA = ActInvA;
model_info.ExtFunIO.symQs.ActInvB = ActInvB;
model_info.ExtFunIO.symQs.ActOpp = ActOpp;

% for full gait cycle simulations
model_info.ExtFunIO.symQs.QsFullGC = setdiff(1:Ncoords,model_info.ExtFunIO.jointi.base_forward);

%% Pelvis height used for initial guess
model_info = get_IG_pelvis_y(S,osim_path,model_info);

%% Orthosis Symmetry (added by Menthy)
% for half gait cycle sumulations
model_info.ExtFunIO.symBody = getBodySymmetry(S, osim_path, model_info);





