function symBody = getBodySymmetry(S,osim_path,model_info)
% --------------------------------------------------------------------------
% getBodySymmetry
%   This function returns an array of indices and sings to map the left 
%   and right bodies on which moments are applied, allowing moments to be 
%   mapped between the left and right body frames for orthoses.
%
% INPUT:
%   - S -
%   * setting structure S
%
%   - osim_path -
%   * path to the OpenSim model file (.osim)
% 
%   - model_info -
%   * structure with all the model information based on the OpenSim model
%
% OUTPUT:
%   - symBody -
%   * structure with the mirrored orthosis bodies and sign corrections
%       
% 
% Original author: Menthy Denayer
% Original date: 30/November/2026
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

%% Import OpenSim Libraries
import org.opensim.modeling.*

%% Load OpenSim Model
model = Model(osim_path);
state = model.initSystem();

% Get state variables vector
state_vars = model.getStateVariableValues(state);

% Set all states to 0
state_vars.setToZero();

% Set model states
model.setStateVariableValues(state,state_vars);
model.realizePosition(state);

%% Define Variables
if(isfield(model_info.ExtFunIO.input,"Moments"))
    ExtFunMomentNames = string(fieldnames(model_info.ExtFunIO.input.Moments));
    OpenSimADMomentNames = string({S.OpenSimADOptions.input3DBodyMoments.name});
    OpenSimADMomentBodies = string({S.OpenSimADOptions.input3DBodyMoments.body});
    nMoments = length(ExtFunMomentNames);
else
    nMoments = 0;
end

if(isfield(model_info.ExtFunIO.input,"Forces"))
    ExtFunForceNames = string(fieldnames(model_info.ExtFunIO.input.Forces));
    OpenSimADForceNames = string({S.OpenSimADOptions.input3DBodyForces.name});
    OpenSimADForceBodies = string({S.OpenSimADOptions.input3DBodyForces.body});
    nForces = length(ExtFunForceNames);
else
    nForces = 0;
end

%% Initialize Permutation Vectors
% Moments
momentInvA = 1:nMoments; momentInvB = momentInvA;
MomentSignParallel = [-1, -1, 1];                                           % mirror about sagittal plane (z = mediolateral direction)
momentSign = ones(nMoments, 3);

% Forces
forceInvA = 1:nForces; forceInvB = forceInvA;
ForceSignParallel = [1, 1, -1];                                             % mirror about sagittal plane (z = mediolateral direction)
forceSign = ones(nForces, 3);

%% Find Moment Partners
for i = 1:nMoments
    % Find partner torque
    momentName_mirror = mirrorName(ExtFunMomentNames(i));                   % mirrored torque name, returns original name if no left/right variant exists
    momentIdx = ismember(OpenSimADMomentNames, ExtFunMomentNames(i));
    momentIdx_mirror = ismember(OpenSimADMomentNames, momentName_mirror);

    momentInvB(i) = find(ismember(OpenSimADMomentNames, momentName_mirror)); % permutation vector to mirror torques between left/right side at end points of mesh interval

    % Check body frame orientation for moment sign correction
    bodyName = OpenSimADMomentBodies(momentIdx);                            % current body name
    bodyName_mirror = OpenSimADMomentBodies(momentIdx_mirror);              % mirror body name

    % Check that the partner torque is applied to the mirrored body
    bodyName_mirror_test = mirrorName(bodyName);
    assert(strcmp(bodyName_mirror_test, bodyName_mirror), "Mirrored torque not applied to mirrored body!")

    % Check body frame orientation
    BodyR = getBodyFrameOrientation(model, state, bodyName);
    BodyR_mirror = getBodyFrameOrientation(model, state, bodyName_mirror);

    relativeMatrix = BodyR' * BodyR_mirror;                                 % relative matrix M = A^T * B, contains dot products of unit vectors on diagonal
    
    % Check if there are non-zero, off-diagonal terms, meaning the axes are
    % not parallel
    assert(norm(relativeMatrix - diag(diag(relativeMatrix))) < 10^(-(S.solver.constr_viol_tol_ipopt)), "Body frames are not parallel!");

    momentSign(i,:) = diag(relativeMatrix)' .* MomentSignParallel;

end

%% Find Force Partners
for i = 1:nForces
    % Find partner torque
    forceName_mirror = mirrorName(ExtFunForceNames(i));                     % mirrored force name, returns original name if no left/right variant exists
    forceIdx = ismember(OpenSimADForceNames, ExtFunForceNames(i));
    forceIdx_mirror = ismember(OpenSimADForceNames, forceName_mirror);

    forceInvB(i) = find(ismember(OpenSimADForceNames, forceName_mirror));   % permutation vector to mirror force between left/right side at end points of mesh interval

    % Check body frame orientation for moment sign correction
    bodyName = OpenSimADForceBodies(forceIdx);                              % current body name
    bodyName_mirror = OpenSimADForceBodies(forceIdx_mirror);                % mirror body name

    % Check that the partner torque is applied to the mirrored body
    bodyName_mirror_test = mirrorName(bodyName);
    assert(strcmp(bodyName_mirror_test, bodyName_mirror), "Mirrored force not applied to mirrored body!")

    % Check body frame orientation
    BodyR = getBodyFrameOrientation(model, state, bodyName);
    BodyR_mirror = getBodyFrameOrientation(model, state, bodyName_mirror);

    relativeMatrix = BodyR' * BodyR_mirror;                                 % relative matrix M = A^T * B, contains dot products of unit vectors on diagonal

    % Check if there are non-zero, off-diagonal terms, meaning the axes are
    % not parallel
    assert(norm(relativeMatrix - diag(diag(relativeMatrix))) < 10^(-(S.solver.constr_viol_tol_ipopt)), "Body frames are not parallel!");

    forceSign(i,:) = diag(relativeMatrix)' .* ForceSignParallel;

end

%% Save Results
symBody.momentInvA = momentInvA;
symBody.momentInvB = momentInvB;
symBody.momentSign = reshape(momentSign.', 1, []);
symBody.forceInvA = forceInvA;
symBody.forceInvB = forceInvB;
symBody.forceSign = reshape(forceSign.', 1, []);

end

function BodyMatrix = getBodyFrameOrientation(model, state, bodyName)
    BodyFrame = model.getBodySet().get(bodyName).getTransformInGround(state).R().asMat33();
    BodyMatrix = zeros(3,3); 

    for ii = 0:2
        for jj = 0:2
            BodyMatrix(ii+1, jj+1) = BodyFrame.get(ii,jj);
        end
    end

end