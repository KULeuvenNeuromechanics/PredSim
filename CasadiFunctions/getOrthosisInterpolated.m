function [M_ort_coord_opti_interp,M_ort_body_opti_interp] = getOrthosisInterpolated(M_ort_coord_opti,M_ort_body_opti,S,model_info)
% --------------------------------------------------------------------------
% getOrthosisInterpolated
%   This function returns the body & coordinate moments/forces at the
%   collocation points by interpolating the data at the mesh points using a
%   3rd order (cubic) interpolation.
% 
% INPUT:
%   - M_ort_coord_opti -
%   * orthosis coordinate forces/moments at the mesh points
% 
%   - M_ort_body_opti -
%   * orthosis body forces/moments at the mesh points
%
%   - S -
%   * setting structure S
% 
%   - model_info -
%   * structure with all the model information based on the OpenSim model
%
% OUTPUT:
%   - M_ort_coord_opti_interp -
%   * orthosis coordinate forces/moments at the collocation points
% 
%   - M_ort_body_opti_interp -
%   * orthosis body forces/moments at the collocation points
%
% Original author: Menthy Denayer
% Original date: 14/December/2026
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
N = S.solver.N_meshes;
d = S.solver.N_coll;                                                        % degree of interpolating polynomial

%% permutation & sign vectors, remain unchanged for a full gait cycle
orthosis_coord_permutation_index = 1:model_info.ExtFunIO.jointi.nq.all;
orthosis_coord_first_mesh_sign = ones(model_info.ExtFunIO.jointi.nq.all,1);
orthosis_body_permutation_index = 1:model_info.ExtFunIO.input.nInputs;
orthosis_body_first_mesh_sign = ones(model_info.ExtFunIO.input.nInputs,1);

%% For half a gait cycle, symmetry & signs need to be enforced/checked
if(strcmp(S.misc.gaitmotion_type,'HalfGaitCycle'))                              
    % coordinate forces & moments
    orthosis_coord_permutation_index(model_info.ExtFunIO.symQs.QdotsInvA) = model_info.ExtFunIO.symQs.QdotsInvB;
    orthosis_coord_first_mesh_sign(model_info.ExtFunIO.symQs.QsOpp) = -1;

    % body moments
    if(isfield(model_info.ExtFunIO.input,"Moments"))
        inputMoments = model_info.ExtFunIO.input.Moments;
        assistanceNames = string(fieldnames(inputMoments));
        
        % Find External Function Indices for Moments
        ExtFunIdxs_Moments = [];
        for i = 1:length(assistanceNames)
            ExtFunIdxs_Moments = [ExtFunIdxs_Moments; model_info.ExtFunIO.input.Moments.(assistanceNames(i))];
        end
        
        % Create Orthosis Index Transformation for Body Moments & Forces
        ExtFunIdxsA_Moments = reshape(ExtFunIdxs_Moments.',1,[]);           % original indices
        
        % Swap sign of moments (Mx, My, Mz) because of parallel axes
        MomentInv = ones(model_info.ExtFunIO.input.nInputs,1); MomentInv(ExtFunIdxsA_Moments,:) = model_info.ExtFunIO.symBody.momentSign;
        
        % Inverted orthosis indices to account for left/right swap
        ExtFunIdxsInv_Moments = ExtFunIdxs_Moments;
        ExtFunIdxsInv_Moments(model_info.ExtFunIO.symBody.momentInvA,:) = ExtFunIdxs_Moments(model_info.ExtFunIO.symBody.momentInvB,:);
        ExtFunIdxsB_Moments = reshape(ExtFunIdxsInv_Moments.',1,[]);        % swapped indices
        
        % Adjust permutation vector
        orthosis_body_permutation_index(ExtFunIdxsA_Moments) = ExtFunIdxsB_Moments;
        
        % Adjust signs
        orthosis_body_first_mesh_sign = orthosis_body_first_mesh_sign .* MomentInv;
    end
    
    % body forces
    if(isfield(model_info.ExtFunIO.input,"Forces"))
        inputForces = model_info.ExtFunIO.input.Forces;
        assistanceNames = string(fieldnames(inputForces));
        
        % Find External Function Indices for Forces
        ExtFunIdxs_Forces = [];
        for i = 1:length(assistanceNames)
            ExtFunIdxs_Forces = [ExtFunIdxs_Forces; model_info.ExtFunIO.input.Forces.(assistanceNames(i))];
        end
        
        % Create Orthosis Index Transformation for Body Forces
        ExtFunIdxsA_Forces = reshape(ExtFunIdxs_Forces.',1,[]);                 % original indices
        
        % Swap sign of forces (Fx, Fy, Fz) because of parallel axes
        ForceInv = ones(model_info.ExtFunIO.input.nInputs,1); ForceInv(ExtFunIdxsA_Forces,:) = model_info.ExtFunIO.symBody.forceSign;
        
        % Inverted orthosis indices to account for left/right swap
        ExtFunIdxsInv_Forces = ExtFunIdxs_Forces;
        ExtFunIdxsInv_Forces(model_info.ExtFunIO.symBody.forceInvA,:) = ExtFunIdxs_Forces(model_info.ExtFunIO.symBody.forceInvB,:);
        ExtFunIdxsB_Forces = reshape(ExtFunIdxsInv_Forces.',1,[]);              % swapped indices
        
        % Adjust permutation vector
        orthosis_body_permutation_index(ExtFunIdxsA_Forces) = ExtFunIdxsB_Forces;
        
        % Adjust signs
        orthosis_body_first_mesh_sign = orthosis_body_first_mesh_sign .* ForceInv;
    end
end

%% Take first mesh point to duplicate at N + 1 with symmetry corrections (signs & permutations)
% For a full gait cycle, no permutations/sign changes are applied, and no symmetry is enforced.
M_ort_coord_opti_first_mesh = M_ort_coord_opti(orthosis_coord_permutation_index,1) .* orthosis_coord_first_mesh_sign;
M_ort_body_opti_first_mesh = M_ort_body_opti(orthosis_body_permutation_index,1) .* orthosis_body_first_mesh_sign;

% Extend Orthosis Torque, first mesh point (1) = last mesh point (N+1)
M_ort_coord_opti_ext = [M_ort_coord_opti M_ort_coord_opti_first_mesh];
M_ort_body_opti_ext = [M_ort_body_opti M_ort_body_opti_first_mesh];

%% Collocation Scheme
% We use a pseudospectral direct collocation method, i.e. we use Lagrange
% polynomials to approximate the state derivatives at the collocation
% points in each mesh interval. We use d=3 collocation points per mesh
% interval and Radau collocation points.
method = 'radau'; % collocation method
[tau_root,~,~,~] = CollocationScheme(d,method);

%% Interpolate At Collocation Points
tau_c = tau_root(2:end);
pct_window = ((1:N) + tau_c(:)); pct_window = pct_window(:);                        % simulated window percent (1 --> N + 1 with collocation points)
Wcoll = interp1(1:N+1, eye(N+1), pct_window, S.misc.orthosis_interpolation_method); % weight matrix to do interpolation (interp1 not supported on CasADi variables)
assert(~any(isnan(Wcoll(:))))                                                       % assert whether the interpolation produced NaN values

M_ort_coord_opti_interp = M_ort_coord_opti_ext * Wcoll';
M_ort_body_opti_interp = M_ort_body_opti_ext * Wcoll';

end