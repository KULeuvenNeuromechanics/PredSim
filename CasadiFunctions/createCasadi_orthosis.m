function [f_orthosis_mesh_k, f_orthosis_mesh_all, separate_orthoses] = createCasadi_orthosis(S,model_info)
% --------------------------------------------------------------------------
% createCasadi_orthosis
%   This function creates a casadifunction to calculate the total orthosis
%   forces and moments.
% 
% INPUT:
%   - S -
%   * setting structure S
% 
%   - model_info -
%   * structure with all the model information based on the OpenSim model
%
%
% OUTPUT:
%   - f_orthosis_mesh_k -
%   * casadi function to calculate forces and moments from orthoses that
%   act the same for each mesh interval (i.e. passive, pure feedback control)
% 
%   - f_orthosis_mesh_all -
%   * casadi function to calculate forces and moments from orthoses that do
%   not act the same for each mesh interval (i.e. feedforward component),
%   or have interdependence between mesh intervals (i.e. delay).
%
%   - separate_orthoses -
%   * cell array with casadi functions of individual orthoses. Used for
%   post-processing.
%
%
% Original author: Lars D'Hondt
% Original date: 5/January/2024
%
% Last edit by: Menthy Denayer
% Last edit date: 03/December/2026 : Added orthosis assistance interpolation at collocation points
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

import casadi.*

n_coord = model_info.ExtFunIO.jointi.nq.all;
d = S.solver.N_coll;                                                            % degree of interpolating polynomial

separate_orthoses = {};

% external function
if S.OpenSimADOptions.useSerialisedFunction
    F = Function.load(fullfile(S.misc.subject_path, S.misc.external_function));
else
    F = external('F',fullfile(S.misc.subject_path, S.misc.external_function));
end
F_k = F;
F_all = F.map(S.solver.N_meshes,S.solver.parallel_mode,S.solver.N_threads);

model_info.ExtFunIO.nOutputs = F.size1_out(0);

for N = [1,S.solver.N_meshes]


%% Define variables
% all inputs
q_SX = SX.sym('q',n_coord,N);
qdot_SX = SX.sym('qdot',n_coord,N);
qddot_SX = SX.sym('qddot',n_coord,N);
act_SX = SX.sym('a',model_info.muscle_info.NMuscle,N);
fromExtFun_SX = SX.sym('fromExtFun',F.size1_out(0),N); % GRFs, point kinematics

% all outputs
Mcoordk_mesh_SX = SX(n_coord,N);                                               
toExtFun_mesh_SX = SX(F.size1_in(0),N);                                         % bodyforces, bodymoments                                                                    % time-varying contributions need to be interpolated over the collocation points

Mcoordk_coll_SX = SX(n_coord,N*d);                                               
toExtFun_coll_SX = SX(F.size1_in(0),N*d);                                   % bodyforces, bodymoments

%% loop over all selected orthoses
if ~isempty(S.orthosis)

    for i=1:length(S.orthosis.settings)

        orthosis_i = S.orthosis.settings{i}.object;
        Nmesh = orthosis_i.getNmesh();
        if Nmesh==N

            % Get casadi Function of this orthosis
            [f_orthosis_i, f_orthosis_pp_i] =...
                orthosis_i.wrapCasadiFunction(model_info.ExtFunIO,model_info.muscle_info.muscle_names);

            % Add to struct for post-processing
            separate_orthoses(i).wrap = f_orthosis_i;
            separate_orthoses(i).wrap_pp = f_orthosis_pp_i;

            % evaluate function
            [Mcoordk_i, toExtFun_i] = f_orthosis_i(q_SX,qdot_SX,qddot_SX,act_SX,fromExtFun_SX);
            
            % option to express the orthosis torque and/or forces at the collocation points 
            % instead of the mesh points (added by Menthy)
            if N > 1
                if isfield(S.misc,"express_orthosis_at_collocation_points") && S.misc.express_orthosis_at_collocation_points
                    [Mcoordk_i_interp, toExtFun_i_interp] = getOrthosisInterpolated(Mcoordk_i, toExtFun_i, S, model_info);
                else
                    Mcoordk_i_interp = repelem(Mcoordk_i, 1, d);
                    toExtFun_i_interp = repelem(toExtFun_i, 1, d);
                end
            else
                Mcoordk_i_interp = Mcoordk_i;
                toExtFun_i_interp = toExtFun_i;
            end

            % accumulate outputs
            Mcoordk_coll_SX = Mcoordk_coll_SX + Mcoordk_i_interp;
            toExtFun_coll_SX = toExtFun_coll_SX + toExtFun_i_interp;

            Mcoordk_mesh_SX = Mcoordk_mesh_SX + Mcoordk_i;
            toExtFun_mesh_SX = toExtFun_mesh_SX + toExtFun_i;

        end
    end
end


%% create casadi Function for combination of orthoses
fun = Function(['f_Orthosis_mesh_',num2str(N),'_wo_ext'],...
    {q_SX, qdot_SX, qddot_SX, act_SX, fromExtFun_SX},...
    {Mcoordk_coll_SX, toExtFun_coll_SX, Mcoordk_mesh_SX, toExtFun_mesh_SX},...
    {'qs','qdots','qddots','act','fromExtFun'},...
    {'M_coord_coll','toExtFun_coll','M_coord_mesh','toExtFun_mesh'});

%% Create casadi Function for combination of orthoses, and include external function
% inputs
qs_MX = MX.sym('qs',n_coord,N);
qdots_MX = MX.sym('qdots',n_coord,N);
qddots_MX = MX.sym('qddots',n_coord,N);
act_MX = MX.sym('a',model_info.muscle_info.NMuscle,N);


% Create zero (sparse) input vector for external function
F_ext_input = MX(model_info.ExtFunIO.input.nInputs,N);
% Assign Qs
F_ext_input(model_info.ExtFunIO.input.Qs.all,:) = qs_MX;
% Assign Qdots
F_ext_input(model_info.ExtFunIO.input.Qdots.all,:) = qdots_MX;
% Assign Qdotdots (A)
F_ext_input(model_info.ExtFunIO.input.Qdotdots.all,:) = qddots_MX;
% Evaluate external function
if N==1
    fromExtFun_MX = F_k(F_ext_input);
else
    fromExtFun_MX = F_all(F_ext_input);
end

% Evaluate orthosis function
[Mcoord_coll_MX, toExtFun_coll_MX, Mcoord_mesh_MX, toExtFun_mesh_MX] = fun(qs_MX,qdots_MX,qddots_MX,act_MX,fromExtFun_MX);

% Create function to be used in OCP formulation
if N==1
    f_orthosis_mesh_k = Function('f_orthosis_mesh_k',{qs_MX,qdots_MX,qddots_MX,act_MX},...
        {Mcoord_coll_MX, toExtFun_coll_MX, Mcoord_mesh_MX, toExtFun_mesh_MX},{'qs','qdots','qddots','act'},{'M_coord_coll','M_body_coll','M_coord_mesh','M_body_mesh'});
else
    f_orthosis_mesh_all = Function('f_orthosis_mesh_all',{qs_MX,qdots_MX,qddots_MX,act_MX},...
        {Mcoord_coll_MX, toExtFun_coll_MX, Mcoord_mesh_MX, toExtFun_mesh_MX},{'qs','qdots','qddots','act'},{'M_coord_coll','M_body_coll','M_coord_mesh','M_body_mesh'});
end

end % for N = [1, Nmeshes]

%% Cleanup
% delete Orthosis objects, because we don't need them anymore and don't want to save it
% note: might want to handle this more cleanly
if ~isempty(S.orthosis)
    for i=1:length(S.orthosis.settings)
%         S.orthosis.settings{i} = rmfield(S.orthosis.settings{i},'object');
        S.orthosis.settings{i}.object.delete();
    end
end

end % end of function