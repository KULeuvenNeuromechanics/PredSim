function [R] = PostProcess_orthosis(model_info,f_casadi,R)
% --------------------------------------------------------------------------
% PostProcessing_orthosis
%   Calculate generalised forces from orthoses.
% 
% INPUT:
%   - model_info -
%   * structure with all the model information based on the OpenSim model
% 
%   - f_casadi -
%   * Struct containing all casadi functions.
%
%   - R -
%   * struct with simulation results
%
% OUTPUT:
%   - R -
%   * struct with simulation results
% 
% Original author: Lars D'Hondt
% Original date: 22 January 2024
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


N = R.S.solver.N_meshes;

import casadi.*


qs(R.ground_reaction.idx_GC,:) = R.kinematics.Qs_rad;
qdots(R.ground_reaction.idx_GC,:) = R.kinematics.Qdots_rad;
qddots(R.ground_reaction.idx_GC,:) = R.kinematics.Qddots_rad;
acts(R.ground_reaction.idx_GC,:) = R.muscles.a;

qs = qs(1:N,:);
qdots = qdots(1:N,:);
qddots = qddots(1:N,:);
acts = acts(1:N,:);

% Forces & moments at the mesh points
[~, ~, Mcoord1, toExtFun1] = f_casadi.f_orthosis_mesh_k(qs', qdots', qddots', acts');
[Mcoord2_coll, toExtFun2_coll, Mcoord2, toExtFun2] = f_casadi.f_orthosis_mesh_all(qs',qdots',qddots',acts');

if R.S.OpenSimADOptions.useSerialisedFunction
    F = Function.load(replace(fullfile(R.S.misc.subject_path,R.S.misc.external_function),'\','/'));
else
    F = external('F',replace(fullfile(R.S.misc.subject_path,R.S.misc.external_function),'\','/'));
end

% Create zero input vector for external function
F_ext_input = zeros(model_info.ExtFunIO.input.nInputs,N);
% Assign Qs
F_ext_input(model_info.ExtFunIO.input.Qs.all,:) = qs';
% Assign Qdots
F_ext_input(model_info.ExtFunIO.input.Qdots.all,:) = qdots';
% Assign Qdotdots (A)
F_ext_input(model_info.ExtFunIO.input.Qdotdots.all,:) = qddots';

fromExtFun = full(F(F_ext_input));

F_ext_input = F_ext_input + full(toExtFun1) + full(toExtFun2);

Fout_opt = F(F_ext_input);
Fout_opt = full(Fout_opt(1:model_info.ExtFunIO.jointi.nq.all,:));
Mcoord1 = full(Mcoord1);
Mcoord2 = full(Mcoord2);

tmp.T =  Fout_opt - (Mcoord1+Mcoord2);

tmp2 = construct_full_gait_cycle(model_info, tmp);
T_bio = tmp2.T(:,R.ground_reaction.idx_GC)';

Mcoord = R.kinetics.T_ID - T_bio;

R.orthosis.combined.T_coord = Mcoord;
R.orthosis.combined.T_bio = T_bio;
R.orthosis.debug.T_coord_coll = full(Mcoord2_coll);
R.orthosis.debug.T_body_coll = full(toExtFun2_coll);

%%


for i=1:length(f_casadi.separate_orthoses)
    
    f_pp_i = f_casadi.separate_orthoses(i).wrap_pp;

    res_fun = cell(1,f_pp_i.n_out);

    [res_fun{:}] = f_pp_i(qs', qdots', qddots', acts',fromExtFun);

    for j=1:f_pp_i.n_out
        res_pp.x = full(res_fun{j});
        res_pp = construct_full_gait_cycle(model_info, res_pp);
        res_pp_GC = res_pp.x(:,R.ground_reaction.idx_GC)';

        name_ij = f_pp_i.name_out(j-1);
        R.orthosis.separate{i}.(name_ij) = res_pp_GC;
    end

%     R.orthosis.separate{i} = R_sep_i;
end





end
