%% setup.m
% Solver set-up for POLECAT. Run once per MATLAB session, from the repository
% root, before any script in build/ or sims/.
%
% The COBRA Toolbox, RAVEN, GECKO 3 and Gurobi must already be on the MATLAB path; 
% see README.md and environment/.

initCobraToolbox(false);
changeCobraSolver('gurobi', 'LP');
changeCobraSolverParams('LP', 'feasTol', 1e-9);   % primal feasibility tolerance

repo = config();   % adds src/ to the MATLAB path
