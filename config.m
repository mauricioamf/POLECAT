function P = config()
%% config.m
% Paths of the POLECAT repository and the MATLAB path it needs.
%
%   P = config()
%
% Every script in build/ and sims/ calls this first. Paths are derived from the
% location of this file, so the scripts run from any working directory.
%
% Outputs (struct P, absolute paths):
%   P.root        repository root
%   P.src         reusable MATLAB functions (added to the MATLAB path)
%   P.data        input data; GECKO reads its data files from here (data/<file>)
%   P.proteomics  compartment-resolved proteomics, Lu et al. 2026 (not redistributed,
%                 see data/README.md)
%   P.models      model files; GECKO's saveEcModel writes here (models/<file>)
%   P.results     simulation outputs, one subfolder per Sim (results/simNN)
%
% The external toolboxes (COBRA Toolbox, RAVEN, GECKO 3, Gurobi) must already be
% on the MATLAB path; see README.md and environment/.

    P.root       = fileparts(mfilename('fullpath'));
    P.src        = fullfile(P.root, 'src');
    P.data       = fullfile(P.root, 'data');
    P.proteomics = fullfile(P.data, 'protein_database');
    P.models     = fullfile(P.root, 'models');
    P.results    = fullfile(P.root, 'results');

    if ~contains([pathsep path pathsep], [pathsep P.src pathsep])
        addpath(P.src);
    end
end
