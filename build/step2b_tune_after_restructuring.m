%% step2b_tune_after_restructuring.m
% Step 2b: the 'relaxedAfter' kcat variant. GECKO's sensitivityTuning is run on
% the uncalibrated ecaYeast-GEM built from the untuned ('unrelaxed') ecYeast-GEM,
% so the kcats are tuned after the restructuring instead of before it.
%
% Inputs:   models/ecYeastGEMComp_unrelaxed_uncalibrated.mat (Step 2)
% Outputs:  models/ecYeastGEMComp_relaxedAfter_uncalibrated.mat
% Paper:    not used by any figure (Figure S1 shows the same tuning, Sim 8)
% Requires: setup.m (solver), config, GECKO 3 (sensitivityTuning), YeastGEMAdapter,
%           loadCompModel
%
% Moved here from the end of Step 1 (formerly a second section of that script,
% with the save line commented out). The computation is unchanged.

clc;clear
addpath(fileparts(fileparts(mfilename('fullpath'))));   % repository root (config.m)
repo = config();

adapterLocation = fullfile(repo.src, 'YeastGEMAdapter.m');

ModelAdapter = ModelAdapterManager.setDefault(adapterLocation);
params = ModelAdapter.getParameters();

cfg.modelVersion = 'uncalibrated';
cfg.kcats        = 'unrelaxed';

[ecModelComp, cfg.modelTag] = loadCompModel(cfg.modelVersion, [], cfg.kcats);

[ecModelComp, tunedKcats] = sensitivityTuning(ecModelComp);
save(fullfile(repo.models, 'ecYeastGEMComp_relaxedAfter_uncalibrated.mat'), 'ecModelComp');
