%% POLECAT protocol: apply POLECAT to your own GECKO model.
%
% The model is changed in small steps:
%
%   GECKO ecModel
%     |  Step 1  restructure: each enzyme draws from the pool of its compartment.
%     |          Blank slate: every pool weighted 1, no bounds, so the model
%     v          still predicts exactly what the GECKO model does (checked).
%   blank POLECAT model
%     |  Step 2  volume fractions: pool p costs phi_p per mg of enzyme,
%     v          E_tot = sum_p phi_p E_p <= P_tot.
%   uncalibrated POLECAT model
%     |  Step 3  (optional) calibration: pool bounds B_p, fitted so the model
%     v          reproduces the chemostat phenotype of the GECKO model.
%   calibrated POLECAT model
%
%   Step 4   chemostat growth of the GECKO, uncalibrated and calibrated models.
%
% Everything you may need to change is in the USER SETTINGS block at the top.
% Its values are those of the paper, for ecYeast-GEM (models/ecYeastGEM.yml,
% the GECKO 3 model of yeast-GEM 9.0.2), so for yeast only the input file is
% needed. For another organism, change the input model, the chemostat reaction 
% IDs and the settings of Steps 1 and 2.
%
% Outputs (folder polecat_output/<name>/):
%   <name>_polecat_blank.mat            Step 1 model (variable ecModelComp)
%   <name>_polecat_uncalibrated.mat     Step 2 model (variable ecModelComp)
%   <name>_polecat_calibrated.mat       Step 3 model (variable ecModelComp)
%   <name>_calibration_reference.csv    Step 3: reference size per pool
%   <name>_calibration_samples.csv      Step 3: every sample, sorted by distance to GECKO
%   <name>_calibration_top.csv          Step 3: best samples and their overflow class
%   <name>_calibration.mat              Step 3: full record (variable calib)
%   <name>_growth_chemostat.csv         Step 4: chemostat curves of the three models
%   <name>_growth_summary.csv           Step 4: mu_max, overflow onset, by-product at mu_max
%   <name>_growth.png                   Step 4: the chemostat curves
%
% Requires: MATLAB with the COBRA Toolbox, RAVEN, GECKO 3 and an LP solver (the
% paper used Gurobi) on the path; see README.md. The solver is set up by setup.m,
% which this script runs if no solver is set yet.
%
% The paper's own build scripts (build/) and simulations (sims/) are not needed
% to apply POLECAT; they reproduce the paper.

clc;clear
addpath(fileparts(mfilename('fullpath')));   % repository root (config.m)
repo = config();
global CBT_LP_SOLVER
if isempty(CBT_LP_SOLVER), run(fullfile(repo.root, 'setup.m')); end

%% USER SETTINGS: everything you may need to change is in this block

% The default values present here are taken from the manuscript and use
% the ecYeast-GEM model. Adjust this to your target organism and model.

% Input model and chemostat
% A full GECKO 3 ecModel (not the ecModel light) in RAVEN format: a .mat file with
% the model as variable 'ecModel' (or as its only variable), or a .yml file
% written by GECKO's saveEcModel.
in.modelFile = fullfile(repo.models, 'ecYeastGEM.yml');   % .yml or .mat
in.name      = 'ecYeastGEM';                 % prefix of every output file
in.outDir    = fullfile(repo.root, 'polecat_output', in.name);

% Carbon-limited chemostat, used by the calibration (Step 3) and the simulation
% (Step 4). The field names say "glucose" and "ethanol", but any carbon source 
% and overflow by-product can be used.
opts = struct();
opts.Ptot       = [];        % total enzyme budget P_tot [mg gDW^-1]; [] = the model's own
                             % (lb of prot_pool_exchange; 125 for ecYeast-GEM, as in the paper)
opts.rxnBiomass = 'r_2111';  % biomass (growth) reaction
opts.rxnGlc     = 'r_1714';  % exchange of the carbon source (glucose)
opts.rxnEtOH    = 'r_1761';  % exchange of the overflow by-product (ethanol)
opts.rxnO2      = 'r_1992';  % oxygen exchange
opts.carbonRxns = {'r_1714','r_1710','r_1709','r_1718','r_1552','r_1687', ...  % uptake of these
                   'r_1808','r_2056','r_1931','r_1715','r_1634','r_1761'};     % is closed
opts.sideRxns   = {'r_1634','r_1631','r_2033'};   % closed in both directions (acetate, ...)
opts.bisectIter = 20;        % resolution of the overflow onset: mu_max / 2^20
opts.nD         = 25;        % growth rates per simulated chemostat curve (Step 4)

% Step 1: restructure (compartments -> pools)
rst.cytosolComp = 'c';       % compartment ID of the cytosol (keeps the original enzymes)

% Pools: 'group' merges compartments into the pool named in rst.groups (the
% paper); 'base' or 'sample' give every compartment its own pool (their phi is
% then set in Step 2).
rst.unmeasuredStrategy = 'group'; % 'group', 'base' or 'sample'
rst.groups = struct('mm','m', 'vm','v', 'erm','er', ...                  % membranes -> organelle
                    'g','c', 'gm','c', 'p','c', 'ce','c', 'e','c');      % -> cytosol pool

% Step 2: volume fractions
% Measured volume fractions. Yeast: Perktold et al. 2007, cell volume 86 um^3
% (Chan and Marshall 2014).
vol.phiMeasured = struct( ...
    'er', 0.4/86, ...        % endoplasmic reticulum
    'lp', 0.4/86, ...        % lipid particle
    'm',  1.7/86, ...        % mitochondrion (matrix + inner membrane)
    'n',  5.3/86, ...        % nucleus
    'v',  14.1/86);          % vacuole
vol.residualPool = 'c';      % receives 1 - sum(all other phi)
vol.baseValue    = 1e-3;     % phi of each unmeasured pool, if rst.unmeasuredStrategy = 'base'

% Step 3: calibration (optional)
in.calibrate = true;     % false: skip; an existing <name>_polecat_calibrated.mat in
                         % in.outDir is then loaded for Step 4, if there is one

cal.target          = 'gecko';  % 'gecko' = overflow onset of the GECKO model, or a measured onset [h^-1]
cal.nSamples        = 1000;     % ~31 LPs per sample
cal.seed            = 1;
cal.logRange        = [-2 1];   % B_p = r B_ref,p with r in [10^-2, 10^1]
cal.nTop            = 20;
cal.etohMin         = 0.05;     % by-product secretion at mu_max that counts as overflow
cal.requireOverflow = true;     % false: keep the closest sample whatever its phenotype
cal.parallel        = false;    % true: parfor over the samples (Parallel Computing Toolbox)
% ============================================================================
% END OF USER SETTINGS
%
% Below this block the script needs no editing.
% ============================================================================

%% 0. Load the model and check the chemostat settings
fprintf('\n===== POLECAT: %s =====\n', in.name);
ecModel = loadGeckoModel(in.modelFile);
if ~exist(in.outDir, 'dir'), mkdir(in.outDir); end
outFile = @(suffix) fullfile(in.outDir, sprintf('%s_%s', in.name, suffix));

req = {opts.rxnBiomass, opts.rxnGlc, opts.rxnEtOH, opts.rxnO2, 'prot_pool_exchange'};
miss = req(~ismember(req, ecModel.rxns));
if ~isempty(miss)
    error('Reaction(s) not in the model: %s. Check USER SETTINGS.', strjoin(miss, ', '));
end
if isempty(opts.Ptot)
    opts.Ptot = abs(ecModel.lb(strcmp(ecModel.rxns, 'prot_pool_exchange')));
end
opts = chemostatOptions(opts);      % remaining settings (tolerances, ...) at their defaults
% Medium: keep only reactions that exist in the model (after chemostatOptions,
% which would refill an emptied list with the yeast IDs)
opts.carbonRxns = keepPresent(ecModel, opts.carbonRxns, 'opts.carbonRxns');
opts.sideRxns   = keepPresent(ecModel, opts.sideRxns, 'opts.sideRxns');

%% Step 1. Restructure: compartment pools
% Every reaction outside the cytosol gets its own copy of its enzymes, placed
% in the compartment where it runs; the enzymes of each compartment are drawn
% from one pool. Which compartments share a pool is set in USER SETTINGS.

fprintf('\n===== Step 1: restructure (blank slate) =====\n');
ecModelBlank = polecatRestructure(ecModel, rst);

% Check: with weight 1 and no bounds the blank slate must grow as the GECKO model
muGecko = maxGrowth(glucoseChemostatModel(ecModel, opts), opts);
muBlank = maxGrowth(glucoseChemostatModel(ecModelBlank, opts), opts);
fprintf('Check: mu_max GECKO %.6f, blank slate %.6f h^-1\n', muGecko, muBlank);
if abs(muBlank - muGecko) > 1e-6 * max(1, muGecko)
    warning('The blank slate does not reproduce the GECKO growth rate.');
end
ecModelComp = ecModelBlank;
save(outFile('polecat_blank.mat'), 'ecModelComp');

%% Step 2. Volume fractions: weight each pool by phi (uncalibrated model)
% Each mg of enzyme in pool p now costs phi_p mg of the protein budget. phi_p is
% the fraction of the cell volume taken by the compartment(s) of the pool; the
% values sum to 1.

fprintf('\n===== Step 2: volume fractions =====\n');
ecModelUncal = polecatSetVolumeFractions(ecModelBlank, vol);
ecModelComp = ecModelUncal;
save(outFile('polecat_uncalibrated.mat'), 'ecModelComp');
fprintf('Saved %s\n', outFile('polecat_uncalibrated.mat'));

%% Step 3. Calibrate the pool bounds (optional; calibrated model)
% The pool bounds B_p are sampled (Latin hypercube). The sample whose chemostat
% curves are closest to those of the GECKO model, and that still shows the
% overflow (Crabtree) phenotype, is kept. See polecatCalibrate for all options.

ecModelCal = [];
if in.calibrate
    fprintf('\n===== Step 3: calibration =====\n');
    [ecModelCal, calib] = polecatCalibrate(ecModel, ecModelUncal, opts, cal);
    writetable(calib.reference, outFile('calibration_reference.csv'));
    writetable(calib.samples,   outFile('calibration_samples.csv'));
    writetable(calib.top,       outFile('calibration_top.csv'));
    save(outFile('calibration.mat'), 'calib');
    if ~isempty(ecModelCal)
        ecModelComp = ecModelCal;
        save(outFile('polecat_calibrated.mat'), 'ecModelComp');
        fprintf('Saved %s\n', outFile('polecat_calibrated.mat'));
    end
elseif exist(outFile('polecat_calibrated.mat'), 'file')
    fprintf('\nStep 3 skipped; loading %s\n', outFile('polecat_calibrated.mat'));
    s = load(outFile('polecat_calibrated.mat'), 'ecModelComp');
    ecModelCal = s.ecModelComp;
else
    fprintf('\nStep 3 skipped; no calibrated model to simulate.\n');
end

%% Step 4. Growth in the chemostat: GECKO, uncalibrated and calibrated model
% For each model: mu_max and overflow onset; then, at opts.nD growth rates
% D = 0 ... 0.98 mu_max: minimal carbon uptake, uptake fixed to +-5% of it,
% minimal total protein (as Sim 1 of the paper).
fprintf('\n===== Step 4: growth simulation =====\n');
models = {ecModel, ecModelUncal};
labels = {'GECKO', 'POLECAT uncalibrated'};
if ~isempty(ecModelCal)
    models{end+1} = ecModelCal;
    labels{end+1} = 'POLECAT calibrated';
end
gref = glucoseChemostatModel(ecModel, opts, opts.refPtot);   % unlimited protein: respiratory minimum

curves = cell(numel(models), 1);
summ   = cell(numel(models), 4);
for k = 1:numel(models)
    m = glucoseChemostatModel(models{k}, opts);
    [onset, muMax] = overflowOnset(m, gref, opts);
    byProd = NaN;
    if muMax > 0, byProd = ethanolAtGrowth(m, 0.999 * muMax, opts); end
    summ(k, :) = {labels{k}, muMax, onset, byProd};
    fprintf('  %-22s mu_max %.4f h^-1, overflow onset %.4f h^-1, by-product at mu_max %.3g\n', ...
        labels{k}, muMax, onset, byProd);
    if muMax > 0
        curves{k} = chemostatSweep(m, opts, muMax, labels{k});
    end
end
summTbl  = cell2table(summ, 'VariableNames', {'model','muMax','overflowOnset','byproductAtMuMax'});
curveTbl = vertcat(curves{:});
writetable(summTbl,  outFile('growth_summary.csv'));
writetable(curveTbl, outFile('growth_chemostat.csv'));

% Figure
panels = {'glucose', 'Carbon source uptake'; 'oxygen', 'O_2 uptake'; ...
          'ethanol', 'By-product secretion'; 'budgetPerPtot', 'Protein budget E_{tot} / P_{tot}'};
fig = figure('Name', sprintf('POLECAT: %s', in.name));
tl  = tiledlayout(2, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
for q = 1:size(panels, 1)
    nexttile; hold on;
    for k = 1:numel(labels)
        T = curveTbl(strcmp(curveTbl.model, labels{k}), :);
        if isempty(T), continue; end
        plot(T.D, abs(T.(panels{q, 1})), 'LineWidth', 2, 'DisplayName', labels{k});
    end
    title(panels{q, 2});
    xlabel('Growth rate D (h^{-1})');
    if q < 4, ylabel('Flux (mmol gDW^{-1} h^{-1})'); else, ylabel('Fraction of P_{tot}'); end
    grid on; box on;
end
lgd = legend('Location', 'southoutside');
lgd.Layout.Tile = 'south';
title(tl, sprintf('Chemostat simulation: %s', in.name), 'Interpreter', 'none');
saveas(fig, outFile('growth.png'));

fprintf('\nPOLECAT done. Outputs in %s\n', in.outDir);

%% Local functions
function ecModel = loadGeckoModel(f)
% GECKO 3 ecModel from a .mat (variable ecModel, or the only variable) or .yml file
    if ~exist(f, 'file')
        error('Model file not found: %s\nPlace your GECKO 3 ecModel there or set in.modelFile.', f);
    end
    [~, ~, ext] = fileparts(f);
    switch lower(ext)
        case '.mat'
            s = load(f);
            if isfield(s, 'ecModel')
                ecModel = s.ecModel;
            else
                fn = fieldnames(s);
                if numel(fn) ~= 1
                    error('%s holds several variables and none is called ecModel.', f);
                end
                ecModel = s.(fn{1});
            end
        case {'.yml', '.yaml'}
            ecModel = readYAMLmodel(f);
        otherwise
            error('Unsupported model file type %s (use .mat or .yml).', ext);
    end
end

function ids = keepPresent(model, ids, what)
% drop reaction IDs that are not in the model, with a message
    present = ismember(ids, model.rxns);
    if any(~present)
        fprintf('Note: %s not in the model, ignored: %s\n', what, strjoin(ids(~present), ', '));
    end
    ids = ids(present);
end

function mu = maxGrowth(model, opts)
% maximal growth rate (0 if infeasible)
    m = model;  m.c(:) = 0;
    m.c(strcmp(m.rxns, opts.rxnBiomass)) = 1;
    s = optimizeCbModel(m, 'max');
    if s.stat == 1, mu = s.f; else, mu = 0; end
end
