%% sim02_flux_variability.m
% Sim 2: flux variability analysis (FVA) in the style of the first GECKO
% paper (Sanchez et al. 2017, Mol Syst Biol 13:935, Figs 3C and 5B): how do
% the phi weights and the bounds on the compartment pools change the
% variability of metabolic fluxes, relative to ecYeastGEM (one protein pool)
% and, if given, the conventional GEM?
%
% Models (cfg.s02_models; models whose file is missing are skipped):
%   'GEM'           conventional yeast-GEM (cfg.s02_gemFile; '' = skip)
%   'ecYeastGEM'    GECKO 3 full, single protein pool
%   'uncalibrated'  compartment model, phi weights only (Eqs. 1-6)
%   'calibrated'    + pool bounds E_tot,p <= B_p fitted by build/step3_calibrate_pool_bounds.m
%   'expData'       + pool bounds from measurements (no such model file is
%                   shipped; skipped)
%
% Conditions (glucose chemostat medium of Sim 1, glucoseChemostatModel):
%   chemostat, one per D in cfg.s02_D: mu = D; glucose uptake at that model's
%     minimum ('ownMin', default) or fixed to given values for every model
%     (cfg.s02_glucose = vector, e.g. measured uptake rates, one per D)
%   batch (cfg.s02_batch): mu at its maximum, glucose uptake <= cfg.s02_batchGlucose
%   The pinned quantities get a relative band cfg.s02_optTol. Each model is
%   analysed at its own optimum of the same objective (alternative optima;
%   no random objectives).
%
% FVA: exact min and max of the NET flux of every conventional reaction
% (conventionalRxnRows: isozyme variants summed, reverse variants subtracted;
% enzyme pseudo-reactions and arm reactions left out), 2 LPs per reaction
% (netFluxRange, warm-started). The reaction set is the same for every model.
%
% Readouts
%   range = max - min; zero-flux: |min| and |max| < cfg.s02_zeroTol;
%   variable: range > cfg.s02_zeroTol
%   1. cumulative distribution of the ranges of variable reactions, log x
%      (Sanchez Fig 5B), with the median and a Wilcoxon rank-sum test against
%      the reference model (cfg.s02_reference)
%   2. change of each reaction's range relative to the reference, binned as
%      in Sanchez Fig 3C: increase / no change / reduced by 0-25, 25-50,
%      50-75, 75-100 % ('no change': |relative change| <= cfg.s02_changeTol);
%      reactions fixed in the reference but variable in the model are counted
%      as 'newly variable'
%   3. the same changes by reaction compartment and by subsystem
%   4. fraction of variable reactions with "complete" variability
%      (range >= cfg.s02_fullRange; Sanchez: 1000 mmol gDW^-1 h^-1)
%
% Cost: 2 LPs x ~4000 reactions per model and condition. Results are cached
% per model and condition (cfg.s02_cacheDir) and reused while the settings
% match. cfg.s02_parallel = true runs the LPs in a parfor (Parallel Computing
% Toolbox); the COBRA solver is then set on every worker.
%
% Inputs:   models/ecYeastGEM_<kcats>.mat, models/ecYeastGEMComp_<kcats>_<version>.mat,
%           models/yeast-GEM.mat
% Outputs:  results/sim02/<kcats>_sim02_fva_{ranges,summary,change_bins,by_compartment,
%           by_subsystem}.csv and .png; LP cache in results/sim02/cache/
% Paper:    Figure 2 (figures/figure2_chemostat_fva.R reads <kcats>_sim02_fva_ranges.csv)
% Requires: setup.m (solver), config, chemostatOptions, glucoseChemostatModel,
%           conventionalRxnRows, netFluxRange, loadCompModel, resultFile

clc;clear
addpath(fileparts(fileparts(mfilename('fullpath'))));   % repository root (config.m)
repo = config();

s = settings;
s.matlab.appearance.figure.GraphicsTheme.TemporaryValue = "light";

tic

%% Configuration
cfg.s02_models    = {'GEM', 'ecYeastGEM', 'uncalibrated', 'calibrated', 'expData'};
cfg.kcats    = 'relaxed';          % 'unrelaxed' | 'relaxed'
cfg.modelTag = cfg.kcats;       % output names (resultFile); Sim 2 compares several versions of one kcats set
cfg.s02_gemFile   = 'yeast-GEM.mat';    % conventional yeast-GEM (.mat with one model struct, or .yml); '' = skip
cfg.s02_reference = 'ecYeastGEM';   % model the changes are measured against
cfg.s02_D         = 0.10;           % chemostat dilution rates [h^-1] (Figure 2 uses D = 0.10)
cfg.s02_glucose   = 'ownMin';       % 'ownMin' or uptake rates [mmol gDW^-1 h^-1], one per D
cfg.s02_batch     = true;           % add the batch condition
cfg.s02_batchGlucose = 10;          % batch glucose uptake bound [mmol gDW^-1 h^-1]
cfg.s02_optTol    = 1e-6;           % relative band on the pinned growth / glucose
cfg.s02_zeroTol   = 1e-9;           % flux / range below this counts as zero
cfg.s02_changeTol = 1e-3;           % |relative change| below this = 'no change'
cfg.s02_fullRange = 1000;           % 'complete' variability [mmol gDW^-1 h^-1]
cfg.s02_parallel  = false;          % parfor over reactions (Parallel Computing Toolbox)
cfg.s02_solver    = 'gurobi';       % solver set on the parallel workers
cfg.s02_logFile   = fullfile(tempdir, 'cobra_sim02_LP.log');
cfg.s02_useCache  = true;

cfg.outDir      = fullfile(repo.results, 'sim02');
cfg.s02_cacheDir = fullfile(cfg.outDir, 'cache');
if ~exist(cfg.s02_cacheDir, 'dir'), mkdir(cfg.s02_cacheDir); end

opts = chemostatOptions();         % medium and reaction IDs of the glucose chemostat
opts.Ptot = 125;

if isnumeric(cfg.s02_glucose) && numel(cfg.s02_glucose) ~= numel(cfg.s02_D)
    error('cfg.s02_glucose must be ''ownMin'' or one uptake rate per D.');
end

%% Load models
load(fullfile(repo.models, ['ecYeastGEM_' cfg.kcats '.mat']))      % ecModel
mods = struct('name', {}, 'model', {}, 'tag', {});
for k = 1:numel(cfg.s02_models)
    nm = cfg.s02_models{k};
    switch nm
        case 'GEM'
            if isempty(cfg.s02_gemFile) || ~isfile(fullfile(repo.models, cfg.s02_gemFile))
                fprintf('GEM: skipped (set cfg.s02_gemFile to include the conventional model)\n');
                continue;
            end
            if endsWith(cfg.s02_gemFile, '.yml')
                mg = readYAMLmodel(fullfile(repo.models, cfg.s02_gemFile));
            else
                Sg = load(fullfile(repo.models, cfg.s02_gemFile));  fn = fieldnames(Sg);
                isMod = cellfun(@(f) isstruct(Sg.(f)) && all(isfield(Sg.(f), {'rxns','S'})), fn);
                if ~any(isMod), error('No model struct in %s.', cfg.s02_gemFile); end
                mg = Sg.(fn{find(isMod, 1)});
            end
            mods(end+1) = struct('name', nm, 'model', mg, 'tag', sprintf('GEM:%d', numel(mg.rxns))); %#ok<SAGROW>
        case 'ecYeastGEM'
            mods(end+1) = struct('name', nm, 'model', ecModel, 'tag', sprintf('ec:%d', numel(ecModel.rxns))); %#ok<SAGROW>
        otherwise
            try
                mc = loadCompModel(nm, [], cfg.kcats);
            catch ME
                fprintf('%s: skipped (%s)\n', nm, ME.message);
                continue;
            end
            mods(end+1) = struct('name', nm, 'model', mc, ...
                'tag', mc.phiPools.calibration.date); %#ok<SAGROW>
    end
end
modelNames = {mods.name};
nMod = numel(mods);
iRef = find(strcmp(modelNames, cfg.s02_reference), 1);
if isempty(iRef), error('Reference model %s is not among the loaded models.', cfg.s02_reference); end
fprintf('Models: %s (reference: %s)\n', strjoin(modelNames, ', '), cfg.s02_reference);

%% Reaction set (same for every model) and metadata
rxnSet = conventionalRxnRows(ecModel);
Crow = cell(nMod, 1);
keep = true(numel(rxnSet), 1);
for k = 1:nMod
    [~, found] = conventionalRxnRows(mods(k).model, rxnSet);
    keep = keep & found;
end
rxnSet = rxnSet(keep);
for k = 1:nMod
    Crow{k} = conventionalRxnRows(mods(k).model, rxnSet);
end
nRxn = numel(rxnSet);
fprintf('%d conventional reactions in every model\n', nRxn);

% compartment (majority of the metabolites, as Step 2) and subsystem, from ecYeastGEM
Cec = conventionalRxnRows(ecModel, rxnSet);
[~, firstCol] = max(Cec ~= 0, [], 2);
isProtMet = startsWith(ecModel.mets, 'prot_');
rxnComp = repmat({''}, nRxn, 1);  rxnSub = repmat({''}, nRxn, 1);
for i = 1:nRxn
    j = firstCol(i);
    mm = find(ecModel.S(:, j) & ~isProtMet);
    if isfield(ecModel, 'metComps') && ~isempty(mm)
        rxnComp{i} = ecModel.comps{mode(ecModel.metComps(mm))};
    end
    if isfield(ecModel, 'subSystems') && ~isempty(ecModel.subSystems{j})
        ss = ecModel.subSystems{j};
        if iscell(ss), ss = ss{1}; end
        if ischar(ss) || isstring(ss), rxnSub{i} = char(ss); end
    end
end

%% Conditions
condLabels = arrayfun(@(D) sprintf('D%.2f', D), cfg.s02_D, 'UniformOutput', false);
condD      = cfg.s02_D;
if cfg.s02_batch, condLabels{end+1} = 'batch'; condD(end+1) = NaN; end
nCond = numel(condLabels);

%% Parallel workers
if cfg.s02_parallel
    if isempty(gcp('nocreate')), parpool; end
    solverName = cfg.s02_solver;
    feasTolC   = getCobraSolverParams('LP', 'feasTol');
    spmd
        changeCobraSolver(solverName, 'LP', 0);
        changeCobraSolverParams('LP', 'feasTol', feasTolC);
    end
end

%% FVA per model and condition
vMinAll = nan(nRxn, nMod, nCond);
vMaxAll = nan(nRxn, nMod, nCond);
ctx     = nan(nMod, nCond, 5);         % mu, glucose, ethanol, O2, enzyme mass / P_tot
fvaOpts = struct('parallel', cfg.s02_parallel, 'logFile', cfg.s02_logFile, 'heartbeat', 500);
tAll = tic;
for k = 1:nMod
    for c = 1:nCond
        if isnumeric(cfg.s02_glucose) && ~isnan(condD(c)), glcSpec = cfg.s02_glucose(c); else, glcSpec = cfg.s02_glucose; end
        key = jsonencode(struct('kcats', cfg.kcats, 'model', mods(k).name, 'tag', mods(k).tag, ...
            'cond', condLabels{c}, 'D', condD(c), 'glc', glcSpec, 'batchGlc', cfg.s02_batchGlucose, ...
            'tol', cfg.s02_optTol, 'Ptot', opts.Ptot, 'nRxn', nRxn));
        cacheFile = fullfile(cfg.s02_cacheDir, sprintf('%s_%s_%s.mat', cfg.kcats, mods(k).name, condLabels{c}));
        fprintf('[%6.0f s] %s, %s\n', toc(tAll), mods(k).name, condLabels{c});
        if cfg.s02_useCache && isfile(cacheFile)
            Cc = load(cacheFile);
            if isfield(Cc, 'key') && strcmp(Cc.key, key)
                vMinAll(:, k, c) = Cc.vMin;  vMaxAll(:, k, c) = Cc.vMax;  ctx(k, c, :) = Cc.ctxRow;
                fprintf('           from cache\n');
                continue;
            end
        end

        [m, ok] = pinCondition(mods(k).model, opts, condD(c), glcSpec, cfg);
        ctxRow = nan(1, 5);
        if ok
            ctxRow = contextRow(m, opts);
            [vMin, vMax] = netFluxRange(m, Crow{k}, fvaOpts);
        else
            fprintf('           infeasible: skipped\n');
            vMin = nan(nRxn, 1);  vMax = nan(nRxn, 1);
        end
        vMinAll(:, k, c) = vMin;  vMaxAll(:, k, c) = vMax;  ctx(k, c, :) = ctxRow;
        save(cacheFile, 'key', 'vMin', 'vMax', 'ctxRow');
    end
end

%% Analysis
rangeAll = vMaxAll - vMinAll;
zeroAll  = abs(vMinAll) < cfg.s02_zeroTol & abs(vMaxAll) < cfg.s02_zeroTol;
varAll   = rangeAll > cfg.s02_zeroTol;

binNames = {'increase', 'newly variable', 'no change', 'reduced 0-25%', 'reduced 25-50%', ...
            'reduced 50-75%', 'reduced 75-100%'};
summRows = {};  binRows = {};  compRows = {};  subRows = {};
binPct = nan(nMod, nCond, numel(binNames));
for c = 1:nCond
    rRef = rangeAll(:, iRef, c);
    for k = 1:nMod
        r = rangeAll(:, k, c);
        okR = ~isnan(r);
        v = varAll(:, k, c) & okR;
        nZero = nnz(zeroAll(:, k, c));
        nVar  = nnz(v);
        rv = r(v);
        medR  = median(rv(isfinite(rv)));
        fFull = nnz(rv >= cfg.s02_fullRange) / max(nVar, 1);
        pRS = NaN;
        if k ~= iRef && nVar > 0 && any(varAll(:, iRef, c))
            a = r(v & isfinite(r));
            bR = rRef(varAll(:, iRef, c) & isfinite(rRef));
            pRS = rankSumP(a, bR);
        end
        summRows(end+1, :) = {modelNames{k}, condLabels{c}, ctx(k,c,1), ctx(k,c,2), ctx(k,c,3), ...
            ctx(k,c,4), ctx(k,c,5), nnz(okR), nZero, nnz(okR) - nZero - nVar, nVar, medR, fFull, pRS}; %#ok<SAGROW>

        if k == iRef, continue; end
        [binIdx, rel] = changeBins(r, rRef, cfg.s02_zeroTol, cfg.s02_changeTol);
        counts = accumarray(binIdx(binIdx > 0), 1, [numel(binNames) 1])';
        nCmp = sum(counts);
        binPct(k, c, :) = 100 * counts / max(nCmp, 1);
        binRows(end+1, :) = [{modelNames{k}, condLabels{c}, nCmp}, num2cell(counts), ...
            num2cell(squeeze(binPct(k, c, :))')]; %#ok<SAGROW>

        % by compartment and by subsystem: compared reactions, % reduced,
        % % increased, median relative change
        for grp = 1:2
            if grp == 1, lab = rxnComp; else, lab = rxnSub; end
            [ug, ~, gi] = unique(lab);
            for g = 1:numel(ug)
                sel = gi == g & binIdx > 0;
                if ~any(sel), continue; end
                red = nnz(sel & binIdx >= 4);  inc = nnz(sel & binIdx <= 2);
                row = {modelNames{k}, condLabels{c}, ug{g}, nnz(sel), 100*red/nnz(sel), ...
                       100*inc/nnz(sel), median(rel(sel & isfinite(rel)))};
                if grp == 1, compRows(end+1, :) = row; else, subRows(end+1, :) = row; end %#ok<SAGROW>
            end
        end
    end
end

summaryTbl = cell2table(summRows, 'VariableNames', {'model','condition','mu','glucose', ...
    'ethanol','oxygen','massPerPtot','nRxn','nZero','nFixed','nVariable','medianRange', ...
    'fracComplete','pRankSumVsRef'});
binTbl = cell2table(binRows, 'VariableNames', [{'model','condition','nCompared'}, ...
    matlab.lang.makeValidName(strcat('n_', binNames)), matlab.lang.makeValidName(strcat('pct_', binNames))]);
compTbl = cell2table(compRows, 'VariableNames', {'model','condition','compartment','nCompared', ...
    'pctReduced','pctIncreased','medianRelChange'});
subTbl  = cell2table(subRows,  'VariableNames', {'model','condition','subsystem','nCompared', ...
    'pctReduced','pctIncreased','medianRelChange'});

% long table of ranges
[ri, mi, ci] = ndgrid(1:nRxn, 1:nMod, 1:nCond);
rangeTbl = table(rxnSet(ri(:)), rxnComp(ri(:)), rxnSub(ri(:)), modelNames(mi(:))', ...
    condLabels(ci(:))', vMinAll(:), vMaxAll(:), rangeAll(:), 'VariableNames', ...
    {'reaction','compartment','subsystem','model','condition','minFlux','maxFlux','range'});

writetable(summaryTbl, resultFile(cfg, 'sim02_fva_summary.csv'));
writetable(binTbl,     resultFile(cfg, 'sim02_fva_change_bins.csv'));
writetable(compTbl,    resultFile(cfg, 'sim02_fva_by_compartment.csv'));
writetable(subTbl,     resultFile(cfg, 'sim02_fva_by_subsystem.csv'));
writetable(rangeTbl,   resultFile(cfg, 'sim02_fva_ranges.csv'));
disp(summaryTbl);

%% Figures
% 1. cumulative distribution of variability ranges (Sanchez Fig 5B)
fig1 = figure('Name', 'Sim 2: flux variability CDF');
tl1  = tiledlayout(1, nCond, 'TileSpacing', 'compact', 'Padding', 'compact');
title(tl1, 'Flux variability (cumulative distribution of variable reactions)');
for c = 1:nCond
    nexttile; hold on;
    for k = 1:nMod
        rv = rangeAll(varAll(:, k, c) & isfinite(rangeAll(:, k, c)), k, c);
        if isempty(rv), continue; end
        rv = sort(rv);
        stairs(rv, (1:numel(rv))' / numel(rv), 'LineWidth', 2, ...
            'DisplayName', sprintf('%s (median %.3g)', modelNames{k}, median(rv)));
    end
    set(gca, 'XScale', 'log'); xlim([1e-7 1e4]); ylim([0 1]);
    xlabel('variability range (mmol gDW^{-1} h^{-1})'); ylabel('cumulative fraction');
    title(condLabels{c}); grid on; box on;
    legend('Location', 'northwest', 'FontSize', 7, 'Interpreter', 'none');
end
saveas(fig1, resultFile(cfg, 'sim02_fva_cdf.png'));

% 2. change of variability vs the reference, binned (Sanchez Fig 3C)
others = setdiff(1:nMod, iRef, 'stable');
fig2 = figure('Name', 'Sim 2: change of variability');
tl2  = tiledlayout(1, max(numel(others), 1), 'TileSpacing', 'compact', 'Padding', 'compact');
title(tl2, sprintf('Change of flux variability relative to %s', cfg.s02_reference));
for q = others
    nexttile;
    bar(categorical(condLabels, condLabels), reshape(binPct(q, :, :), nCond, []), 'stacked');
    ylabel('% of compared reactions'); ylim([0 100]);
    title(modelNames{q}, 'Interpreter', 'none'); grid on; box on;
    if q == others(1), legend(binNames, 'Location', 'eastoutside', 'FontSize', 7); end
end
saveas(fig2, resultFile(cfg, 'sim02_fva_change_bins.png'));

% 3. % of reactions with reduced variability, by compartment
if ~isempty(compTbl)
    colLab = strcat(compTbl.model, ' | ', compTbl.condition);
    [uCol, ~, jc] = unique(colLab, 'stable');
    [uComp, ~, ic] = unique(compTbl.compartment);
    Mred = nan(numel(uComp), numel(uCol));
    Mred(sub2ind(size(Mred), ic, jc)) = compTbl.pctReduced;
    fig3 = figure('Name', 'Sim 2: reduced variability by compartment');
    imagesc(Mred, [0 100]); cb = colorbar; cb.Label.String = '% reactions with reduced range';
    set(gca, 'YTick', 1:numel(uComp), 'YTickLabel', uComp, 'XTick', 1:numel(uCol), ...
        'XTickLabel', uCol, 'XTickLabelRotation', 45, 'TickLabelInterpreter', 'none');
    title(sprintf('Reduced flux variability vs %s, by reaction compartment', cfg.s02_reference));
    saveas(fig3, resultFile(cfg, 'sim02_fva_by_compartment.png'));
end

fprintf('\nSim 2 complete -> %s\n', cfg.outDir);
toc

%% Local functions
function [m, ok] = pinCondition(model, opts, D, glcSpec, cfg)
% Medium of the glucose chemostat; chemostat (D given): mu = D and glucose
% uptake at the model's minimum ('ownMin') or at glcSpec; batch (D = NaN):
% glucose uptake <= cfg.s02_batchGlucose and mu at its maximum. Relative band
% cfg.s02_optTol on the pinned quantities.
    m = glucoseChemostatModel(model, opts);
    iBio = find(strcmp(m.rxns, opts.rxnBiomass), 1);
    iGlc = find(strcmp(m.rxns, opts.rxnGlc), 1);
    tol = cfg.s02_optTol;
    ok = true;
    if isnan(D)
        m.lb(iGlc) = -cfg.s02_batchGlucose;
        mm = m; mm.c(:) = 0; mm.c(iBio) = 1;
        sB = optimizeCbModel(mm, 'max');
        if sB.stat ~= 1 || ~(sB.f > 0), ok = false; return; end
        m.lb(iBio) = sB.f * (1 - tol);  m.ub(iBio) = sB.f;
    else
        if ischar(glcSpec) || isstring(glcSpec)
            g = minGlucoseUptake(m, D, opts);
            if ~isfinite(g), ok = false; return; end
            m.lb(iGlc) = -g * (1 + tol);  m.ub(iGlc) = -g;
        else
            m.lb(iGlc) = -glcSpec * (1 + tol);  m.ub(iGlc) = -glcSpec * (1 - tol);
        end
        m.lb(iBio) = D;  m.ub(iBio) = D * (1 + tol);
    end
end

function row = contextRow(m, opts)
% mu, glucose uptake, ethanol, O2 uptake, enzyme mass / P_tot at one feasible point
    row = nan(1, 5);
    mm = m; mm.c(:) = 0; mm.c(strcmp(mm.rxns, opts.rxnBiomass)) = 1;
    s = optimizeCbModel(mm, 'max');
    if s.stat ~= 1, return; end
    x = s.x;
    row(1) = s.f;
    row(2) = -x(strcmp(m.rxns, opts.rxnGlc));
    row(3) =  x(strcmp(m.rxns, opts.rxnEtOH));
    row(4) = -x(strcmp(m.rxns, opts.rxnO2));
    iPool = find(strcmp(m.rxns, 'prot_pool_exchange'), 1);
    if isfield(m, 'phiPools')
        cp = compartmentProtein(m, x);
        row(5) = cp.enzymeTotal / abs(m.lb(iPool));
    elseif ~isempty(iPool)
        row(5) = abs(x(iPool)) / abs(m.lb(iPool));
    end
end

function [bin, rel] = changeBins(r, rRef, zTol, cTol)
% 1 increase, 2 newly variable, 3 no change, 4-7 reduced 0-25/25-50/50-75/75-100 %;
% 0 = not compared (NaN, or zero-range in both)
    bin = zeros(size(r));
    rel = (r - rRef) ./ rRef;
    refVar = rRef > zTol;
    okv = ~isnan(r) & ~isnan(rRef);
    bin(okv & ~refVar & r > zTol) = 2;
    c = okv & refVar;
    bin(c & rel > cTol) = 1;
    bin(c & abs(rel) <= cTol) = 3;
    red = -rel;
    bin(c & red > cTol & red <= 0.25) = 4;
    bin(c & red > 0.25 & red <= 0.50) = 5;
    bin(c & red > 0.50 & red <= 0.75) = 6;
    bin(c & red > 0.75) = 7;
    rel(~c) = NaN;
end

function p = rankSumP(x, y)
% Two-sided Wilcoxon rank-sum test, normal approximation with tie and
% continuity correction (no Statistics Toolbox needed).
    x = x(:); y = y(:);
    nx = numel(x); ny = numel(y); n = nx + ny;
    if nx == 0 || ny == 0, p = NaN; return; end
    [zs, ord] = sort([x; y]);
    rk = zeros(n, 1); tieSum = 0; i = 1;
    while i <= n
        j = i;
        while j < n && zs(j+1) == zs(i), j = j + 1; end
        rk(ord(i:j)) = (i + j) / 2;
        t = j - i + 1; tieSum = tieSum + (t^3 - t);
        i = j + 1;
    end
    W  = sum(rk(1:nx));
    mu = nx * (n + 1) / 2;
    sg = sqrt(nx * ny / 12 * ((n + 1) - tieSum / (n * (n - 1))));
    if sg == 0, p = 1; return; end
    z = (W - mu - 0.5 * sign(W - mu)) / sg;
    p = erfc(abs(z) / sqrt(2));
end
