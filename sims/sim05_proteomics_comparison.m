%% sim05_proteomics_comparison.m
% Sim 5: model predictions against absolute, compartment-resolved yeast
% proteomics. PARTS 1 and 2: one reference condition for batch and one for
% chemostat. PARTS 3 and 4: all conditions.
%
% Data (cfg.pv_dataDir = data/protein_database, four files; Lu et al. 2026, not
% redistributed, see data/README.md):
%   compartment_annotation_refine.csv            compartment, gene (one row per pair)
%   physiology_collection_v2.csv                 one row per sample (DBID P1, P2, ...):
%                                                growth_mode, condition_unique, dilution_rate, ...
%   mass_fraction_combine_v2.csv                 gene x sample (P1 ...): protein mass,
%                                                g gDW^-1 (cfg.pv_massScale converts to mg gDW^-1)
%   ProMassRatio_across_compartment_combine.csv  compartment x sample: protein mass ratio
%
% Reference conditions (replicates averaged, missing values ignored):
%   batch      cfg.pv_refBatch: a condition_unique name (default 'Glucose_phase')
%              or a list of DBIDs
%   chemostat  cfg.pv_refChemo: 'auto' = chemostat samples (glucose-limited if
%              that is recorded) with the dilution rate closest to cfg.pv_chemoD;
%              or a condition_unique name; or a list of DBIDs
%
% Simulations, per model in cfg.pv_models (ecYeastGEM<kcats>, and the
% compartment model versions ecYeastGEMComp_<kcats>_<version>):
%   batch      minimal medium, glucose uptake
%              cfg.pv_batchGlucose, P_tot = opts.Ptot, maximal growth; then
%              (cfg.pv_minEtot) minimal E_tot at that growth, so the enzyme
%              usage is not an arbitrary optimal vertex
%   chemostat  as Sim 1: glucose chemostat
%              (glucoseChemostatModel), growth = dilution rate of the reference,
%              minimal glucose uptake, uptake fixed to +-opts.uptakeTol, minimal E_tot
%
% PART 1  enzymes: predicted usage per gene (sum of |v(usage_prot_*)| over all
%         compartment copies, UniProt -> gene from model.ec) against the
%         measured mass of the same gene. Per model and condition: number of
%         measured model enzymes, number predicted in use, Pearson r of log10
%         values and Spearman rho (both > 0), Spearman rho with the unused
%         enzymes included (predicted 0).
% PART 2  compartment pools: data compartments are mapped to model
%         compartments (cfg.pv_compMap, first matching pattern; unmatched
%         compartments are left out and listed) and through phiPools.members to
%         the pools. Measured per pool:
%           ratio   sum of ProMassRatio over the pool's compartments
%           mass    measured mass of the model's enzymes in the pool (gene
%                   masses, annotation; a gene in several pools is split
%                   equally among them)
%         Model per pool: calibrated bound B_p, the mass it allows B_p / phi_p,
%         and the simulated pool mass E_p of every compartment model.
%         Pearson r (log10) and Spearman rho over the pools (few points).
% PART 3  enzymes in all conditions: the PART 1 comparison in every condition
%         kept by the rules of Sim 7 PART 3 / Sim 6 PART 1 (pvConditionList,
%         cfg.s05_condRules; skipped conditions are listed with the reason),
%         each against its own proteomics. Batch: glucose uptake fixed at the
%         condition's measured |qGlucose| (cfg.pv_batchGlucose if none);
%         chemostat: at the condition's dilution rate. Conditions with the
%         same setting share one simulation, so they have the same predicted
%         enzyme masses (the model has no representation of stress).
% PART 4  each enzyme across conditions: per model and enzyme, Spearman rho
%         of the predicted against the measured mass over the conditions where
%         the enzyme was measured (predicted 0 included), and Pearson r of
%         log10 values (both > 0). NaN for fewer than 3 conditions, or when the
%         predicted (or measured) mass is the same in all of them.
%
% Outputs (results/sim05, names start with cfg.kcats, resultFile):
%   <kcats>_sim05_genes_<batch|chemostat>.csv   measured and predicted per gene
%   <kcats>_sim05_gene_correlations.csv
%   <kcats>_sim05_compartment_map.csv           data compartment -> model compartment -> pool
%   <kcats>_sim05_pools.csv                     measured and model values per pool
%   <kcats>_sim05_pool_correlations.csv
%   <kcats>_sim05_genes.png, <kcats>_sim05_pools.png
%   <kcats>_sim05_conditions.csv                 PART 3: all conditions, kept or skipped (reason)
%   <kcats>_sim05_gene_correlations_all.csv      PART 3: per condition and model
%   <kcats>_sim05_enzymes_across_conditions.csv  PART 4: per model and enzyme
%   <kcats>_sim05_genes_all_conditions.png       PART 3
%   <kcats>_sim05_enzymes_across_conditions.png  PART 4
%
% Inputs:   models/ecYeastGEM_<kcats>.mat, models/ecYeastGEMComp_<kcats>_<version>.mat,
%           data/protein_database/*.csv
% Paper:    Figure 4 (figures/figure4_proteomics.R reads <kcats>_sim05_gene_correlations_all.csv)
%           and Figure S4 (figures/figureS4_pool_masses.R reads <kcats>_sim05_pools.csv)
% Requires: setup.m (solver), config, loadCompModel, chemostatOptions,
%           glucoseChemostatModel, resultFile, pvConditionList (with pvPhysValues,
%           pvPhysCol, pvText, pvNum).

clc; clear
addpath(fileparts(fileparts(mfilename('fullpath'))));   % repository root (config.m)
repo = config();

s = settings;
s.matlab.appearance.figure.GraphicsTheme.TemporaryValue = "light";

tStart = tic;

%% Configuration
cfg.kcats     = 'relaxed';                              % 'unrelaxed' | 'relaxed'
cfg.modelTag  = cfg.kcats;                                % output names (resultFile)
cfg.pv_models = {'ecYeastGEM', 'uncalibrated', 'calibrated'};   % 'ecYeastGEM' = ecYeastGEM<kcats>

cfg.pv_dataDir = repo.proteomics;                         % folder with the four files
cfg.pv_files   = struct('annotation', 'compartment_annotation_refine.csv', ...
                        'physiology', 'physiology_collection_v2.csv', ...
                        'mass',       'mass_fraction_combine_v2.csv', ...
                        'compRatio',  'ProMassRatio_across_compartment_combine.csv');

cfg.pv_refBatch     = 'Glucose_phase';   % condition_unique, or DBIDs, e.g. {'P1','P2','P3'}
cfg.pv_refChemo     = 'REF';             % 'auto', a condition_unique, or DBIDs
cfg.pv_chemoD       = 0.1;               % h^-1, target dilution rate for 'auto'
cfg.pv_batchGlucose = 10;                % mmol gDW^-1 h^-1, batch glucose uptake
cfg.pv_minEtot      = true;              % batch: minimal E_tot at maximal growth
cfg.pv_massScale    = 1000;              % data g gDW^-1 -> mg gDW^-1 (model units)
cfg.pv_excludeProt  = {'standard'};      % GECKO pseudo-enzymes left out (prot_standard)

% Data compartment -> model compartment (regular expressions, case-insensitive,
% first match wins; no match = left out). Model compartments are then grouped
% into pools by phiPools.members (e.g. ce, g, p -> c with the 'group' strategy).
cfg.pv_compMap = { ...
    'mitochondri',                                            'm'
    'endoplasmic reticulum|\<ER\>',                           'er'
    'vacuol',                                                 'v'
    'lipid',                                                  'lp'
    'nucle|chromatin',                                        'n'
    'peroxisom',                                              'p'
    'golgi',                                                  'g'
    'cell periphery|plasma membrane|cell wall|cell envelope', 'ce'
    'extracellular',                                          'e'
    'cytoplasm|cytosol',                                      'c'};

% PARTS 3 and 4: which conditions are simulated (as Sim 7 PART 3 and Sim 6 PART 1)
cfg.pv_physCols   = struct('glucose', 'qGlucose');          % physiology file: batch glucose uptake

cfg.s05_condRules = struct( ...
    'skipPattern', ['diauxic|stationary|ethanol|maltose|oleate|fructose|sucrose|trehalose|lactate|' ...
                    'acetate|pryuvate|pyruvate|glycerol|galactose|raffinose|N_limit|_N\d|_P\d|' ...
                    'anaerobic|- O2|antimycin|cycloheximide|Rich'], ...   % condition_unique, regexpi: not growth on glucose
    'nitrogenCol',      'Nitrogen_source', ...
    'nitrogenPattern',  'NH4|ammonium', ...                 % nitrogen source simulated
    'limitationCol',    'limiting_nutrient', ...
    'carbonLimPattern', '^C$|gluc|carbon');                     % chemostat limitation simulated

opts = chemostatOptions();               % glucose chemostat medium and reaction IDs
opts.Ptot = 125;                         % mg gDW^-1

cfg.outDir = fullfile(repo.results, 'sim05');
if ~exist(cfg.outDir, 'dir'), mkdir(cfg.outDir); end

%% Load data
fprintf('\n--- Data ---\n');
fD    = @(k) fullfile(cfg.pv_dataDir, cfg.pv_files.(k));
annot = readDelimited(fD('annotation'));
phys  = readDelimited(fD('physiology'));
massT = readDelimited(fD('mass'));
ratT  = readDelimited(fD('compRatio'));

% gene masses: gene x sample
mGenes = strtrim(txt(massT{:, 1}));
mCols  = massT.Properties.VariableNames(2:end);
Mmass  = zeros(numel(mGenes), numel(mCols));
for j = 1:numel(mCols), Mmass(:, j) = num(massT{:, j + 1}); end
[mGenes, iu] = unique(mGenes, 'stable');
if numel(iu) < size(Mmass, 1), warning('Duplicate genes in %s: first row kept.', cfg.pv_files.mass); end
Mmass = Mmass(iu, :);

% compartment mass ratios: compartment x sample
rComps = strtrim(txt(ratT{:, 1}));
rCols  = ratT.Properties.VariableNames(2:end);
Mrat   = zeros(numel(rComps), numel(rCols));
for j = 1:numel(rCols), Mrat(:, j) = num(ratT{:, j + 1}); end

% annotation: compartment, gene
aComp = strtrim(txt(annot{:, 1}));
aGene = strtrim(txt(annot{:, 2}));
fprintf('  %d genes x %d samples (masses), %d compartments (ratios), %d gene-compartment pairs\n', ...
    numel(mGenes), numel(mCols), numel(rComps), numel(aGene));

% reference samples
[idB, labB, ~] = selectSamples(phys, cfg.pv_refBatch, cfg.pv_chemoD);
[idC, labC, Dchemo] = selectSamples(phys, cfg.pv_refChemo, cfg.pv_chemoD);
ref = struct('name', {'batch', 'chemostat'}, 'ids', {idB, idC}, 'label', {labB, labC});
for r = 1:2
    if isempty(ref(r).ids)
        fprintf('  %-9s reference: none found\n', ref(r).name);
        continue;
    end
    cM = ismember(mCols, ref(r).ids);  cR = ismember(rCols, ref(r).ids);
    ref(r).mass  = mean(Mmass(:, cM), 2, 'omitnan') * cfg.pv_massScale;   % mg gDW^-1
    ref(r).ratio = mean(Mrat(:, cR), 2, 'omitnan');
    fprintf('  %-9s reference: %s (%s); %d genes measured; sum over genes %.3g (file units), ', ...
        ref(r).name, ref(r).label, strjoin(ref(r).ids(:)', ','), nnz(ref(r).mass > 0), ...
        sum(ref(r).mass, 'omitnan') / cfg.pv_massScale);
    fprintf('sum of compartment ratios %.3g\n', sum(ref(r).ratio, 'omitnan'));
end
if isfinite(Dchemo), fprintf('  chemostat simulated at D = %.4f h^-1\n', Dchemo); end
fprintf('  [%5.0f s]\n', toc(tStart));

%% Load models and simulate
fprintf('\n--- Models ---\n');
nMod = numel(cfg.pv_models);
mods = struct('name', {}, 'label', {}, 'model', {}, 'x', {});
for k = 1:nMod
    nm = cfg.pv_models{k};
    try
        if strcmp(nm, 'ecYeastGEM')
            m = loadGecko(['ecYeastGEM_' cfg.kcats]);  lab = ['ecYeastGEM' cfg.kcats];
        else
            m = loadCompModel(nm, [], cfg.kcats);   lab = [nm upper(cfg.kcats(1)) cfg.kcats(2:end)];
        end
    catch ME
        fprintf('  %s: skipped (%s)\n', nm, ME.message);
        continue;
    end
    if ~isfield(m, 'ec') || ~all(isfield(m.ec, {'enzymes', 'genes'}))
        fprintf('  %s: skipped (no model.ec.enzymes / ec.genes)\n', nm);
        continue;
    end
    xs = cell(1, 2);  mu = nan(1, 2);
    [xs{1}, mu(1)] = batchSolution(m, cfg.pv_batchGlucose, cfg.pv_minEtot, opts);
    if isfinite(Dchemo)
        xs{2} = chemostatSolution(m, Dchemo, opts);
        if ~isempty(xs{2}), mu(2) = Dchemo; end
    end
    fprintf('  %-24s batch mu = %.4f%s, chemostat %s\n', lab, mu(1), repmat(' (infeasible)', 1, double(isempty(xs{1}))), ...
        ternary(isempty(xs{2}), 'infeasible or not run', sprintf('D = %.4f', Dchemo)));
    mods(end+1) = struct('name', nm, 'label', lab, 'model', m, 'x', {xs}); %#ok<SAGROW>
end
nMod = numel(mods);
if nMod == 0, error('No model loaded.'); end
fprintf('  [%5.0f s]\n', toc(tStart));

% pools (from the first compartment model)
iComp = find(arrayfun(@(q) isfield(q.model, 'phiPools'), mods), 1);
if ~isempty(iComp)
    P      = mods(iComp).model.phiPools;
    pNames = P.names(:);
    nPool  = numel(pNames);
    poolOfComp = @(c) find(cellfun(@(mem) any(strcmp(mem, c)), P.members), 1);
end

%% PART 1: enzymes, predicted usage vs measured mass per gene
fprintf('\n--- PART 1: enzyme usage per gene ---\n');
corrRows = cell(0, 9);
geneRes  = cell(nMod, 2);                 % per model and condition: genes, measured, predicted, pool
for r = 1:2
    if ~isfield(ref(r), 'mass') || isempty(ref(r).mass), continue; end
    T = table();
    for k = 1:nMod
        x = mods(k).x{r};
        if isempty(x), continue; end
        [G, U, pIdx] = usageByGene(mods(k).model, x, cfg.pv_excludeProt);
        allG = unique(mods(k).model.ec.genes(:));          % every enzyme of the model
        [tf, loc] = ismember(allG, mGenes);
        meas = nan(numel(allG), 1);  meas(tf) = ref(r).mass(loc(tf));
        [tfU, locU] = ismember(allG, G);
        pred = zeros(numel(allG), 1);  pred(tfU) = U(locU(tfU));
        pool = zeros(numel(allG), 1);  pool(tfU) = pIdx(locU(tfU));
        hasM = isfinite(meas) & meas > 0;
        used = hasM & pred > 1e-9;
        rL   = pearsonLog(meas(used), pred(used));
        rhoU = spearmanRho(meas(used), pred(used));
        rhoA = spearmanRho(meas(hasM), pred(hasM));
        corrRows(end+1, :) = {mods(k).label, ref(r).name, ref(r).label, nnz(hasM), nnz(used), ...
            rL, rhoU, rhoA, sum(pred)}; %#ok<SAGROW>
        fprintf(['  %-9s %-24s measured %4d, in use %4d: Pearson(log10) %6.3f, Spearman %6.3f ' ...
                 '(with unused: %6.3f); predicted enzyme mass %.1f mg gDW^-1\n'], ref(r).name, ...
            mods(k).label, nnz(hasM), nnz(used), rL, rhoU, rhoA, sum(pred));
        geneRes{k, r} = struct('genes', {allG}, 'meas', meas, 'pred', pred, 'pool', pool);
        if isempty(T)
            T = table(allG, meas, 'VariableNames', {'gene', 'measured'});
        end
        [~, ia] = ismember(T.gene, allG);
        col = nan(height(T), 1);  col(ia > 0) = pred(ia(ia > 0));
        T.(matlab.lang.makeValidName(['pred_' mods(k).label])) = col;
    end
    if ~isempty(T), writetable(T, resultFile(cfg, sprintf('sim05_genes_%s.csv', ref(r).name))); end
end
corrTbl = cell2table(corrRows, 'VariableNames', {'model', 'condition', 'reference', 'nMeasured', ...
    'nInUse', 'pearsonLog10', 'spearman', 'spearmanWithUnused', 'predictedMass'});
writetable(corrTbl, resultFile(cfg, 'sim05_gene_correlations.csv'));

%% PART 2: compartment pools
if ~isempty(iComp)
    fprintf('\n--- PART 2: compartment pools ---\n');
    % data compartment -> model compartment -> pool
    allDataComps = unique([rComps; aComp], 'stable');
    mapRows = cell(numel(allDataComps), 4);
    dc2pool = containers.Map('KeyType', 'char', 'ValueType', 'double');
    for i = 1:numel(allDataComps)
        mc = mapCompartment(allDataComps{i}, cfg.pv_compMap);
        p  = 0;
        if ~isempty(mc), pp = poolOfComp(mc); if ~isempty(pp), p = pp; end, end
        dc2pool(allDataComps{i}) = p;
        rb = NaN;  ir = find(strcmp(rComps, allDataComps{i}), 1);
        if ~isempty(ir) && isfield(ref(1), 'ratio') && ~isempty(ref(1).ratio), rb = ref(1).ratio(ir); end
        if p > 0, pn = pNames{p}; else, pn = ''; end
        mapRows(i, :) = {allDataComps{i}, mc, pn, rb};
    end
    mapTbl = cell2table(mapRows, 'VariableNames', {'dataCompartment', 'modelCompartment', 'pool', 'ratioBatchRef'});
    writetable(mapTbl, resultFile(cfg, 'sim05_compartment_map.csv'));
    unm = mapTbl(strcmp(mapTbl.pool, ''), :);
    fprintf('  %d data compartments, %d mapped to a pool; left out: %s\n', height(mapTbl), ...
        height(mapTbl) - height(unm), strjoin(unm.dataCompartment', ', '));
    if any(isfinite(unm.ratioBatchRef))
        fprintf('  ratio left out in the batch reference: %.3g of %.3g\n', ...
            sum(unm.ratioBatchRef, 'omitnan'), sum(mapTbl.ratioBatchRef, 'omitnan'));
    end

    % measured per pool: (i) ratio, (ii) mass of the model's enzymes
    modelGenes = arrayfun(@(q) q.model.ec.genes(:), mods, 'UniformOutput', false);
    modelGenes = unique(vertcat(modelGenes{:}));
    gPools = cell(numel(modelGenes), 1);                      % pools of each model gene (annotation)
    [tfA, locA] = ismember(aGene, modelGenes);
    for i = find(tfA)'
        p = dc2pool(aComp{i});
        if p > 0, gPools{locA(i)} = unique([gPools{locA(i)}, p]); end
    end
    measRatio = nan(nPool, 2);  measMass = nan(nPool, 2);
    for r = 1:2
        if ~isfield(ref(r), 'ratio') || isempty(ref(r).ratio), continue; end
        measRatio(:, r) = 0;
        for i = 1:numel(rComps)
            p = dc2pool(rComps{i});
            if p > 0 && isfinite(ref(r).ratio(i)), measRatio(p, r) = measRatio(p, r) + ref(r).ratio(i); end
        end
        measMass(:, r) = 0;
        [tfG, locG] = ismember(modelGenes, mGenes);
        for g = find(tfG)'
            mg = ref(r).mass(locG(g));
            if ~(mg > 0) || isempty(gPools{g}), continue; end
            measMass(gPools{g}, r) = measMass(gPools{g}, r) + mg / numel(gPools{g});
        end
    end

    % model per pool: calibrated B_p and B_p / phi_p; simulated E_p
    poolTbl = table(pNames, cellfun(@(m) strjoin(m(:)', '+'), P.members(:), 'UniformOutput', false), ...
        'VariableNames', {'pool', 'members'});
    poolTbl.measRatio_batch = measRatio(:, 1);  poolTbl.measRatio_chemostat = measRatio(:, 2);
    poolTbl.measMass_batch  = measMass(:, 1);   poolTbl.measMass_chemostat  = measMass(:, 2);
    series = struct('name', {}, 'values', {}, 'cond', {});
    iCal = find(strcmp({mods.name}, 'calibrated'), 1);
    if ~isempty(iCal)
        Pc  = mods(iCal).model.phiPools;
        phi = cellfun(@(n) Pc.phi.(n), pNames);
        B   = inf(nPool, 1);
        for p = 1:nPool, if isfield(Pc.poolBound, pNames{p}), B(p) = Pc.poolBound.(pNames{p}); end, end
        B(~isfinite(B)) = NaN;                                % unbounded pools left out
        poolTbl.phi = phi;  poolTbl.B_calibrated = B;  poolTbl.massAllowed_calibrated = B ./ phi;
        series(end+1) = struct('name', 'B_p (calibrated)', 'values', B, 'cond', 0);
        series(end+1) = struct('name', 'B_p / phi_p (calibrated)', 'values', B ./ phi, 'cond', 0);
    end
    condNames = {'batch', 'chemostat'};
    for k = 1:nMod
        if ~isfield(mods(k).model, 'phiPools'), continue; end
        [~, sIdx] = ismember(mods(k).model.phiPools.synthRxns(:), mods(k).model.rxns);
        for r = 1:2
            Ep = nan(nPool, 1);
            if ~isempty(mods(k).x{r}), Ep = mods(k).x{r}(sIdx); end
            nmE = sprintf('E_%s_%s', mods(k).label, condNames{r});
            poolTbl.(nmE) = Ep;
            series(end+1) = struct('name', sprintf('E_p %s', mods(k).label), 'values', Ep, 'cond', r); %#ok<SAGROW>
        end
    end
    writetable(poolTbl, resultFile(cfg, 'sim05_pools.csv'));
    disp(poolTbl);

    % correlations over pools
    pcRows = cell(0, 7);
    measNames = {'ratio', 'model-enzyme mass'};
    measVals  = {measRatio, measMass};
    for q = 1:numel(series)
        for r = 1:2
            if series(q).cond ~= 0 && series(q).cond ~= r, continue; end
            for mi = 1:2
                a = measVals{mi}(:, r);  b = series(q).values;
                ok = isfinite(a) & isfinite(b) & a > 0 & b > 0;
                pcRows(end+1, :) = {series(q).name, condNames{r}, measNames{mi}, nnz(ok), ...
                    pearsonLog(a(ok), b(ok)), spearmanRho(a(ok), b(ok)), strjoin(pNames(ok)', ',')}; %#ok<SAGROW>
            end
        end
    end
    pcTbl = cell2table(pcRows, 'VariableNames', {'model', 'condition', 'measured', 'nPools', ...
        'pearsonLog10', 'spearman', 'pools'});
    writetable(pcTbl, resultFile(cfg, 'sim05_pool_correlations.csv'));
    disp(pcTbl);
end

%% PART 3: enzymes in all conditions
% The PART 1 comparison in every kept condition, each against its own
% proteomics. Batch: glucose uptake fixed at the measured |qGlucose|
% (cfg.pv_batchGlucose if none); chemostat: at the condition's dilution rate.
% Conditions with the same setting share one simulation.
fprintf('\n--- PART 3: enzyme usage per gene, all conditions ---\n');
[Cn, condTbl] = pvConditionList(phys, mCols, cfg.s05_condRules, cfg.pv_physCols);
kept = find(cellfun(@isempty, {Cn.reason}));
nK   = numel(kept);
fprintf('  %d conditions, %d kept (%d batch, %d chemostat)\n', numel(Cn), nK, ...
    nnz(~[Cn(kept).isChemo]), nnz([Cn(kept).isChemo]));
for i = find(~cellfun(@isempty, {Cn.reason}))
    fprintf('  skipped %-32s %s\n', Cn(i).name, Cn(i).reason);
end

% simulation setting of each condition
setKey  = cell(nK, 1);  glcUsed = nan(nK, 1);
for j = 1:nK
    cj = Cn(kept(j));
    if cj.isChemo
        setKey{j} = sprintf('chemostat, D = %.6g', cj.D);
    else
        glcUsed(j) = cfg.pv_batchGlucose;
        if isfinite(cj.meas.glucose) && cj.meas.glucose ~= 0, glcUsed(j) = abs(cj.meas.glucose); end
        setKey{j} = sprintf('batch, glucose %.6g', glcUsed(j));
    end
end
[uKey, iFirst, jKey] = unique(setKey, 'stable');
nU = numel(uKey);
fprintf('  %d distinct simulation settings for the %d conditions\n', nU, nK);
condTbl.simulation = repmat({''}, height(condTbl), 1);
condTbl.simulation(kept) = setKey;
writetable(condTbl, resultFile(cfg, 'sim05_conditions.csv'));

% one simulation per setting and model: predicted mass per gene
allG3 = cell(nMod, 1);  predU = cell(nMod, 1);  muU = nan(nU, nMod);
for k = 1:nMod
    allG3{k} = unique(mods(k).model.ec.genes(:));          % every enzyme of the model
    predU{k} = nan(numel(allG3{k}), nU);
    for u = 1:nU
        cu = Cn(kept(iFirst(u)));
        if cu.isChemo
            x = chemostatSolution(mods(k).model, cu.D, opts);
            if ~isempty(x), muU(u, k) = cu.D; end
        else
            [x, muB] = batchSolution(mods(k).model, glcUsed(iFirst(u)), cfg.pv_minEtot, opts);
            if ~isempty(x), muU(u, k) = muB; end
        end
        if isempty(x), continue; end
        [G, U] = usageByGene(mods(k).model, x, cfg.pv_excludeProt);
        [tfU, locU] = ismember(allG3{k}, G);
        pu = zeros(numel(allG3{k}), 1);  pu(tfU) = U(locU(tfU));
        predU{k}(:, u) = pu;
    end
end
for u = 1:nU
    fprintf('  %-28s mu: %s\n', uKey{u}, strjoin(arrayfun(@(k) sprintf('%s %.4f', mods(k).label, ...
        muU(u, k)), 1:nMod, 'UniformOutput', false), ', '));
end
fprintf('  [%5.0f s]\n', toc(tStart));

% per condition and model: predicted vs measured (statistics as PART 1)
Meas3 = cell(nMod, 1);  Pred3 = cell(nMod, 1);              % gene x condition, for PART 4
for k = 1:nMod
    Meas3{k} = nan(numel(allG3{k}), nK);  Pred3{k} = nan(numel(allG3{k}), nK);
end
st3 = nan(nK, nMod, 3);                                     % Pearson(log10), Spearman, Spearman with unused
allRows = cell(0, 13);
for j = 1:nK
    cj    = Cn(kept(j));
    massJ = mean(Mmass(:, ismember(mCols, cj.ids)), 2, 'omitnan') * cfg.pv_massScale;   % mg gDW^-1
    for k = 1:nMod
        [tf, loc] = ismember(allG3{k}, mGenes);
        meas = nan(numel(allG3{k}), 1);  meas(tf) = massJ(loc(tf));
        pred = predU{k}(:, jKey(j));
        Meas3{k}(:, j) = meas;  Pred3{k}(:, j) = pred;
        hasM = isfinite(meas) & meas > 0;
        nUse = NaN;  predMass = NaN;
        if any(isfinite(pred))                              % simulation feasible
            used = hasM & pred > 1e-9;
            st3(j, k, 1) = pearsonLog(meas(used), pred(used));
            st3(j, k, 2) = spearmanRho(meas(used), pred(used));
            st3(j, k, 3) = spearmanRho(meas(hasM), pred(hasM));
            nUse = nnz(used);  predMass = sum(pred);
        end
        allRows(end+1, :) = {mods(k).label, cj.name, ternary(cj.isChemo, 'chemostat', 'batch'), cj.D, ...
            glcUsed(j), uKey{jKey(j)}, muU(jKey(j), k), nnz(hasM), nUse, st3(j, k, 1), st3(j, k, 2), ...
            st3(j, k, 3), predMass}; %#ok<SAGROW>
    end
    fprintf('  %-32s %-26s Spearman: %s\n', cj.name, uKey{jKey(j)}, strjoin(arrayfun(@(k) ...
        sprintf('%s %.3f', mods(k).label, st3(j, k, 2)), 1:nMod, 'UniformOutput', false), ', '));
end
allTbl = cell2table(allRows, 'VariableNames', {'model', 'condition', 'growthMode', 'D', 'glucoseUsed', ...
    'simulation', 'mu', 'nMeasured', 'nInUse', 'pearsonLog10', 'spearman', 'spearmanWithUnused', 'predictedMass'});
writetable(allTbl, resultFile(cfg, 'sim05_gene_correlations_all.csv'));
for k = 1:nMod
    fprintf('  %-24s over %d conditions: Spearman median %.3f (min %.3f, max %.3f), Pearson(log10) median %.3f\n', ...
        mods(k).label, nnz(isfinite(st3(:, k, 2))), median(st3(:, k, 2), 'omitnan'), min(st3(:, k, 2)), ...
        max(st3(:, k, 2)), median(st3(:, k, 1), 'omitnan'));
end

%% PART 4: each enzyme across conditions
% Per model and enzyme: does the predicted mass rise and fall with the measured
% mass across the conditions? Conditions = those where the enzyme was measured
% (> 0) and the simulation is feasible; predicted 0 (enzyme not used) is kept
% for Spearman rho. NaN for fewer than 3 conditions, or when the predicted or
% the measured mass is the same in all of them.
fprintf('\n--- PART 4: each enzyme across conditions ---\n');
acRho   = cell(nMod, 1);
acParts = cell(nMod, 1);
for k = 1:nMod
    nG3  = numel(allG3{k});
    rho  = nan(nG3, 1);  rLg = nan(nG3, 1);
    nC   = zeros(nG3, 1);  nIn = zeros(nG3, 1);  nDist = zeros(nG3, 1);
    for g = 1:nG3
        a  = Meas3{k}(g, :)';  b = Pred3{k}(g, :)';
        ok = isfinite(a) & a > 0 & isfinite(b);
        nC(g) = nnz(ok);
        if nC(g) == 0, continue; end
        nIn(g)   = nnz(ok & b > 1e-9);
        nDist(g) = numel(unique(b(ok)));
        if nC(g) >= 3 && nDist(g) > 1 && numel(unique(a(ok))) > 1
            rho(g) = spearmanRho(a(ok), b(ok));
        end
        inUse = ok & b > 1e-9;
        if nnz(inUse) >= 3 && numel(unique(b(inUse))) > 1 && numel(unique(a(inUse))) > 1
            rLg(g) = pearsonLog(a(inUse), b(inUse));
        end
    end
    acRho{k} = rho;
    sel = nC > 0;
    acParts{k} = table(repmat({mods(k).label}, nnz(sel), 1), allG3{k}(sel), nC(sel), nIn(sel), ...
        nDist(sel), rho(sel), rLg(sel), 'VariableNames', {'model', 'gene', 'nConditions', ...
        'nConditionsInUse', 'nDistinctPredicted', 'spearman', 'pearsonLog10'});
    v = rho(isfinite(rho));
    fprintf(['  %-24s %4d enzymes measured, %4d with a defined rho: median %.3f, %d positive (%.0f%%); ' ...
             '%d with the same predicted mass in all their conditions\n'], mods(k).label, nnz(sel), ...
        numel(v), median(v), nnz(v > 0), 100 * nnz(v > 0) / max(numel(v), 1), nnz(sel & nDist <= 1));
end
acTbl = vertcat(acParts{:});
writetable(acTbl, resultFile(cfg, 'sim05_enzymes_across_conditions.csv'));
fprintf('  [%5.0f s]\n', toc(tStart));

%% Figures
condNames = {'batch', 'chemostat'};
haveCond  = [isfield(ref(1), 'mass') && ~isempty(ref(1).mass), isfield(ref(2), 'mass') && ~isempty(ref(2).mass)];
cols  = find(haveCond);
doFig2 = ~isempty(iComp) && ~isempty(cols);

pcTbl2 = pcTbl;
pcTbl2(5:8,:) = [];

% 1. enzymes: measured vs predicted per gene (log10), one panel per model and condition
if ~isempty(cols)
    fig1 = figure('Name', 'Sim 5: enzymes per gene');
    tl1  = tiledlayout(nMod, numel(cols), 'TileSpacing', 'compact', 'Padding', 'compact');
    title(tl1, sprintf('Enzyme usage per gene: model vs measured (%s kcats); colour = pool', cfg.kcats));
    pc = lines(max(nPoolSafe(iComp, mods), 1));
    for k = 1:nMod
        for r = cols
            ax = nexttile(tl1);  hold(ax, 'on');
            g = geneRes{k, r};
            if isempty(g), axis(ax, 'off'); continue; end
            used = isfinite(g.meas) & g.meas > 0 & g.pred > 1e-9;
            xl = log10(g.meas(used));  yl = log10(g.pred(used));  pl = g.pool(used);
            if any(pl == 0)
                scatter(ax, xl(pl == 0), yl(pl == 0), 10, [0.5 0.5 0.5], 'filled', 'MarkerFaceAlpha', 0.5, ...
                    'DisplayName', 'no pool');
            end
            if ~isempty(iComp)
                for p = 1:nPool
                    sel = pl == p;
                    if any(sel)
                        scatter(ax, xl(sel), yl(sel), 12, pc(p, :), 'filled', 'MarkerFaceAlpha', 0.7, ...
                            'DisplayName', pNames{p});
                    end
                end
            end
            lim = [min([xl; yl]) max([xl; yl])];
            if all(isfinite(lim)) && diff(lim) > 0
                plot(ax, lim, lim, 'k:', 'HandleVisibility', 'off');
            end
            row = strcmp(corrTbl.model, mods(k).label) & strcmp(corrTbl.condition, condNames{r});
            title(ax, sprintf('%s, %s: n = %d, r = %.2f, \\rho = %.2f', ...
                mods(k).label, condNames{r}, corrTbl.nInUse(row), corrTbl.pearsonLog10(row), ...
                corrTbl.spearman(row)), 'FontSize', 8, 'Interpreter', 'tex');
            xlabel(ax, 'log_{10} measured (mg gDW^{-1})');
            ylabel(ax, 'log_{10} predicted (mg gDW^{-1})');
            grid(ax, 'on');  box(ax, 'on');
            if r == cols(1), legend(ax, 'Location', 'northwest', 'FontSize', 6, 'Interpreter', 'none'); end
        end
    end

    saveas(fig1, resultFile(cfg, 'sim05_genes.png'));
end

% 2. pools: measured vs model per pool (log10); rows = measured quantity, columns = condition
%    Model series in budget units: B_p (calibrated) and phi_p * E_p (the simulated
%    pool's share of the protein budget; equal to B_p when the pool is at its bound)
if doFig2
    fig2 = figure('Name', 'Sim 5: compartment pools');
    tl2  = tiledlayout(2, numel(cols), 'TileSpacing', 'compact', 'Padding', 'compact');
    title(tl2, sprintf('Compartment pools: model vs measured (%s kcats); dotted: y = x', cfg.kcats));
    mk   = {'o', 's', '^', 'v', 'd', 'p', 'h'};
    phiP = cellfun(@(n) P.phi.(n), pNames);               % phi_p as written into S
    for mi = 1:2
        for r = cols
            ax = nexttile(tl2);  hold(ax, 'on');
            a  = measVals{mi}(:, r);
            sq = find(arrayfun(@(q) (q.cond == 0 || q.cond == r) && ...
                      ~strcmp(q.name, 'B_p / phi_p (calibrated)'), series));
            vAll = [];
            for t = 1:numel(sq)
                b  = series(sq(t)).values;
                nm = series(sq(t)).name;
                if startsWith(nm, 'E_p ')                     % simulated pool mass -> its budget share
                    b  = phiP .* b;
                    nm = ['\phi_p E_p ' nm(5:end)];
                end
                ok = isfinite(a) & isfinite(b) & a > 0 & b > 0;
                if ~any(ok), continue; end
                % plot(ax, a(ok), b(ok), mk{1 + mod(t - 1, numel(mk))}, 'MarkerSize', 7, 'LineWidth', 1.2, ...
                %     'DisplayName', sprintf('%s (\\rho = %.2f, n = %d)', nm, spearmanRho(a(ok), b(ok)), nnz(ok)));
                                % Pearson's r on log10 values, matching the log axes
                rP = NaN;
                if nnz(ok) >= 2
                    cP = corrcoef(log10(a(ok)), log10(b(ok)));
                    rP = cP(1, 2);
                end
                plot(ax, a(ok), b(ok), mk{1 + mod(t - 1, numel(mk))}, 'MarkerSize', 7, 'LineWidth', 1.2, ...
                    'DisplayName', sprintf('%s (r = %.2f, n = %d)', nm, rP, nnz(ok)));
                text(ax, a(ok), b(ok), strcat({'  '}, pNames(ok)), 'FontSize', 7, 'Interpreter', 'none');
                vAll = [vAll; a(ok); b(ok)]; %#ok<AGROW>
            end
            set(ax, 'XScale', 'log', 'YScale', 'log');  grid(ax, 'on');  box(ax, 'on');
            if numel(vAll) >= 2 && max(vAll) > min(vAll)
                % same limits on both axes, then y = x from corner to corner
                drawnow;
                lim = [min([ax.XLim(1), ax.YLim(1), min(vAll)]), max([ax.XLim(2), ax.YLim(2), max(vAll)])];
                xlim(ax, lim);  ylim(ax, lim);
                plot(ax, lim, lim, 'k:', 'LineWidth', 1, 'HandleVisibility', 'off');
            end
            if mi == 1, xlabel(ax, sprintf('measured mass ratio (%s)', condNames{r}));
            else, xlabel(ax, sprintf('measured mass of model enzymes, mg gDW^{-1} (%s)', condNames{r})); end
            ylabel(ax, 'protein budget (mg gDW^{-1})');
            legend(ax, 'Location', 'best', 'FontSize', 6, 'Interpreter', 'tex');
        end
    end
    saveas(fig2, resultFile(cfg, 'sim05_pools.png'));
end

% 3. PART 3: correlation per condition and model (open = batch, filled = chemostat)
if nK > 0
    isCh3   = [Cn(kept).isChemo];
    mk3     = {'o', 's', '^', 'd', 'v'};
    statLab = {'Pearson r (log_{10}, enzymes in use)', 'Spearman \rho (enzymes in use)'};
    fig3 = figure('Name', 'Sim 5: enzymes, all conditions');
    tl3  = tiledlayout(2, 1, 'TileSpacing', 'compact', 'Padding', 'compact');
    title(tl3, sprintf(['PART 3: predicted vs measured enzyme mass in %d conditions (%s kcats); ' ...
        'open = batch, filled = chemostat'], nK, cfg.kcats));
    for si = 1:2
        ax = nexttile(tl3);  hold(ax, 'on');
        for k = 1:nMod
            y   = st3(:, k, si);
            cl  = ax.ColorOrder(1 + mod(k - 1, size(ax.ColorOrder, 1)), :);
            mkk = mk3{1 + mod(k - 1, numel(mk3))};
            if any(~isCh3)
                plot(ax, find(~isCh3), y(~isCh3), mkk, 'Color', cl, 'LineWidth', 1.2, ...
                    'DisplayName', [mods(k).label ', batch']);
            end
            if any(isCh3)
                plot(ax, find(isCh3), y(isCh3), mkk, 'Color', cl, 'MarkerFaceColor', cl, ...
                    'DisplayName', [mods(k).label ', chemostat']);
            end
        end
        set(ax, 'XTick', 1:nK, 'XTickLabel', {Cn(kept).name}, 'TickLabelInterpreter', 'none', 'FontSize', 7);
        xtickangle(ax, 90);
        xlim(ax, [0.5, nK + 0.5]);
        ylabel(ax, statLab{si});
        legend(ax, 'Location', 'best', 'FontSize', 7, 'Interpreter', 'none');
        grid(ax, 'on');  box(ax, 'on');
    end
    saveas(fig3, resultFile(cfg, 'sim05_genes_all_conditions.png'));
end

% 4. PART 4: Spearman rho of each enzyme across conditions, one panel per model
if nK > 0
    fig4 = figure('Name', 'Sim 5: each enzyme across conditions');
    tl4  = tiledlayout(1, nMod, 'TileSpacing', 'compact', 'Padding', 'compact');
    title(tl4, sprintf(['PART 4: predicted vs measured mass of each enzyme across conditions ' ...
        '(%s kcats)'], cfg.kcats));
    for k = 1:nMod
        ax = nexttile(tl4);  hold(ax, 'on');
        v  = acRho{k}(isfinite(acRho{k}));
        histogram(ax, v, -1:0.1:1);
        xline(ax, 0, 'k:', 'LineWidth', 1);
        if ~isempty(v)
            xline(ax, median(v), 'r-', sprintf('median %.2f', median(v)), 'LineWidth', 1.5);
        end
        title(ax, sprintf('%s: %d enzymes', mods(k).label, numel(v)), 'Interpreter', 'none', 'FontSize', 8);
        xlabel(ax, 'Spearman \rho across conditions');
        ylabel(ax, 'Number of enzymes');
        grid(ax, 'on');  box(ax, 'on');
    end
    saveas(fig4, resultFile(cfg, 'sim05_enzymes_across_conditions.png'));
end

fprintf('\nSim 5 done in %.0f s -> %s\n', toc(tStart), cfg.outDir);

%% Local functions
function T = readDelimited(f)
% table from a comma- or tab-separated file (delimiter from the header line)
    if ~isfile(f), error('%s not found (set cfg.pv_dataDir).', f); end
    fid = fopen(f, 'r');  first = fgetl(fid);  fclose(fid);
    if contains(first, sprintf('\t')), d = '\t'; else, d = ','; end
    o = detectImportOptions(f, 'FileType', 'text', 'Delimiter', d, 'VariableNamingRule', 'preserve');
    T = readtable(f, o);
end

function c = txt(col)
% any text column as a cell array of char ('' for missing)
    s = string(col);  s(ismissing(s)) = "";
    c = cellstr(s(:));
end

function v = num(col)
% any column as double (NaN for empty / text)
    if isnumeric(col), v = double(col(:)); else, v = str2double(string(col(:))); end
end

function col = getCol(T, name)
    names = strtrim(erase(T.Properties.VariableNames, char(65279)));    % without a byte-order mark
    i = find(strcmpi(names, name), 1);
    if isempty(i), error('Column %s not found.', name); end
    col = T{:, i};
end

function [ids, label, D] = selectSamples(phys, spec, Dtarget)
% DBIDs of a reference condition (condition_unique, DBID list or 'auto' chemostat)
    dbid = strtrim(txt(getCol(phys, 'DBID')));
    cond = strtrim(txt(getCol(phys, 'condition_unique')));
    mode = lower(strtrim(txt(getCol(phys, 'growth_mode'))));
    Dr   = num(getCol(phys, 'dilution_rate'));
    ids = {};  label = '';  D = NaN;
    if iscell(spec)
        ids = spec(:);
    elseif strcmpi(spec, 'auto')
        sel = contains(mode, 'chemo') & isfinite(Dr);
        try
            lim = lower(txt(getCol(phys, 'limiting_nutrient')));
            selC = sel & (contains(lim, 'glu') | contains(lim, 'carbon'));
            if any(selC), sel = selC; end                  % prefer glucose-limited chemostats
        catch
        end
        if ~any(sel), return; end
        cs = unique(cond(sel));
        Dm = cellfun(@(c) mean(Dr(sel & strcmp(cond, c))), cs);
        [~, b] = min(abs(Dm - Dtarget));
        ids = dbid(sel & strcmp(cond, cs{b}));
    else
        ids = dbid(strcmp(cond, spec));
        if isempty(ids)
            error('Reference condition ''%s'' not found. Available: %s', spec, ...
                strjoin(unique(cond(~strcmp(cond, '')))', ', '));
        end
    end
    [tf, loc] = ismember(ids, dbid);
    label = strjoin(unique(cond(loc(tf)))', '+');
    D = mean(Dr(loc(tf)), 'omitnan');
end

function mc = mapCompartment(name, map)
    mc = '';
    for k = 1:size(map, 1)
        if ~isempty(regexpi(name, map{k, 1}, 'once')), mc = map{k, 2}; return; end
    end
end

function [x, mu] = batchSolution(model, glc, minEtot, opts)
% Batch: minimal medium, glucose uptake glc, maximal growth (then minimal E_tot)
    m = setGlucoseMinimalMedium(model, -glc);
    m = changeRxnBounds(m, 'prot_pool_exchange', -opts.Ptot, 'l');
    iBio  = strcmp(m.rxns, opts.rxnBiomass);
    iPool = strcmp(m.rxns, 'prot_pool_exchange');
    m.c(:) = 0;  m.c(iBio) = 1;
    s = optimizeCbModel(m, 'max');
    x = [];  mu = 0;
    if s.stat ~= 1, return; end
    mu = s.f;  x = s.x;
    if minEtot
        m.lb(iBio) = mu * (1 - 1e-6);
        m.c(:) = 0;  m.c(iPool) = 1;                 % max exchange = min |E_tot|
        s2 = optimizeCbModel(m, 'max');
        if s2.stat == 1, x = s2.x; end
    end
end

function x = chemostatSolution(model, D, opts)
% Sim 1 protocol: glucose chemostat at growth D, min glucose, then min E_tot
    m = glucoseChemostatModel(model, opts);
    iBio  = strcmp(m.rxns, opts.rxnBiomass);
    iGlc  = find(strcmp(m.rxns, opts.rxnGlc), 1);
    iPool = strcmp(m.rxns, 'prot_pool_exchange');
    x = [];
    m.lb(iBio) = D;
    m.c(:) = 0;  m.c(iGlc) = 1;                      % max exchange = min uptake
    s1 = optimizeCbModel(m, 'max');
    if s1.stat ~= 1, return; end
    g = s1.x(iGlc);
    m.lb(iGlc) = g * (1 + opts.uptakeTol);
    m.ub(iGlc) = g * (1 - opts.uptakeTol);
    m.c(:) = 0;  m.c(iPool) = 1;                     % max exchange = min |E_tot|
    s2 = optimizeCbModel(m, 'max');
    if s2.stat == 1, x = s2.x; end
end

function [G, U, poolIdx] = usageByGene(model, x, exclude)
% predicted enzyme mass per gene: |v(usage_prot_*)| summed over compartment copies;
% poolIdx = pool with the largest share of the gene's usage (0 = none / GECKO model)
    iu  = find(startsWith(model.rxns, 'usage_prot_'));
    tok = regexp(model.rxns(iu), '^usage_prot_([A-Za-z0-9]+)', 'tokens', 'once');
    has = ~cellfun(@isempty, tok);
    iu  = iu(has);
    acc = cellfun(@(t) t{1}, tok(has), 'UniformOutput', false);
    keep = ~ismember(acc, exclude);
    iu = iu(keep);  acc = acc(keep);
    [tf, e] = ismember(acc, model.ec.enzymes(:));
    genes = model.ec.genes(:);
    gene  = repmat({''}, numel(acc), 1);
    gene(tf) = genes(e(tf));
    ok = tf & ~cellfun(@isempty, gene);
    iu = iu(ok);  gene = gene(ok);
    use = abs(x(iu));
    [G, ~, j] = unique(gene);
    U = accumarray(j, use, [numel(G) 1]);
    poolIdx = zeros(numel(G), 1);
    if isfield(model, 'phiPools')
        P = model.phiPools;
        [tfu, loc] = ismember(model.rxns(iu), P.usageRxns);
        if any(tfu)
            W = accumarray([j(tfu), P.usagePool(loc(tfu))], use(tfu), [numel(G) numel(P.names)]);
            [mx, poolIdx] = max(W, [], 2);
            poolIdx(~(mx > 0)) = 0;
        end
    end
end

function r = pearsonLog(a, b)
% Pearson correlation of log10 values (both > 0); NaN for fewer than 3 points
    ok = isfinite(a) & isfinite(b) & a > 0 & b > 0;
    r = NaN;
    if nnz(ok) >= 3
        c = corrcoef(log10(a(ok)), log10(b(ok)));  r = c(1, 2);
    end
end

function rho = spearmanRho(a, b)
% Spearman correlation (average ranks for ties); NaN for fewer than 3 points
    ok = isfinite(a) & isfinite(b);
    rho = NaN;
    if nnz(ok) >= 3
        c = corrcoef(tiedRank(a(ok)), tiedRank(b(ok)));  rho = c(1, 2);
    end
end

function r = tiedRank(v)
    [s, i] = sort(v(:));
    n = numel(s);  r = zeros(n, 1);  k = 1;
    while k <= n
        j = k;
        while j < n && s(j + 1) == s(k), j = j + 1; end
        r(i(k:j)) = (k + j) / 2;
        k = j + 1;
    end
end

function n = nPoolSafe(iComp, mods)
    if isempty(iComp), n = 1; else, n = numel(mods(iComp).model.phiPools.names); end
end

function out = ternary(c, a, b)
    if c, out = a; else, out = b; end
end

function m = loadGecko(name)
% GECKO model from models/<name>.mat (variable ecModel, or the only model struct)
    repo = config();
    f = fullfile(repo.models, [name '.mat']);
    if ~isfile(f), error('%s not found.', f); end
    S = load(f);
    if isfield(S, 'ecModel'), m = S.ecModel; return; end
    fn = fieldnames(S);
    isMod = cellfun(@(n) isstruct(S.(n)) && isfield(S.(n), 'rxns'), fn);
    if nnz(isMod) ~= 1, error('%s: expected variable ecModel or exactly one model struct.', f); end
    m = S.(fn{isMod});
end

function model = setGlucoseMinimalMedium(model, glcBound)
% Minimal medium, glucose fixed at glcBound.
    exchangeIndex = find(contains(model.rxnNames, "exchange"));
    exchangeIDs = model.rxns(exchangeIndex);
    exchangeIDs(contains(exchangeIDs, 'prot_pool')) = [];

    M9_components = ["r_1654","r_1992","r_2005","r_2060", ...
                     "r_1861","r_1832","r_2100","r_4593", ...
                     "r_4595","r_4596","r_4597","r_2049", ...
                     "r_4594","r_4600","r_2020"];

    model = changeRxnBounds(model, exchangeIDs, 0, 'l');
    model = changeRxnBounds(model, M9_components, -1000, 'l');
    model = changeRxnBounds(model, 'r_1714', glcBound, 'b'); % D-glucose
end
