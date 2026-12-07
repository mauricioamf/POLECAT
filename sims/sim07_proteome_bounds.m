%% sim07_proteome_bounds.m
% Sim 7: measured protein masses as upper bounds on the model, then growth.
%
% Data and reference conditions as in Sim 5 (cfg.pv_*; replicates averaged,
% missing values ignored). The bounds come from one reference condition at a
% time: batch (cfg.pv_refBatch) or chemostat (cfg.pv_refChemo).
%
% PART 1  per pool, compartment model cfg.s07_poolModel:
%           M_p = measured mass of the model's enzymes annotated to pool p
%                 (pvPoolMeasures; a gene in several pools is split equally)
%           B_p = phi_p M_p   (setPhiCoefficients), i.e. E_p <= M_p
%         Pools with M_p = 0 stay unbounded. All pools still share
%         E_tot = sum_p phi_p E_p <= P_tot.
% PART 2  per enzyme, models cfg.s07_enzModels:
%           u_g <= M_g   measured mass of gene g (pvApplyEnzymeBounds: a
%                        reaction bound for a single usage reaction, one linear
%                        coupling constraint for the sum over the compartment
%                        copies of the enzyme)
%         Enzymes without a measurement (missing or 0) keep their GECKO bounds.
%         All enzymes still draw from prot_pool (E_tot <= P_tot) and, in the
%         compartment model, from their pools (pool bounds as stored).
%
% Tests, per model and bound source ('none' = the model as loaded):
%   batch      minimal medium, glucose uptake <= cfg.s07_batchGlucose, maximal
%              growth, then minimal E_tot (pvBatchSolve 'max')
%   chemostat  glucose chemostat, Sim 1 protocol at the dilution rate of the
%              chemostat reference (pvChemostatSolve): feasible or not
%   Crabtree   crabtreeTest in the glucose chemostat (as build Step 3)
%   curves     chemostatSweep (glucose, O2, ethanol against D)
% Measured (physiology_collection_v2.csv, columns cfg.pv_physCols, values as in
% the file): qGlucose, qO2, qEtOH of both references. The file has no growth-rate
% column: the chemostat growth is its dilution_rate, the batch growth is not recorded.
%
% PART 3  all conditions: PARTS 1-2 in every condition kept by the rules of Sim 6
%         (pvConditionList, cfg.s07_condRules). For each condition, the PART 1
%         pool bounds and the PART 2 enzyme bounds from that condition's own
%         proteomics (same models; also the models as loaded), and growth:
%           batch      maximal growth, minimal medium, glucose uptake <= the
%                      condition's measured |qGlucose| (cfg.s07_batchGlucose if
%                      none), then minimal E_tot (pvBatchSolve 'max')
%           chemostat  mu_max in the glucose chemostat (glucose not limited),
%                      and the Sim 1 protocol at the condition's dilution rate:
%                      feasible or not
%         Pools / enzymes at their measured bound are counted at maximal growth.
%
% Outputs (results/sim07, names start with cfg.modelTag, resultFile):
%   <tag>_sim07_measured.csv                         reference conditions
%   <tag>_sim07_pool_bounds.csv                      PART 1: M_p, B_p per pool and reference
%   <tag>_sim07_enzyme_bounds_<batch|chemostat>.csv  PART 2: bounded enzymes
%   <tag>_sim07_growth.csv                           tests per variant
%   <tag>_sim07_at_bound.csv                         pools / enzymes at their measured bound
%   <tag>_sim07_curves.csv                           chemostat curves
%   <tag>_sim07_growth.png, <tag>_sim07_curves.png
%   <tag>_sim07_part3_conditions.csv                 PART 3: all conditions, kept or skipped (reason)
%   <tag>_sim07_part3_growth.csv                     PART 3: growth per condition and variant
%   <tag>_sim07_part3_at_bound.csv                   PART 3: pools / enzymes at their measured bound
%   <tag>_sim07_part3_growth.png
%
% Inputs:   models/ecYeastGEM_<kcats>.mat, models/ecYeastGEMComp_<kcats>_<version>.mat,
%           data/protein_database/*.csv (Lu et al. 2026, see data/README.md)
% Paper:    Figure 4 (figures/figure4_proteomics.R reads <kcats>_sim07_part3_growth.csv)
% Requires: setup.m (solver), config, pvLoadData, pvSelectSamples, pvSampleMeans, pvPhysValues, pvConditionList, pvPoolMap,
% pvPoolMeasures, pvApplyEnzymeBounds, pvUsageByGene, pvBatchSolve,
% pvChemostatSolve, pvLoadGecko, loadCompModel, setPhiCoefficients,
% compartmentProtein, chemostatOptions, glucoseChemostatModel, crabtreeTest,
% chemostatSweep, resultFile.

clc; clear
addpath(fileparts(fileparts(mfilename('fullpath'))));   % repository root (config.m)
repo = config();

s = settings;
s.matlab.appearance.figure.GraphicsTheme.TemporaryValue = "light";

tStart = tic;

%% Configuration
cfg.kcats    = 'relaxed';                               % 'unrelaxed' | 'relaxed'
cfg.modelTag = cfg.kcats;                                 % output names (resultFile)

cfg.pv_dataDir = repo.proteomics;                         % as Sim 5
cfg.pv_files   = struct('annotation', 'compartment_annotation_refine.csv', ...
                        'physiology', 'physiology_collection_v2.csv', ...
                        'mass',       'mass_fraction_combine_v2.csv', ...
                        'compRatio',  'ProMassRatio_across_compartment_combine.csv');
cfg.pv_refBatch    = 'Glucose_phase';    % condition_unique, or DBIDs, e.g. {'P1','P2','P3'}
cfg.pv_refChemo    = 'REF';             % 'auto', a condition_unique, or DBIDs
cfg.pv_chemoD      = 0.3;                % h^-1, target dilution rate for 'auto'
cfg.pv_massScale   = 1000;               % data g gDW^-1 -> mg gDW^-1 (model units)
cfg.pv_excludeProt = {'standard'};       % GECKO pseudo-enzymes left out (prot_standard)
cfg.pv_compMap = { ...                   % as Sim 5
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
% physiology_collection_v2.csv columns of the measured values (a missing column gives NaN)
cfg.pv_physCols = struct('glucose', 'qGlucose', 'o2', 'qO2', 'ethanol', 'qEtOH');

cfg.s07_poolModel    = 'uncalibrated';                  % PART 1: compartment model version
cfg.s07_enzModels    = {'ecYeastGEM', 'uncalibrated'};  % PART 2; 'ecYeastGEM' = ecYeastGEM<kcats>
cfg.s07_batchGlucose = 10;               % mmol gDW^-1 h^-1, upper bound on batch glucose uptake
cfg.s07_margin       = 0.05;             % crabtreeTest class margin (as Step 3)
cfg.s07_etohMin      = 0.05;             % mmol gDW^-1 h^-1, ethanol that counts as Crabtree (as Step 3)
% PART 3: which conditions are simulated (rules as Sim 6)
cfg.s07_condRules = struct( ...
    'skipPattern', ['diauxic|stationary|ethanol|maltose|oleate|fructose|sucrose|trehalose|lactate|' ...
                    'acetate|pryuvate|pyruvate|glycerol|galactose|raffinose|N_limit|_N\d|_P\d|' ...
                    'anaerobic|- O2|antimycin|cycloheximide|Rich'], ...   % condition_unique, regexpi: not growth on glucose
    'nitrogenCol',      'Nitrogen_source', ...
    'nitrogenPattern',  'NH4|ammonium', ...                 % nitrogen source simulated
    'limitationCol',    'limiting_nutrient', ...
    'carbonLimPattern', '^C$|gluc|carbon');                     % chemostat limitation simulated

opts = chemostatOptions();               % glucose chemostat medium and reaction IDs
opts.Ptot       = 125;                   % mg gDW^-1
opts.bisectIter = 20;                    % onset resolution (as Step 3)
opts.nD         = 25;                    % growth rates per curve

cfg.outDir = fullfile(repo.results, 'sim07');
if ~exist(cfg.outDir, 'dir'), mkdir(cfg.outDir); end

%% Data and reference conditions
fprintf('\n--- Data ---\n');
D = pvLoadData(cfg.pv_dataDir, cfg.pv_files, cfg.pv_massScale);
refSpec = {cfg.pv_refBatch, cfg.pv_refChemo};
ref = struct('name', {'batch', 'chemostat'});
measRows = cell(2, 8);
for r = 1:2
    [ref(r).ids, ref(r).label, ref(r).D] = pvSelectSamples(D.phys, refSpec{r}, cfg.pv_chemoD);
    if isempty(ref(r).ids), error('No %s reference found (cfg.pv_ref...).', ref(r).name); end
    [ref(r).mass, ref(r).ratio, nRep] = pvSampleMeans(D, ref(r).ids);
    ref(r).meas = pvPhysValues(D.phys, ref(r).ids, cfg.pv_physCols);
    q = ref(r).meas;
    fprintf(['  %-9s %s (%s, %d replicates): D %.4g, qGlucose %.4g, qO2 %.4g, ' ...
             'qEtOH %.4g; %d genes measured\n'], ref(r).name, ref(r).label, strjoin(ref(r).ids(:)', ','), ...
        nRep, ref(r).D, q.glucose, q.o2, q.ethanol, nnz(ref(r).mass > 0));
    measRows(r, :) = {ref(r).name, ref(r).label, strjoin(ref(r).ids(:)', ','), ref(r).D, ...
        q.glucose, q.o2, q.ethanol, nnz(ref(r).mass > 0)};
end
Dchemo = ref(2).D;
if ~isfinite(Dchemo), error('The chemostat reference has no dilution rate.'); end
writetable(cell2table(measRows, 'VariableNames', {'reference', 'condition', 'samples', 'D', ...
    'qGlucose', 'qO2', 'qEtOH', 'nGenesMeasured'}), resultFile(cfg, 'sim07_measured.csv'));

%% Models
fprintf('\n--- Models ---\n');
labG  = ['ecYeastGEM' cfg.kcats];
gecko = pvLoadGecko(['ecYeastGEM_' cfg.kcats]);   % file name; labG is the model label in the outputs
gref  = glucoseChemostatModel(gecko, opts, opts.refPtot);     % respiratory reference
need  = unique([{cfg.s07_poolModel}, cfg.s07_enzModels], 'stable');
mdl   = struct();
for k = 1:numel(need)
    nm = need{k};
    if strcmp(nm, 'ecYeastGEM')
        mdl.(nm) = struct('model', gecko, 'label', labG);
    else
        mdl.(nm) = struct('model', loadCompModel(nm, [], cfg.kcats), ...
                          'label', [nm upper(cfg.kcats(1)) cfg.kcats(2:end)]);
    end
end

%% Variants: groups (part, model) x bound source (none, batch, chemostat)
groups = struct('part', num2cell([1, 2 * ones(1, numel(cfg.s07_enzModels))]), ...
                'model', [{cfg.s07_poolModel}, cfg.s07_enzModels]);
srcNames = {'none', 'batch', 'chemostat'};
V = struct('group', {}, 'part', {}, 'model', {}, 'label', {}, 'from', {}, 'm', {}, ...
           'nBounded', {}, 'nCoupling', {}, 'info', {});

% PART 1: pool bounds B_p = phi_p M_p
comp = mdl.(cfg.s07_poolModel).model;
P    = comp.phiPools;
if isfield(P, 'phiInput'), phi0 = P.phiInput; else, phi0 = P.phi; end
PM   = pvPoolMap(D, comp, cfg.pv_compMap);
poolTbl = table(PM.pNames, PM.phi, 'VariableNames', {'pool', 'phi'});
fprintf('\n--- PART 1: pool bounds B_p = phi_p M_p (%s) ---\n', mdl.(cfg.s07_poolModel).label);
for r = 1:2
    Mp = pvPoolMeasures(PM, D, ref(r).mass, ref(r).ratio);
    Bp = PM.phi .* Mp.mass;
    Bs = struct();
    for p = find(Mp.mass(:) > 0)', Bs.(PM.pNames{p}) = Bp(p); end
    poolTbl.(['M_' ref(r).name]) = Mp.mass;
    Bcol = Bp;  Bcol(~(Mp.mass > 0)) = Inf;
    poolTbl.(['B_' ref(r).name]) = Bcol;
    fprintf('  %-9s %s; not in a mapped pool: %.4g mg gDW^-1; unbounded: %s\n', ref(r).name, ...
        strjoin(arrayfun(@(p) sprintf('%s M = %.4g, B = %.4g', PM.pNames{p}, Mp.mass(p), Bcol(p)), ...
        1:PM.nPool, 'UniformOutput', false), '; '), Mp.unassigned, ...
        strjoin(PM.pNames(~(Mp.mass(:) > 0))', ', '));
    V(end+1) = struct('group', 1, 'part', 1, 'model', cfg.s07_poolModel, ...
        'label', mdl.(cfg.s07_poolModel).label, 'from', ref(r).name, ...
        'm', setPhiCoefficients(comp, phi0, Bs), 'nBounded', numel(fieldnames(Bs)), ...
        'nCoupling', 0, 'info', []); %#ok<SAGROW>
end
writetable(PM.mapTbl, resultFile(cfg, 'sim07_compartment_map.csv'));

% PART 2: enzyme bounds u_g <= M_g
fprintf('\n--- PART 2: enzyme bounds u_g <= M_g ---\n');
for r = 1:2
    infoAll = {};
    for k = 1:numel(cfg.s07_enzModels)
        nm = cfg.s07_enzModels{k};
        [m, info] = pvApplyEnzymeBounds(mdl.(nm).model, D.genes, ref(r).mass, cfg.pv_excludeProt);
        nAll = numel(unique(mdl.(nm).model.ec.genes));
        fprintf('  %-9s %-24s %d of %d enzymes bounded (%d as coupling constraints), measured mass %.4g mg gDW^-1\n', ...
            ref(r).name, mdl.(nm).label, height(info), nAll, nnz(strcmp(info.how, 'coupling')), sum(info.measured));
        V(end+1) = struct('group', 1 + k, 'part', 2, 'model', nm, 'label', mdl.(nm).label, ...
            'from', ref(r).name, 'm', m, 'nBounded', height(info), ...
            'nCoupling', nnz(strcmp(info.how, 'coupling')), 'info', info); %#ok<SAGROW>
        info.model = repmat({mdl.(nm).label}, height(info), 1);
        infoAll{end+1} = info(:, [end, 1:end-1]); %#ok<SAGROW>
    end
    writetable(vertcat(infoAll{:}), resultFile(cfg, sprintf('sim07_enzyme_bounds_%s.csv', ref(r).name)));
end
fprintf('  [%5.0f s]\n', toc(tStart));

%% Tests
fprintf('\n--- Tests ---\n');
noneRes = struct();
for k = 1:numel(need)                           % models as loaded (bound source 'none')
    nm = need{k};
    noneRes.(nm) = runTests(mdl.(nm).model, gref, opts, cfg, Dchemo, 0, sprintf('%s none', mdl.(nm).label));
    printTests(sprintf('%s, none', mdl.(nm).label), noneRes.(nm));
end
R = cell(numel(V), 1);
for v = 1:numel(V)
    R{v} = runTests(V(v).m, gref, opts, cfg, Dchemo, noneRes.(V(v).model).muMax, ...
        sprintf('%s %s', V(v).label, V(v).from));
    printTests(sprintf('PART %d %s, bounds from %s', V(v).part, V(v).label, V(v).from), R{v});
end
fprintf('  [%5.0f s]\n', toc(tStart));

% E_p of the PART 1 model without measured bounds, next to M_p
[~, sIdx] = ismember(P.synthRxns(:), comp.rxns);
nr = noneRes.(cfg.s07_poolModel);
poolTbl.E_none_batch = nan(PM.nPool, 1);  poolTbl.E_none_chemostat = nan(PM.nPool, 1);
if ~isempty(nr.xB), poolTbl.E_none_batch     = nr.xB(sIdx); end
if ~isempty(nr.xC), poolTbl.E_none_chemostat = nr.xC(sIdx); end
writetable(poolTbl, resultFile(cfg, 'sim07_pool_bounds.csv'));
disp(poolTbl);

%% Tables: tests and bounds reached
rows = cell(0, 21);  abRows = cell(0, 8);  curves = {};
for g = 1:numel(groups)
    for si = 1:3
        if si == 1
            nm = groups(g).model;  Rk = noneRes.(nm);  lab = mdl.(nm).label;  from = 'none';
            nB = 0;  nC = 0;  m = mdl.(nm).model;  info = [];
        else
            v = find([V.group] == g & strcmp({V.from}, srcNames{si}), 1);
            Rk = R{v};  lab = V(v).label;  from = V(v).from;  nB = V(v).nBounded;  nC = V(v).nCoupling;
            m = V(v).m;  info = V(v).info;
        end
        % pools (PART 1) or enzymes (PART 2) at their measured bound
        nAt = [0 0];  tests = {'batch', 'chemostat'};  xs = {Rk.xB, Rk.xC};  ms = {Rk.mB, Rk.mC};
        for t = 1:2
            if si == 1 || isempty(xs{t}), continue; end
            if groups(g).part == 1
                cp = compartmentProtein(ms{t}, xs{t});
                for p = find(cp.poolAtBound(:))'
                    abRows(end+1, :) = {1, lab, from, tests{t}, 'pool', cp.poolNames{p}, ...
                        cp.poolAllowance(p), cp.poolUsage(p)}; %#ok<SAGROW>
                end
                nAt(t) = nnz(cp.poolAtBound);
            else
                [G, U] = pvUsageByGene(m, xs{t}, cfg.pv_excludeProt);
                [tf, loc] = ismember(info.gene, G);
                u = zeros(height(info), 1);  u(tf) = U(loc(tf));
                at = u >= info.measured * (1 - 1e-6) - 1e-9;
                for i = find(at(:))'
                    abRows(end+1, :) = {2, lab, from, tests{t}, 'enzyme', info.gene{i}, ...
                        info.measured(i), u(i)}; %#ok<SAGROW>
                end
                nAt(t) = nnz(at);
            end
        end
        rows(end+1, :) = {groups(g).part, lab, from, nB, nC, Rk.batchMu, Rk.batchGlc, Rk.batchO2, ...
            Rk.batchEt, Dchemo, Rk.chemoOK, Rk.chemoGlc, Rk.chemoO2, Rk.chemoEt, Rk.onset, Rk.muMax, ...
            Rk.etTop, Rk.cls, nAt(1), nAt(2), Rk.maxViolation}; %#ok<SAGROW>
        if ~isempty(Rk.curve)
            T = Rk.curve;
            T.part = repmat(groups(g).part, height(T), 1);
            T.boundsFrom = repmat({from}, height(T), 1);
            curves{end+1} = T; %#ok<SAGROW>
        end
    end
end
growthTbl = cell2table(rows, 'VariableNames', {'part', 'model', 'boundsFrom', 'nBounded', 'nCoupling', ...
    'batchMu', 'batchGlucose', 'batchO2', 'batchEthanol', 'chemoD', 'chemoFeasible', 'chemoGlucose', ...
    'chemoO2', 'chemoEthanol', 'onset', 'muMax', 'ethanolTop', 'class', 'nAtBoundBatch', ...
    'nAtBoundChemostat', 'maxCouplingViolation'});
writetable(growthTbl, resultFile(cfg, 'sim07_growth.csv'));
disp(growthTbl(:, [1:3, 6, 11, 15:20]));
abTbl = cell2table(abRows, 'VariableNames', {'part', 'model', 'boundsFrom', 'test', 'kind', 'name', ...
    'measuredBound', 'modelValue'});
writetable(abTbl, resultFile(cfg, 'sim07_at_bound.csv'));
if ~isempty(curves), writetable(vertcat(curves{:}), resultFile(cfg, 'sim07_curves.csv')); end

%% Figures
nG = numel(groups);
gLab = arrayfun(@(g) sprintf('PART %d (%s): %s', groups(g).part, ...
    ternary(groups(g).part == 1, 'pools', 'enzymes'), mdl.(groups(g).model).label), 1:nG, 'UniformOutput', false);
srcLab = {'no measured bounds', sprintf('bounds from batch (%s)', ref(1).label), ...
          sprintf('bounds from chemostat (%s)', ref(2).label)};
val = @(name) reshape(growthTbl.(name), 3, nG)';           % groups x bound source

% 1. growth
fig1 = figure('Name', 'Sim 7: growth with measured bounds');
tl1  = tiledlayout(1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
title(tl1, sprintf('Growth with measured protein masses as upper bounds (%s kcats)', cfg.kcats));

nexttile;  hold on
b = bar(val('batchMu'));
set(gca, 'XTick', 1:nG, 'XTickLabel', gLab, 'TickLabelInterpreter', 'none');
xtickangle(20);
ylabel('Growth rate \mu (h^{-1})');
title(sprintf('Batch: glucose uptake \\leq %g mmol gDW^{-1} h^{-1}', cfg.s07_batchGlucose));
legend(b, srcLab, 'Location', 'best', 'FontSize', 7, 'Interpreter', 'none');
grid on; box on

nexttile;  hold on
b = bar(val('muMax'));
set(b, {'DisplayName'}, srcLab(:));
on = val('onset');
for si = 1:3
    plot(b(si).XEndPoints, on(:, si), 'kv', 'MarkerFaceColor', 'k', 'HandleVisibility', ternary(si == 1, 'on', 'off'), ...
        'DisplayName', 'overflow onset');
end
yline(Dchemo, 'k--', 'reference D', 'HandleVisibility', 'off');
set(gca, 'XTick', 1:nG, 'XTickLabel', gLab, 'TickLabelInterpreter', 'none');
xtickangle(20);
ylabel('Growth rate \mu (h^{-1})');
title('Glucose chemostat: \mu_{max} (bars) and overflow onset (markers)');
legend('Location', 'best', 'FontSize', 7, 'Interpreter', 'none');
grid on; box on
saveas(fig1, resultFile(cfg, 'sim07_growth.png'));

% 2. chemostat curves, with the measured chemostat reference
qCols = {'glucose', 'oxygen', 'ethanol'};
qMeas = [abs(ref(2).meas.glucose), abs(ref(2).meas.o2), ref(2).meas.ethanol];
qLab  = {'Glucose uptake (mmol gDW^{-1} h^{-1})', 'O_2 uptake (mmol gDW^{-1} h^{-1})', ...
         'Ethanol secretion (mmol gDW^{-1} h^{-1})'};
fig2 = figure('Name', 'Sim 7: chemostat curves');
tl2  = tiledlayout(nG, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
title(tl2, sprintf('Glucose chemostat with measured bounds (%s kcats)', cfg.kcats));
cl = lines(3);
for g = 1:nG
    for q = 1:3
        nexttile;  hold on
        for si = 1:3
            row = (g - 1) * 3 + si;
            k = find(cellfun(@(T) T.part(1) == groups(g).part && strcmp(T.model{1}, sprintf('%s %s', ...
                growthTbl.model{row}, growthTbl.boundsFrom{row})), curves), 1);
            if isempty(k), continue; end
            plot(curves{k}.D, curves{k}.(qCols{q}), '-', 'Color', cl(si, :), 'LineWidth', 1.5, ...
                'DisplayName', srcLab{si});
        end
        if isfinite(qMeas(q))
            plot(Dchemo, qMeas(q), 'ko', 'MarkerFaceColor', 'k', 'DisplayName', ...
                sprintf('measured (%s)', ref(2).label));
        end
        xlabel('Growth rate \mu (h^{-1})');
        ylabel(qLab{q});
        title(gLab{g}, 'Interpreter', 'none', 'FontSize', 8);
        grid on; box on
        if g == 1 && q == 1, legend('Location', 'best', 'FontSize', 6, 'Interpreter', 'none'); end
    end
end
saveas(fig2, resultFile(cfg, 'sim07_curves.png'));

%% PART 3: all conditions, bounds from each condition's own proteomics
fprintf('\n--- PART 3: growth in all conditions, bounds from each condition ---\n');
[Cn, condTbl] = pvConditionList(D.phys, D.massCols, cfg.s07_condRules, cfg.pv_physCols);
writetable(condTbl, resultFile(cfg, 'sim07_part3_conditions.csv'));
kept = find(cellfun(@isempty, {Cn.reason}));
fprintf('  %d conditions, %d kept (%d batch, %d chemostat)\n', numel(Cn), numel(kept), ...
    nnz(~[Cn(kept).isChemo]), nnz([Cn(kept).isChemo]));
for i = find(~cellfun(@isempty, {Cn.reason}))
    fprintf('  skipped %-32s %s\n', Cn(i).name, Cn(i).reason);
end

% variants: the models as loaded, PART 1 pool bounds, PART 2 enzyme bounds
vKind   = [repmat({'none'}, 1, numel(need)), {'pools'}, repmat({'enzymes'}, 1, numel(cfg.s07_enzModels))];
vModel  = [need, {cfg.s07_poolModel}, cfg.s07_enzModels];
kindLab = struct('none', 'no measured bounds', 'pools', 'B_p = \phi_p M_p', 'enzymes', 'u_g \leq M_g');
vLab    = cellfun(@(nm, kd) sprintf('%s: %s', mdl.(nm).label, kindLab.(kd)), vModel, vKind, ...
    'UniformOutput', false);
nV3 = numel(vKind);
fprintf('  variants: %s\n', strjoin(arrayfun(@(v) sprintf('%d = %s', v, vLab{v}), 1:nV3, ...
    'UniformOutput', false), '; '));

nK3 = numel(kept);
mu3 = nan(nK3, nV3);  ok3 = nan(nK3, nV3);
p3Rows = cell(0, 18);  p3At = cell(0, 7);
for j = 1:nK3
    c = Cn(kept(j));
    [mass, ratio] = pvSampleMeans(D, c.ids);
    Mp = pvPoolMeasures(PM, D, mass, ratio);
    Bs = struct();
    for p = find(Mp.mass(:) > 0)', Bs.(PM.pNames{p}) = PM.phi(p) * Mp.mass(p); end
    glcMax = NaN;
    if ~c.isChemo
        glcMax = cfg.s07_batchGlucose;
        if isfinite(c.meas.glucose) && c.meas.glucose ~= 0, glcMax = abs(c.meas.glucose); end
    end
    for v = 1:nV3
        nm = vModel{v};  info = [];  nB = 0;  nC = 0;
        switch vKind{v}
            case 'none'
                m = mdl.(nm).model;
            case 'pools'
                m = setPhiCoefficients(comp, phi0, Bs);  nB = numel(fieldnames(Bs));
            case 'enzymes'
                [m, info] = pvApplyEnzymeBounds(mdl.(nm).model, D.genes, mass, cfg.pv_excludeProt);
                nB = height(info);  nC = nnz(strcmp(info.how, 'coupling'));
        end
        G3 = growthTest(m, c, glcMax, opts);
        mu3(j, v) = G3.mu;  ok3(j, v) = G3.feasibleAtD;
        [nAt, atRows] = atBound(vKind{v}, G3.mMax, G3.xMax, info, cfg.pv_excludeProt);
        for i = 1:size(atRows, 1)
            p3At(end+1, :) = [{c.name, mdl.(nm).label, vKind{v}}, atRows(i, :)]; %#ok<SAGROW>
        end
        p3Rows(end+1, :) = {c.name, ternary(c.isChemo, 'chemostat', 'batch'), c.D, glcMax, ...
            mdl.(nm).label, vKind{v}, nB, nC, G3.mu, G3.feasibleAtD, G3.glc, G3.o2, G3.et, ...
            c.meas.glucose, c.meas.o2, c.meas.ethanol, nAt, ...
            max(couplingViolation(G3.mMax, G3.xMax), couplingViolation(G3.mD, G3.xD))}; %#ok<SAGROW>
    end
    if c.isChemo
        fprintf('  %-32s chemostat D %6.4f | mu_max %s | feasible at D: %s\n', c.name, c.D, ...
            sprintf('%7.4f ', mu3(j, :)), sprintf('%d ', ok3(j, :)));
    else
        fprintf('  %-32s batch glc <= %6.3g | mu %s\n', c.name, glcMax, sprintf('%7.4f ', mu3(j, :)));
    end
end
p3Tbl = cell2table(p3Rows, 'VariableNames', {'condition', 'growthMode', 'D', 'glucoseBound', 'model', ...
    'bounds', 'nBounded', 'nCoupling', 'mu', 'feasibleAtD', 'glucose', 'O2', 'ethanol', ...
    'measGlucose', 'measO2', 'measEthanol', 'nAtBound', 'maxCouplingViolation'});
writetable(p3Tbl, resultFile(cfg, 'sim07_part3_growth.csv'));
writetable(cell2table(p3At, 'VariableNames', {'condition', 'model', 'bounds', 'kind', 'name', ...
    'measuredBound', 'modelValue'}), resultFile(cfg, 'sim07_part3_at_bound.csv'));
fprintf('  [%5.0f s]\n', toc(tStart));

% 3. PART 3: growth in all conditions
isCh3 = [Cn(kept).isChemo];
cl3   = lines(nV3);
mk3   = {'o', 's', '^', 'd', 'v', 'p', 'h'};
fig3 = figure('Name', 'Sim 7 PART 3: growth in all conditions');
tl3  = tiledlayout(1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
title(tl3, sprintf('PART 3: growth with the measured bounds of each condition (%s kcats)', cfg.kcats));

nexttile;  hold on
iB = find(~isCh3);
if ~isempty(iB)
    Y = mu3(iB, :);
    if numel(iB) == 1, Y = [Y; nan(1, nV3)]; end           % bar() needs two rows for groups
    b = bar(Y);
    set(b, {'DisplayName'}, vLab(:));
    set(gca, 'XTick', 1:numel(iB), 'XTickLabel', {Cn(kept(iB)).name}, 'TickLabelInterpreter', 'none');
    xlim([0.5, numel(iB) + 0.5]);
    xtickangle(30);
    legend('Location', 'best', 'FontSize', 7);
end
ylabel('Maximal growth rate \mu (h^{-1})');
title('Batch: glucose uptake \leq measured |qGlucose| (10 if not measured)');
grid on; box on

ax = nexttile;  hold on
iC = find(isCh3);
if ~isempty(iC)
    Dm = [Cn(kept(iC)).D];
    for v = 1:nV3
        y = mu3(iC, v)';  f = ok3(iC, v)' == 1;
        mkv = mk3{1 + mod(v - 1, numel(mk3))};
        if any(f)                                              % feasible at D: filled
            plot(Dm(f), y(f), mkv, 'Color', cl3(v, :), 'MarkerFaceColor', cl3(v, :), 'MarkerSize', 6, ...
                'DisplayName', vLab{v});
        end
        if any(~f)                                             % infeasible at D: open
            plot(Dm(~f), y(~f), mkv, 'Color', cl3(v, :), 'MarkerSize', 6, 'LineWidth', 1.2, ...
                'HandleVisibility', ternary(any(f), 'off', 'on'), 'DisplayName', vLab{v});
        end
    end
    % same limits on both axes, then mu_max = D from corner to corner
    drawnow;
    lim3 = [min(ax.XLim(1), ax.YLim(1)), max(ax.XLim(2), ax.YLim(2))];
    xlim(ax, lim3);  ylim(ax, lim3);
    plot(ax, lim3, lim3, 'k:', 'LineWidth', 1, 'HandleVisibility', 'off');
    legend('Location', 'best', 'FontSize', 7);
end
xlabel('Measured dilution rate D (h^{-1})');
ylabel('\mu_{max} with the condition''s bounds (h^{-1})');
title('Chemostat: filled = growth at D feasible, open = infeasible; dotted: \mu_{max} = D');
grid on; box on
saveas(fig3, resultFile(cfg, 'sim07_part3_growth.png'));

fprintf('\nSim 7 done in %.0f s -> %s\n', toc(tStart), cfg.outDir);

%% Local functions
function Rk = runTests(m, gref, opts, cfg, Dchemo, mu0, label)
% batch, chemostat at Dchemo, Crabtree test and chemostat curve of one model
    iGlc = strcmp(m.rxns, opts.rxnGlc);  iO2 = strcmp(m.rxns, opts.rxnO2);  iEt = strcmp(m.rxns, opts.rxnEtOH);
    Rk = struct('batchMu', 0, 'batchGlc', NaN, 'batchO2', NaN, 'batchEt', NaN, 'chemoOK', false, ...
        'chemoGlc', NaN, 'chemoO2', NaN, 'chemoEt', NaN, 'maxViolation', 0);
    [Rk.xB, Rk.batchMu, Rk.mB] = pvBatchSolve(m, cfg.s07_batchGlucose, opts, true, 'max');
    if ~isempty(Rk.xB)
        Rk.batchGlc = -Rk.xB(iGlc);  Rk.batchO2 = -Rk.xB(iO2);  Rk.batchEt = Rk.xB(iEt);
        Rk.maxViolation = max(Rk.maxViolation, couplingViolation(Rk.mB, Rk.xB));
    end
    [Rk.xC, Rk.mC] = pvChemostatSolve(m, Dchemo, opts);
    if ~isempty(Rk.xC)
        Rk.chemoOK  = true;
        Rk.chemoGlc = -Rk.xC(iGlc);  Rk.chemoO2 = -Rk.xC(iO2);  Rk.chemoEt = Rk.xC(iEt);
        Rk.maxViolation = max(Rk.maxViolation, couplingViolation(Rk.mC, Rk.xC));
    end
    gm = glucoseChemostatModel(m, opts);
    [Rk.onset, Rk.muMax, Rk.etTop, Rk.cls] = crabtreeTest(gm, gref, opts, mu0, cfg.s07_margin, cfg.s07_etohMin);
    Rk.curve = [];
    if Rk.muMax > 0, Rk.curve = chemostatSweep(gm, opts, Rk.muMax, label); end
end

function printTests(name, Rk)
    fprintf(['  %-58s batch mu %7.4f (glc %6.3g, O2 %6.3g, EtOH %6.3g) | chemostat %s | onset %7.4f, ' ...
             'mu_max %7.4f, EtOH %6.3g, %s\n'], name, Rk.batchMu, Rk.batchGlc, Rk.batchO2, Rk.batchEt, ...
        ternary(Rk.chemoOK, sprintf('glc %6.3g, O2 %6.3g, EtOH %6.3g', Rk.chemoGlc, Rk.chemoO2, Rk.chemoEt), ...
        'infeasible'), Rk.onset, Rk.muMax, Rk.etTop, Rk.cls);
end

function G = growthTest(m, c, glcMax, opts)
% PART 3: growth of one model in one condition (c from pvConditionList)
%   batch      maximal growth, glucose uptake <= glcMax, then minimal E_tot
%   chemostat  mu_max in the glucose chemostat; Sim 1 protocol at c.D
% xMax, mMax: solution and model at maximal growth; xD, mD: chemostat at D.
% glc, o2, et: at maximal growth (batch) or at D (chemostat).
    iGlc = strcmp(m.rxns, opts.rxnGlc);  iO2 = strcmp(m.rxns, opts.rxnO2);  iEt = strcmp(m.rxns, opts.rxnEtOH);
    G = struct('mu', 0, 'feasibleAtD', NaN, 'glc', NaN, 'o2', NaN, 'et', NaN, ...
               'xMax', [], 'mMax', m, 'xD', [], 'mD', m);
    if ~c.isChemo
        [G.xMax, G.mu, G.mMax] = pvBatchSolve(m, glcMax, opts, true, 'max');
        x = G.xMax;
    else
        gm = glucoseChemostatModel(m, opts);
        gm.c(:) = 0;  gm.c(strcmp(gm.rxns, opts.rxnBiomass)) = 1;
        s = optimizeCbModel(gm, 'max');
        G.mMax = gm;
        if s.stat == 1, G.mu = s.f;  G.xMax = s.x; end
        [G.xD, G.mD] = pvChemostatSolve(m, c.D, opts);
        G.feasibleAtD = double(~isempty(G.xD));
        x = G.xD;
    end
    if ~isempty(x), G.glc = -x(iGlc);  G.o2 = -x(iO2);  G.et = x(iEt); end
end

function [n, rows] = atBound(kind, m, x, info, exclude)
% PART 3: pools ('pools') or enzymes ('enzymes') at their measured bound in x
% rows: kind, name, measured bound, model value
    n = 0;  rows = cell(0, 4);
    if isempty(x), return; end
    switch kind
        case 'pools'
            cp = compartmentProtein(m, x);
            at = find(cp.poolAtBound(:))';
            for p = at
                rows(end+1, :) = {'pool', cp.poolNames{p}, cp.poolAllowance(p), cp.poolUsage(p)}; %#ok<AGROW>
            end
            n = numel(at);
        case 'enzymes'
            [G, U] = pvUsageByGene(m, x, exclude);
            [tf, loc] = ismember(info.gene, G);
            u = zeros(height(info), 1);  u(tf) = U(loc(tf));
            at = find(u >= info.measured * (1 - 1e-6) - 1e-9)';
            for i = at
                rows(end+1, :) = {'enzyme', info.gene{i}, info.measured(i), u(i)}; %#ok<AGROW>
            end
            n = numel(at);
    end
end

function v = couplingViolation(m, x)
% largest violation of the coupling constraints C x <= d (0 if none)
    v = 0;
    if isfield(m, 'C') && ~isempty(m.C) && ~isempty(x)
        r = m.C * x - m.d(:);
        L = m.dsense(:) == 'L';
        v = max([0; r(L)]);
    end
end

function out = ternary(c, a, b)
    if c, out = a; else, out = b; end
end
