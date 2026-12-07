%% sim06_pool_shares.m
% Sim 6: pool shares, total enzyme mass and the protein budget against the
% proteomics. PART 1 in all conditions, PARTS 2 and 3 in the reference
% conditions of Sim 5.
%
% Data, compartment map and simulations as in Sim 5 (batch: minimal medium,
% glucose uptake fixed, maximal growth, then minimal E_tot; chemostat: Sim 1
% protocol at the dilution rate). Measured per pool (pvPoolMeasures):
%   R_p  ProMassRatio summed over the pool's data compartments
%   M_p  measured mass of the model's enzymes annotated to the pool (a gene in
%        several pools split equally) [mg gDW^-1]
% Model per pool (pvPoolMass): E_p, the enzyme mass of the pool, split into the
% enzymes with a gene and prot_standard (no gene, no measured counterpart).
%
% PART 1  shares, in every condition kept by the rules of Sim 7 PART 3
%         (pvConditionList, cfg.s06_condRules; skipped conditions are listed
%         with the reason):
%                  E_p / sum_q E_q  (enzymes with a gene)  against
%                  R_p / sum_q R_q  (rescaled to sum 1 over the mapped pools) and
%                  M_p / sum_q M_q
%         Pearson r, Spearman rho and the share mismatch 1/2 sum_p |difference|
%         over the pools. Batch: glucose uptake fixed at the condition's
%         measured |qGlucose| (cfg.pv_batchGlucose if none); chemostat: at the
%         condition's dilution rate.
% PARTS 2 and 3: batch reference (glucose cfg.pv_batchGlucose) and chemostat
%         reference, as in Sim 5.
% PART 2  totals:  sum_p E_p  against  the measured mass of the model's
%                  enzymes (sum_p M_p plus the model's enzymes not annotated to a
%                  mapped pool); also the measured mass of all genes, and P_tot
% PART 3  budget:  E_tot = sum_p phi_p E_p (<= P_tot)  against  the measured
%                  budget sum_p phi_p M_p (phi_p of the model; the model's
%                  enzymes not in a mapped pool are reported apart). For
%                  ecYeastGEM (no pools, all weights 1): E_tot = enzyme mass,
%                  measured budget = measured mass of the model's enzymes.
%
% Outputs (results/sim06, names start with cfg.modelTag, resultFile):
%   <tag>_sim06_conditions.csv                   PART 1: all conditions, kept or skipped (reason)
%   <tag>_sim06_shares.csv                       PART 1: per condition, model and pool
%   <tag>_sim06_share_correlations.csv           PART 1: per condition and model
%   <tag>_sim06_totals.csv                       PART 2 and 3
%   <tag>_sim06_compartment_map.csv
%   <tag>_sim06_shares_violin.png                PART 1: distribution of the shares per pool
%   <tag>_sim06_share_mismatch.png               PART 1: all conditions at a glance
%   <tag>_sim06_totals.png                       PART 2 and 3
%
% Inputs:   models/ecYeastGEM_<kcats>.mat, models/ecYeastGEMComp_<kcats>_<version>.mat,
%           data/protein_database/*.csv (Lu et al. 2026, see data/README.md)
% Paper:    Figure 4 (figures/figure4_proteomics.R reads <kcats>_sim06_shares.csv)
% Requires: setup.m (solver), config, pvLoadData, pvSelectSamples, pvSampleMeans, pvConditionList, pvPoolMap,
% pvPoolMeasures, pvPoolMass, pvUsageByGene, pvBatchSolve, pvChemostatSolve,
% pvCorrelation, pvLoadGecko, loadCompModel, chemostatOptions,
% glucoseChemostatModel, resultFile.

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

cfg.pv_dataDir = repo.proteomics;                         % as Sim 5
cfg.pv_files   = struct('annotation', 'compartment_annotation_refine.csv', ...
                        'physiology', 'physiology_collection_v2.csv', ...
                        'mass',       'mass_fraction_combine_v2.csv', ...
                        'compRatio',  'ProMassRatio_across_compartment_combine.csv');
cfg.pv_refBatch     = 'Glucose_phase';   % condition_unique, or DBIDs, e.g. {'P1','P2','P3'}
cfg.pv_refChemo     = 'REF';            % 'auto', a condition_unique, or DBIDs
cfg.pv_chemoD       = 0.3;               % h^-1, target dilution rate for 'auto'
cfg.pv_batchGlucose = 10;                % mmol gDW^-1 h^-1, batch glucose uptake
cfg.pv_minEtot      = true;              % batch: minimal E_tot at maximal growth
cfg.pv_massScale    = 1000;              % data g gDW^-1 -> mg gDW^-1 (model units)
cfg.pv_excludeProt  = {'standard'};      % GECKO pseudo-enzymes without a gene (prot_standard)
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
cfg.pv_physCols = struct('glucose', 'qGlucose');   % physiology_collection_v2.csv: batch glucose uptake
% PART 1: which conditions are simulated (as Sim 7 PART 3)
% cfg.s06_condRules = struct( ...
%     'skipPattern',      'diauxic|stationary|ethanol', ...   % condition_unique, regexpi: not growth on glucose
%     'nitrogenCol',      'Nitrogen_source', ...
%     'nitrogenPattern',  'NH4|ammonium', ...                 % nitrogen source simulated
%     'limitationCol',    'limiting_nutrient', ...
%     'carbonLimPattern', 'gluc|carbon');                     % chemostat limitation simulated

cfg.s06_condRules = struct( ...
    'skipPattern', ['diauxic|stationary|ethanol|maltose|oleate|fructose|sucrose|trehalose|lactate|' ...
                    'acetate|pryuvate|pyruvate|glycerol|galactose|raffinose|N_limit|_N\d|_P\d|' ...
                    'anaerobic|- O2|antimycin|cycloheximide|Rich'], ...   % condition_unique, regexpi: not growth on glucose
    'nitrogenCol',      'Nitrogen_source', ...
    'nitrogenPattern',  'NH4|ammonium', ...                 % nitrogen source simulated
    'limitationCol',    'limiting_nutrient', ...
    'carbonLimPattern', '^C$|gluc|carbon');                     % chemostat limitation simulated

opts = chemostatOptions();               % glucose chemostat medium and reaction IDs
opts.Ptot = 125;                         % mg gDW^-1

cfg.outDir = fullfile(repo.results, 'sim06');
if ~exist(cfg.outDir, 'dir'), mkdir(cfg.outDir); end

%% Data and reference conditions
fprintf('\n--- Data ---\n');
D = pvLoadData(cfg.pv_dataDir, cfg.pv_files, cfg.pv_massScale);
refSpec = {cfg.pv_refBatch, cfg.pv_refChemo};
ref = struct('name', {'batch', 'chemostat'});
for r = 1:2
    [ref(r).ids, ref(r).label, ref(r).D] = pvSelectSamples(D.phys, refSpec{r}, cfg.pv_chemoD);
    if isempty(ref(r).ids), fprintf('  %-9s reference: none found\n', ref(r).name); continue; end
    [ref(r).mass, ref(r).ratio, nRep] = pvSampleMeans(D, ref(r).ids);
    fprintf('  %-9s reference: %s (%s, %d replicates); sum of ProMassRatio %.4g\n', ref(r).name, ...
        ref(r).label, strjoin(ref(r).ids(:)', ','), nRep, sum(ref(r).ratio, 'omitnan'));
end
haveRef = ~cellfun(@isempty, {ref.ids});
Dchemo  = ref(2).D;
if haveRef(2) && ~isfinite(Dchemo), haveRef(2) = false; fprintf('  chemostat reference without dilution rate\n'); end
cols = find(haveRef);
if isempty(cols), error('No reference condition found.'); end

%% Models and simulations
fprintf('\n--- Models ---\n');
mods = struct('name', {}, 'label', {}, 'model', {}, 'x', {});
for k = 1:numel(cfg.pv_models)
    nm = cfg.pv_models{k};
    try
        if strcmp(nm, 'ecYeastGEM')
            m = pvLoadGecko(['ecYeastGEM_' cfg.kcats]);  lab = ['ecYeastGEM' cfg.kcats];
        else
            m = loadCompModel(nm, [], cfg.kcats);       lab = [nm upper(cfg.kcats(1)) cfg.kcats(2:end)];
        end
    catch ME
        fprintf('  %s: skipped (%s)\n', nm, ME.message);
        continue;
    end
    xs = cell(1, 2);
    if haveRef(1), xs{1} = pvBatchSolve(m, cfg.pv_batchGlucose, opts, cfg.pv_minEtot, 'fixed'); end
    if haveRef(2), xs{2} = pvChemostatSolve(m, Dchemo, opts); end
    fprintf('  %-24s batch %s, chemostat %s\n', lab, ternary(isempty(xs{1}), 'infeasible / not run', 'ok'), ...
        ternary(isempty(xs{2}), 'infeasible / not run', sprintf('ok (D = %.4f)', Dchemo)));
    mods(end+1) = struct('name', nm, 'label', lab, 'model', m, 'x', {xs}); %#ok<SAGROW>
end
nMod = numel(mods);
if nMod == 0, error('No model loaded.'); end
isComp = arrayfun(@(q) isfield(q.model, 'phiPools'), mods);
iComp  = find(isComp, 1);
if isempty(iComp), error('PART 1 and 3 need a compartment model in cfg.pv_models.'); end
PM = pvPoolMap(D, mods(iComp).model, cfg.pv_compMap);      % pools are the same in every version
pNames = PM.pNames;  nPool = PM.nPool;
writetable(PM.mapTbl, resultFile(cfg, 'sim06_compartment_map.csv'));
fprintf('  [%5.0f s]\n', toc(tStart));

%% Measured per pool
condNames = {'batch', 'chemostat'};
Mp = cell(1, 2);
for r = cols
    Mp{r} = pvPoolMeasures(PM, D, ref(r).mass, ref(r).ratio);
    unm = PM.mapTbl(strcmp(PM.mapTbl.pool, ''), :);
    [~, ir] = ismember(unm.dataCompartment, D.ratComps);
    ratOut = sum(ref(r).ratio(ir(ir > 0)), 'omitnan');
    fprintf('  %-9s ProMassRatio in mapped pools %.4g, left out %.4g (%s)\n', condNames{r}, ...
        sum(Mp{r}.ratio, 'omitnan'), ratOut, strjoin(unm.dataCompartment', ', '));
end

%% PART 1: shares per pool, all conditions
fprintf('\n--- PART 1: pool shares, all conditions ---\n');
[Cn, condTbl] = pvConditionList(D.phys, D.massCols, cfg.s06_condRules, cfg.pv_physCols);
kept = find(cellfun(@isempty, {Cn.reason}));
fprintf('  %d conditions, %d kept (%d batch, %d chemostat)\n', numel(Cn), numel(kept), ...
    nnz(~[Cn(kept).isChemo]), nnz([Cn(kept).isChemo]));
for i = find(~cellfun(@isempty, {Cn.reason}))
    fprintf('  skipped %-32s %s\n', Cn(i).name, Cn(i).reason);
end
nK     = numel(kept);
kComp  = find(isComp);
mNames = {'ratio share', 'mass share'};
condTbl.glucoseUsed = nan(height(condTbl), 1);
for k = kComp, condTbl.(['mu_' mods(k).label]) = nan(height(condTbl), 1); end
S = struct('name', {Cn(kept).name}, 'isChemo', {Cn(kept).isChemo}, 'setting', '', ...
           'ratio', [], 'mass', [], 'model', []);                 % shares, for the figures
shRows = cell(0, 10);  scRows = cell(0, 8);
for j = 1:nK
    c  = Cn(kept(j));
    md = ternary(c.isChemo, 'chemostat', 'batch');
    [mass, ratio] = pvSampleMeans(D, c.ids);
    Mc = pvPoolMeasures(PM, D, mass, ratio);
    rs = Mc.ratio / sum(Mc.ratio, 'omitnan');
    ms = Mc.mass  / sum(Mc.mass,  'omitnan');
    if c.isChemo
        S(j).setting = sprintf('chemostat, D = %.3g', c.D);
    else
        glc = cfg.pv_batchGlucose;
        if isfinite(c.meas.glucose) && c.meas.glucose ~= 0, glc = abs(c.meas.glucose); end
        condTbl.glucoseUsed(kept(j)) = glc;
        S(j).setting = sprintf('batch, glucose %.3g', glc);
    end
    S(j).ratio = rs;  S(j).mass = ms;  S(j).model = nan(nPool, nMod);
    misJ = nan(2, nMod);
    for k = kComp
        if c.isChemo
            x = pvChemostatSolve(mods(k).model, c.D, opts);  mu = c.D;
        else
            [x, mu] = pvBatchSolve(mods(k).model, glc, opts, cfg.pv_minEtot, 'fixed');
        end
        Ep = nan(nPool, 1);  es = nan(nPool, 1);
        if ~isempty(x)
            condTbl.(['mu_' mods(k).label])(kept(j)) = mu;
            Ep = pvPoolMass(mods(k).model, x, cfg.pv_excludeProt);
            es = Ep / sum(Ep);
        end
        S(j).model(:, k) = es;
        for p = 1:nPool
            shRows(end+1, :) = {c.name, md, mods(k).label, pNames{p}, Mc.ratio(p), rs(p), ...
                Mc.mass(p), ms(p), Ep(p), es(p)}; %#ok<SAGROW>
        end
        meas = {rs, ms};
        for mi = 1:2
            cc  = pvCorrelation(meas{mi}, es);
            dif = abs(es - meas{mi});
            mis = NaN;
            if any(isfinite(dif)), mis = sum(dif, 'omitnan') / 2; end
            misJ(mi, k) = mis;
            scRows(end+1, :) = {mods(k).label, c.name, md, mNames{mi}, cc.n, cc.pearson, cc.spearman, mis}; %#ok<SAGROW>
        end
    end
    fprintf('  %-32s %-24s share mismatch (ratio | mass): %s\n', c.name, S(j).setting, strjoin(arrayfun(@(k) ...
        sprintf('%s %.3f | %.3f', mods(k).label, misJ(1, k), misJ(2, k)), kComp, 'UniformOutput', false), ', '));
end
writetable(condTbl, resultFile(cfg, 'sim06_conditions.csv'));
writetable(cell2table(shRows, 'VariableNames', {'condition', 'growthMode', 'model', 'pool', 'R_p', ...
    'ratioShare', 'M_p', 'massShare', 'E_p', 'modelShare'}), resultFile(cfg, 'sim06_shares.csv'));
scTbl = cell2table(scRows, 'VariableNames', {'model', 'condition', 'growthMode', 'measured', 'nPools', ...
    'pearson', 'spearman', 'shareMismatch'});
writetable(scTbl, resultFile(cfg, 'sim06_share_correlations.csv'));
fprintf('  [%5.0f s]\n', toc(tStart));

%% PART 2 and PART 3: totals and budget
fprintf('\n--- PART 2: total enzyme mass, PART 3: budget ---\n');
tRows = cell(0, 17);
for r = cols
    M = Mp{r};
    for k = 1:nMod
        x = mods(k).x{r};
        m = mods(k).model;
        sumE = NaN;  sumEgene = NaN;  Etot = NaN;  EtotGene = NaN;  budget = M.modelTotal;  budgetUn = NaN;
        if isComp(k)
            phi = cellfun(@(n) m.phiPools.phi.(n), pNames);
            budget   = sum(phi .* M.mass);                       % sum_p phi_p M_p
            budgetUn = M.unassigned;
            if ~isempty(x)
                [Ep, EpAll, Etot] = pvPoolMass(m, x, cfg.pv_excludeProt);
                sumE = sum(EpAll);  sumEgene = sum(Ep);  EtotGene = sum(phi .* Ep);
            end
        elseif ~isempty(x)
            [~, U] = pvUsageByGene(m, x, cfg.pv_excludeProt);
            Etot = abs(x(strcmp(m.rxns, 'prot_pool_exchange')));
            sumE = Etot;  sumEgene = sum(U);  EtotGene = sumEgene;
        end
        tRows(end+1, :) = {mods(k).label, condNames{r}, sumE, sumEgene, sumE - sumEgene, ...
            M.modelTotal, sum(M.mass), M.unassigned, M.allTotal, opts.Ptot, ...
            Etot, EtotGene, Etot - EtotGene, budget, budgetUn, Etot / opts.Ptot, budget / opts.Ptot}; %#ok<SAGROW>
        fprintf(['  %-9s %-24s PART 2: sum E_p %8.3f (genes %8.3f) vs measured %8.3f (all genes %8.3f) | ' ...
                 'PART 3: E_tot %8.3f (genes %8.3f) vs measured budget %8.3f (+ %.3f not in a pool), P_tot %g\n'], ...
            condNames{r}, mods(k).label, sumE, sumEgene, M.modelTotal, M.allTotal, Etot, EtotGene, ...
            budget, ternary(isComp(k), M.unassigned, 0), opts.Ptot);
    end
end
totTbl = cell2table(tRows, 'VariableNames', {'model', 'condition', ...
    'sumE', 'sumE_genes', 'sumE_standard', 'measModelEnzymes', 'measInPools', 'measNotInPool', ...
    'measAllGenes', 'Ptot', 'Etot', 'Etot_genes', 'Etot_standard', 'measBudget', 'measBudgetNotInPool', ...
    'EtotPerPtot', 'measBudgetPerPtot'});
writetable(totTbl, resultFile(cfg, 'sim06_totals.csv'));

%% Figures

% 1. PART 1: pool shares across all conditions, one violin per pool and series
%    Violin = Gaussian kernel density over the conditions (Silverman bandwidth,
%    no toolbox needed), trimmed to the data range; black line = median;
%    dots = single conditions. Each violin is scaled to the same maximal width.
if nK > 0
    vLog   = true;                                   % log10 axis (the shares span orders of magnitude)
    serLab = [{'R_p / \Sigma R_p (measured)', 'M_p / \Sigma M_p (measured)'}, ...
    strcat('E_p / \Sigma E_p', {' '}, {mods(isComp).label})];
nSer   = numel(serLab);
V3     = nan(nPool, nK, nSer);                   % pool x condition x series
for j = 1:nK
    V3(:, j, :) = reshape([S(j).ratio, S(j).mass, S(j).model(:, isComp)], nPool, 1, nSer);
end
kde  = @(v, g, h) sum(exp(-0.5 * ((g(:) - v(:)') / h).^2), 2) / (numel(v) * h * sqrt(2 * pi));
wMax = 0.8 / nSer / 2;                           % half-width of a violin
clv  = lines(nSer);
figv = figure('Name', 'Sim 6: pool shares, all conditions');
tlv  = tiledlayout(1, 1, 'Padding', 'compact');
title(tlv, sprintf('PART 1: pool shares across %d conditions, measured and model (%s kcats)', ...
nK, cfg.kcats));
axv = nexttile;  hold(axv, 'on');
hS  = gobjects(1, nSer);  nZero = 0;
for p = 1:nPool
    for si = 1:nSer
        v = squeeze(V3(p, :, si));  v = v(isfinite(v));
    if vLog, nZero = nZero + nnz(v <= 0);  v = log10(v(v > 0)); end
        if isempty(v), continue; end
            x0  = p + (si - (nSer + 1) / 2) * 2 * wMax;
        med = median(v);  pts = v;
    if numel(v) > 1 && max(v) > min(v)
        h  = 1.06 * std(v) * numel(v)^(-1/5);
    g  = linspace(min(v), max(v), 100)';
f  = kde(v, g, h);  f = f / max(f) * wMax;
yy = g;
if vLog, yy = 10.^g; end
    hS(si) = patch(axv, [x0 - f; flipud(x0 + f)], [yy; flipud(yy)], clv(si, :), ...
    'FaceAlpha', 0.35, 'EdgeColor', clv(si, :), 'DisplayName', serLab{si});
else                                     % one value (or all equal): a flat line
    yv = v(1);
if vLog, yv = 10^yv; end
    hS(si) = plot(axv, x0 + [-1 1] * wMax, [yv yv], '-', 'Color', clv(si, :), ...
    'LineWidth', 2, 'DisplayName', serLab{si});
end
if vLog, med = 10^med;  pts = 10.^v; end
    plot(axv, x0 + [-0.8 0.8] * wMax, [med med], 'k-', 'LineWidth', 1.5, 'HandleVisibility', 'off');
scatter(axv, x0 * ones(size(pts)), pts, 6, 'k', 'filled', 'MarkerFaceAlpha', 0.3, ...
'HandleVisibility', 'off');
end
end
set(axv, 'XTick', 1:nPool, 'XTickLabel', pNames, 'TickLabelInterpreter', 'none');
xlim(axv, [0.5, nPool + 0.5]);
if vLog, set(axv, 'YScale', 'log'); end
    xlabel(axv, 'Pool');
ylabel(axv, 'Share of the mapped pools');
ok = isgraphics(hS);
legend(axv, hS(ok), serLab(ok), 'Location', 'eastoutside', 'Interpreter', 'tex');
grid(axv, 'on');  box(axv, 'on');
if nZero > 0, fprintf('  violin plot: %d zero shares not shown (log axis)\n', nZero); end
    saveas(figv, resultFile(cfg, 'sim06_shares_violin.png'));
end

% 2. PART 1 at a glance: share mismatch per condition
if nK > 0
    isChK = [S.isChemo];
    mk    = {'o', 's', '^', 'd', 'v'};
    figm  = figure('Name', 'Sim 6: share mismatch per condition');
    tlm   = tiledlayout(2, 1, 'TileSpacing', 'compact', 'Padding', 'compact');
    title(tlm, sprintf(['PART 1: share mismatch 1/2 \\Sigma_p |E_p/\\Sigma E_p - measured share| ' ...
        '(0 = same shares, 1 = no overlap; %s kcats)'], cfg.kcats));
    for mi = 1:2
        ax = nexttile;  hold(ax, 'on');
        for k = kComp
            y   = scTbl.shareMismatch(strcmp(scTbl.model, mods(k).label) & strcmp(scTbl.measured, mNames{mi}))';
            cl  = ax.ColorOrder(1 + mod(find(kComp == k) - 1, size(ax.ColorOrder, 1)), :);
            mkk = mk{1 + mod(find(kComp == k) - 1, numel(mk))};
            if any(~isChK)                                     % batch: open markers
                plot(ax, find(~isChK), y(~isChK), mkk, 'Color', cl, 'LineWidth', 1.2, ...
                    'DisplayName', [mods(k).label ', batch']);
            end
            if any(isChK)                                      % chemostat: filled markers
                plot(ax, find(isChK), y(isChK), mkk, 'Color', cl, 'MarkerFaceColor', cl, ...
                    'DisplayName', [mods(k).label ', chemostat']);
            end
        end
        set(ax, 'XTick', 1:nK, 'XTickLabel', {S.name}, 'TickLabelInterpreter', 'none', 'FontSize', 7);
        xtickangle(ax, 90);
        xlim(ax, [0.5, nK + 0.5]);
        ylabel(ax, sprintf('Mismatch vs %s', mNames{mi}));
        title(ax, ternary(mi == 1, 'Against R_p / \Sigma R_p (ProMassRatio)', ...
            'Against M_p / \Sigma M_p (measured mass of the model''s enzymes)'));
        legend(ax, 'Location', 'best', 'FontSize', 7, 'Interpreter', 'none');
        grid(ax, 'on');  box(ax, 'on');
    end
    saveas(figm, resultFile(cfg, 'sim06_share_mismatch.png'));
end

% 3. PART 2 and 3: totals and budget per model and reference condition
xl   = strcat(totTbl.model, {' '}, totTbl.condition);
xc   = categorical(xl, xl);
fig2 = figure('Name', 'Sim 6: totals and budget');
tl2  = tiledlayout(1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
title(tl2, sprintf('PARTS 2 and 3: enzyme mass and protein budget, model vs measured (%s kcats)', cfg.kcats));

nexttile;  hold on
bar(xc, [totTbl.sumE_genes, totTbl.sumE_standard], 'stacked');
plot(xc, totTbl.measModelEnzymes, 'kd', 'MarkerFaceColor', 'k', 'MarkerSize', 7);
plot(xc, totTbl.measAllGenes, 'ko', 'MarkerSize', 7);
yline(opts.Ptot, 'k--', 'P_{tot}', 'HandleVisibility', 'off');
ylabel('mg gDW^{-1}');
title('PART 2: \Sigma E_p vs measured mass of the model''s enzymes');
legend({'\Sigma E_p, enzymes with a gene', '\Sigma E_p, prot\_standard', ...
    'measured, model''s enzymes', 'measured, all genes'}, 'Location', 'best', 'FontSize', 7);
grid on; box on

nexttile;  hold on
bar(xc, [totTbl.Etot_genes, totTbl.Etot_standard], 'stacked');
plot(xc, totTbl.measBudget, 'kd', 'MarkerFaceColor', 'k', 'MarkerSize', 7);
yline(opts.Ptot, 'k--', 'P_{tot}', 'HandleVisibility', 'off');
ylabel('mg gDW^{-1}');
title('PART 3: E_{tot} = \Sigma \phi_p E_p vs measured budget \Sigma \phi_p M_p');
legend({'E_{tot}, enzymes with a gene', 'E_{tot}, prot\_standard', 'measured budget'}, ...
    'Location', 'best', 'FontSize', 7);
grid on; box on
saveas(fig2, resultFile(cfg, 'sim06_totals.png'));

fprintf('\nSim 6 done in %.0f s -> %s\n', toc(tStart), cfg.outDir);

%% Local functions
function out = ternary(c, a, b)
    if c, out = a; else, out = b; end
end
