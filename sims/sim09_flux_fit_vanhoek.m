%% sim09_flux_fit_vanhoek.m
% Sim 9: glucose chemostat fluxes of van Hoek et al. 1998 against the models.
% At each measured dilution rate: (A) fixed growth, minimal glucose uptake, then
% minimal E_tot; (B) fixed growth, minimal weighted L1 distance to all measured
% exchange fluxes. Both on ecaYeast-GEM with and without its pool bounds, and
% (A) on ecYeast-GEM. Details in the section "Simulation 9" below.
%
% Inputs:   models/ecYeastGEM_<kcats>.mat, models/ecYeastGEMComp_<kcats>_<version>.mat,
%           data/vanHoek1998.tsv
% Outputs:  results/sim09/<kcats>_<version>_sim09_vanHoek1998.csv (predicted and
%           measured fluxes per variant and dilution rate), results/sim09/*.png
% Paper:    Figures S2 and S3 (figures/figureS2_vanhoek_fluxes.R,
%           figures/figureS3_vanhoek_protein.R), with cfg.modelVersion = 'calibrated'
% Requires: setup.m (solver), config, loadCompModel, setPhiCoefficients,
%           compartmentProtein, resultFile

clc;clear
addpath(fileparts(fileparts(mfilename('fullpath'))));   % repository root (config.m)
repo = config();

s = settings;
s.matlab.appearance.figure.GraphicsTheme.TemporaryValue = "light";

tic

%% Load metabolic model and other data

% Model version
cfg.modelVersion = 'calibrated';   % 'uncalibrated' | 'calibrated' | 'expData'
cfg.kcats        = 'relaxed';    % 'unrelaxed' | 'relaxed'

% Load GECKO model
load(fullfile(repo.models, ['ecYeastGEM_' cfg.kcats '.mat']))   % ecModel

% Load compartmentalized ecaYeastGEM of that version
[ecModelComp, cfg.modelTag] = loadCompModel(cfg.modelVersion, [], cfg.kcats);

%% Settings

% phi is written into S by Step 2 (Perktold et al. 2007 volume fractions,
% cell volume 86 um^3, Chan and Marshall 2014; cytosol = 1 - sum of the
% others; unmeasured compartments handled by the Step 2 strategy).
% To use other values here:
%   phi = completePhiCoefficients(measured, ecModelComp.phiPools.names, 'c', strategy, opts);
%   ecModelComp = setPhiCoefficients(ecModelComp, phi);
fprintf('phi in the model (strategy: %s):\n', ecModelComp.phiPools.strategy);
for p = 1:numel(ecModelComp.phiPools.names)
    pn = ecModelComp.phiPools.names{p};
    fprintf('  %-4s phi = %.6f   <- %s\n', pn, ecModelComp.phiPools.phi.(pn), ...
        strjoin(ecModelComp.phiPools.members{p}', ', '));
end

% Biomass reaction
cfg.rxnBiomass = 'r_2111';

% Output files
cfg.outDir = fullfile(repo.results, 'sim09');
if ~exist(cfg.outDir, 'dir')
    mkdir(cfg.outDir);
end

%% Simulation 9: fit to van Hoek et al. 1998 glucose chemostat data
%
% For each measured dilution rate, two objectives are solved:
%
% A) Standard GECKO: fix growth, minimise glucose uptake, then minimise the
%    total protein usage E_tot
% B) Min-distance: fix growth, minimise the weighted L1 deviation from all
%    measured exchange fluxes
%
% Each objective is run on the compartment model
%   with its pool bounds     E_tot,p = phi_p E_p <= B_p   ('-poolBounds')
%   without pool bounds      B_p = Inf for every pool     ('-noPoolBounds')
% phi is the same in both (Step 2), so every enzyme has the same price in the
% budget E_tot = sum_p phi_p E_p <= P_tot; the two differ only in the pool
% bounds B_p. For the 'uncalibrated' version, which has no pool bounds, the
% two are the same model. Objective A is also run on ecYeastGEM (GECKO), in
% the same medium. P_tot is the model's value in every variant.
%
% The min-distance LP augments the model with slack variables:
%
% v(j_i) - d_i^+ + d_i^- = target_i for each measured flux
% min sum_i w_i * (d_i^+ + d_i^-) (weighted L1 norm)
%
% Weights are 1/max(|target|, floor) so relative errors are penalised
% uniformly across large and small fluxes.

disp('============================================================');
disp('Simulation 9: van Hoek et al. 1998 glucose chemostat');
disp('============================================================');

% Load experimental data

% Semicolon-delimited, first two rows are headers
raw = readmatrix(fullfile(repo.data, 'vanHoek1998.tsv'), ...
    'FileType', 'text', 'Delimiter', ';', ...
    'NumHeaderLines', 2);

% Column order (from file header):
% r_2111 r_1992 r_1672 r_1714 r_1761 r_1634 r_2033 r_1808
% growth qO2 qCO2 qGlc qEtOH qAce qPyr qGly

exp_rxns = {'r_2111','r_1992','r_1672','r_1714','r_1761','r_1634','r_2033','r_1808'};
exp_names = {'growth','qO2','qCO2','qGlucose','qEtOH','qAcetate','qPyruvate','qGlycerol'};

% Sign convention: positive in data → model sign
% uptake (O2, glucose) → model flux negative → sign = -1
% export (CO2, EtOH, Ace, Pyr, Gly) → positive → sign = +1
% growth → positive → sign = +1
exp_signs = [+1, -1, +1, -1, +1, +1, +1, +1];

nDataPts = size(raw, 1);
nFluxes = numel(exp_rxns);

fprintf('Loaded %d data points, %d fluxes.\n', nDataPts, nFluxes);

% Measured target matrix (model sign convention)
targets = raw .* exp_signs; % nDataPts x nFluxes

% Growth is column 1; the remaining 7 are fit targets
fit_rxns = exp_rxns(2:end);
fit_names = exp_names(2:end);
fit_signs = exp_signs(2:end);
fit_targets = targets(:, 2:end); % nDataPts x 7
nFit = numel(fit_rxns);

% Model setup

% Glucose minimal medium, glucose uptake open.
% Applied to the compartment model AND to the GECKO model.
M9_components = ["r_1654","r_1992","r_2005","r_2060", ...
                 "r_1861","r_1832","r_2100","r_4593", ...
                 "r_4595","r_4596","r_4597","r_2049", ...
                 "r_4594","r_4600","r_2020"];

mdl = {ecModel, ecModelComp};
for k = 1:2
    exchangeIDs = mdl{k}.rxns(contains(mdl{k}.rxnNames, 'exchange'));
    exchangeIDs(contains(exchangeIDs, 'prot_pool')) = [];
    mdl{k} = changeRxnBounds(mdl{k}, exchangeIDs, 0, 'l');
    mdl{k} = changeRxnBounds(mdl{k}, M9_components, -1000, 'l');
    mdl{k} = changeRxnBounds(mdl{k}, 'r_1714', -1000, 'l'); % glucose open
end
modelGECKO = mdl{1};
modelBase  = mdl{2};                                   % with the pool bounds of the model version

% The same model without pool bounds: phi unchanged, B_p = Inf for every pool
modelNoB = setPhiCoefficients(modelBase, modelBase.phiPools.phi, Inf);

Pb = modelBase.phiPools;
hasBound = false(numel(Pb.names), 1);
if isfield(Pb, 'poolBound')
    hasBound = cellfun(@(n) isfield(Pb.poolBound, n) && isfinite(Pb.poolBound.(n)), Pb.names(:));
end
if any(hasBound)
    fprintf('Pool bounds B_p of the model version: %s\n', strjoin(cellfun(@(n) ...
        sprintf('%s %.4g', n, Pb.poolBound.(n)), Pb.names(hasBound), 'UniformOutput', false)', ', '));
else
    fprintf(['The model version has no pool bounds: the ''-poolBounds'' and ' ...
             '''-noPoolBounds'' variants are the same model.\n']);
end

% Reaction indices (the three models have the same reactions where needed)
biomass_idx_base = find(strcmp(modelBase.rxns, cfg.rxnBiomass), 1);
pool_idx_base = find(strcmp(modelBase.rxns, 'prot_pool_exchange'), 1);
Ptot_base = abs(modelBase.lb(pool_idx_base));

biomass_idx_GECKO = find(strcmp(modelGECKO.rxns, cfg.rxnBiomass), 1);
pool_idx_GECKO = find(strcmp(modelGECKO.rxns, 'prot_pool_exchange'), 1);
Ptot_GECKO = abs(modelGECKO.lb(pool_idx_GECKO));

fit_rxn_idx_base  = nan(nFit, 1);
fit_rxn_idx_GECKO = nan(nFit, 1);
for f = 1:nFit
    iB = find(strcmp(modelBase.rxns,  fit_rxns{f}), 1);
    iG = find(strcmp(modelGECKO.rxns, fit_rxns{f}), 1);
    if isempty(iB), error('Cannot find reaction %s in the compartment model.', fit_rxns{f}); end
    if isempty(iG), error('Cannot find reaction %s in the GECKO model.', fit_rxns{f}); end
    fit_rxn_idx_base(f)  = iB;
    fit_rxn_idx_GECKO(f) = iG;
end

% Compartments for the share read-out (compartmentProtein)
cp0 = compartmentProtein(modelBase, zeros(numel(modelBase.rxns), 1));
share_comp_names = cp0.compNames;
nShareComp = numel(share_comp_names);

fprintf('Model: %d rxns, %d mets, Ptot = %.4g (GECKO: %.4g)\n', ...
numel(modelBase.rxns), numel(modelBase.mets), Ptot_base, Ptot_GECKO);
fprintf('Fit targets: %s\n', strjoin(fit_names, ', '));

% Define the five variants
% useBounds = true : pool bounds B_p of the model version -> '-poolBounds'
% useBounds = false: no pool bounds (B_p = Inf)           -> '-noPoolBounds'
variants = struct();

variants(1).name = 'minProt-GECKO';
variants(1).useBounds = false;
variants(1).objective = 'minProt';
variants(1).modelType = 'GECKO';

variants(2).name = 'minDist-GECKO';
variants(2).useBounds = false;
variants(2).objective = 'minDist';
variants(2).modelType = 'GECKO';

variants(3).name = 'minProt-noPoolBounds';
variants(3).useBounds = false;
variants(3).objective = 'minProt';
variants(3).modelType = 'comp';

variants(4).name = 'minProt-poolBounds';
variants(4).useBounds = true;
variants(4).objective = 'minProt';
variants(4).modelType = 'comp';

variants(5).name = 'minDist-noPoolBounds';
variants(5).useBounds = false;
variants(5).objective = 'minDist';
variants(5).modelType = 'comp';

variants(6).name = 'minDist-poolBounds';
variants(6).useBounds = true;
variants(6).objective = 'minDist';
variants(6).modelType = 'comp';

nVariants = numel(variants);
best = 'minDist-poolBounds';             % variant shown in the Crabtree figures

% Weight vector for min-distance L1 objective
% w_i = 1 / max(|target_i|, floor)
% Normalises so 10% error on a large flux ≈ 10% error on a small one.

weight_floor = 0.01; % mmol/gDW/h

% Solve loop

% Storage
all_rows = {};

fprintf('\nStarting calibration sweep: %d data points x %d variants\n', ...
nDataPts, nVariants);

for d = 1:nDataPts

    mu_exp = raw(d, 1); % measured growth rate
    fprintf('\n=== mu = %.4f h^-1 (%d/%d) ===\n', mu_exp, d, nDataPts);

    for vi = 1:nVariants

        vname = variants(vi).name;
        fprintf(' Variant: %s ... ', vname);

        % Model of this variant
        if strcmp(variants(vi).modelType, 'GECKO')
            modelCal = modelGECKO;
            biomass_idx = biomass_idx_GECKO;
            pool_idx = pool_idx_GECKO;
            fit_rxn_idx = fit_rxn_idx_GECKO;
            Ptot = Ptot_GECKO;
        else
            if variants(vi).useBounds
                modelCal = modelBase;        % pool bounds of the model version
            else
                modelCal = modelNoB;         % no pool bounds, same phi
            end
            biomass_idx = biomass_idx_base;
            pool_idx = pool_idx_base;
            fit_rxn_idx = fit_rxn_idx_base;
            Ptot = Ptot_base;
        end

        % Fix growth rate
        modelCal.lb(biomass_idx) = mu_exp;
        modelCal.ub(biomass_idx) = mu_exp;

        % Objective A: minimise total protein usage
        if strcmp(variants(vi).objective, 'minProt')

            % Step 1: minimise glucose uptake at fixed growth
            glc_idx = find(strcmp(modelCal.rxns, 'r_1714'), 1);

            if isempty(glc_idx)
                error('Could not find glucose exchange reaction r_1714.');
            end

            modelStep1 = modelCal;

            modelStep1.c(:) = 0;
            modelStep1.c(glc_idx) = 1;

            % Glucose uptake is negative.
            % Maximising the flux pushes it toward 0,
            % giving the minimal required uptake.

            sol_glc = optimizeCbModel(modelStep1);

            if isempty(sol_glc.x) || ~strcmpi(sol_glc.origStat, 'OPTIMAL')
                sol = struct();
                sol.x = [];
                sol.f = NaN;
                sol.origStat = 'INFEASIBLE';
            else

                v_glc_opt = sol_glc.x(glc_idx);

                % Step 2: fix glucose uptake and minimise protein usage
                modelStep2 = modelCal;

                modelStep2.lb(glc_idx) = v_glc_opt;
                modelStep2.ub(glc_idx) = v_glc_opt;

                modelStep2.c(:) = 0;
                modelStep2.c(pool_idx) = 1;

                % prot_pool_exchange is negative.
                % Maximising it pushes toward 0,
                % minimizing total protein usage.

                sol = optimizeCbModel(modelStep2);
            end

        % Objective B: minimise L1 distance to measured fluxes
        elseif strcmp(variants(vi).objective, 'minDist')

            % Build augmented LP
            nRxns = numel(modelCal.rxns);
            nMets = numel(modelCal.mets);

            % Targets for this data point (model sign convention)
            tgt = fit_targets(d, :)'; % nFit x 1

            % Weights
            w = 1 ./ max(abs(tgt), weight_floor);

            % A_measured: nFit x nRxns selection matrix
            A_meas = sparse((1:nFit)', fit_rxn_idx, 1, nFit, nRxns);

            % Augmented constraint matrix:
            % [S, 0, 0 ] [v ] [b ]
            % [A_meas, -I_nFit, I_nFit] [d+ ] = [tgt ]
            % [d- ]

            LP.A = [modelCal.S, sparse(nMets, nFit), sparse(nMets, nFit); ...
            A_meas, -speye(nFit), speye(nFit)];

            LP.b = [modelCal.b; tgt];

            LP.csense = [repmat('E', nMets, 1); repmat('E', nFit, 1)];

            LP.lb = [modelCal.lb; zeros(nFit, 1); zeros(nFit, 1)];
            LP.ub = [modelCal.ub; 1000*ones(nFit, 1); 1000*ones(nFit, 1)];

            % Objective: min sum w_i*(d+_i + d-_i)
            LP.c = [zeros(nRxns, 1); w; w];
            LP.osense = 1; % minimise

            sol_lp = solveCobraLP(LP);

            % Convert to optimizeCbModel-like struct for uniform handling
            sol = struct();
            if sol_lp.stat == 1
                sol.x = sol_lp.full(1:nRxns);
                sol.f = modelCal.lb(biomass_idx); % growth is fixed
                sol.origStat = 'OPTIMAL';

                d_plus = sol_lp.full(nRxns+1 : nRxns+nFit);
                d_minus = sol_lp.full(nRxns+nFit+1 : nRxns+2*nFit);
                total_dev = sum(w .* (d_plus + d_minus));
            else
                sol.x = [];
                sol.f = NaN;
                sol.origStat = 'INFEASIBLE';
                d_plus = nan(nFit, 1);
                d_minus = nan(nFit, 1);
                total_dev = NaN;
            end
        end

        % Extract results
        if isempty(sol.x) || ~strcmpi(sol.origStat, 'OPTIMAL')
            fprintf('INFEASIBLE\n');

            row = {vname, mu_exp, NaN, NaN, NaN, NaN};
            for f = 1:nFit
                row = [row, {NaN, raw(d, f+1), NaN}];
            end
            for p = 1:nShareComp
                row = [row, {NaN}];
            end
            all_rows(end+1, :) = row;
            continue;
        end

        v = sol.x;

        % Protein usage
        prot_usage = abs(v(pool_idx));

        % Predicted fluxes for measured reactions (convert back to positive rates)
        pred_fluxes = v(fit_rxn_idx) ./ fit_signs'; % undo sign → positive rates

        % Share of enzyme mass per compartment, E_c / sum_c E_c
        % (mitochondrion = m + mm). Not defined for the GECKO model.
        if strcmp(variants(vi).modelType, 'GECKO')
            share_sol  = nan(nShareComp,1);
            mito_share = NaN;
        else
            cp = compartmentProtein(modelCal, v);
            share_sol  = cp.share;
            mito_share = sum(cp.share(ismember(cp.compNames, {'m','mm'})));
        end

        % Total weighted deviation (for minDist; compute for minProt too)
        if strcmp(variants(vi).objective, 'minProt')
            deviations = abs(pred_fluxes - raw(d, 2:end)');
            total_dev = sum(deviations ./ max(abs(raw(d, 2:end)'), weight_floor));
        end

        fprintf('OK prot=%.1f mito share=%.4f L1dev=%.3f\n', ...
        prot_usage, mito_share, total_dev);

        % Build result row
        row = {vname, mu_exp, prot_usage, mito_share, total_dev, ...
        prot_usage / Ptot}; % fraction of the protein budget
        for f = 1:nFit
            row = [row, {pred_fluxes(f), raw(d, f+1), ...
            pred_fluxes(f) - raw(d, f+1)}];
        end
        for p = 1:nShareComp
            row = [row, {share_sol(p)}];
        end
        all_rows(end+1, :) = row;
    end
end

% Build results table
colNames = {'variant', 'mu_exp', 'prot_usage', 'mito_share', 'L1_deviation', 'prot_fraction'};
for f = 1:nFit
    colNames = [colNames, ...
    {sprintf('%s_pred', fit_names{f}), ...
    sprintf('%s_exp', fit_names{f}), ...
    sprintf('%s_dev', fit_names{f})}];
end
for p = 1:nShareComp
    colNames = [colNames, {sprintf('share_%s', share_comp_names{p})}];
end

cal_results = cell2table(all_rows, 'VariableNames', colNames);

writetable(cal_results, resultFile(cfg, 'sim09_vanHoek1998.csv'));
fprintf('\nSaved -> sim09_vanHoek1998.csv\n');

% Plots
mu_vec = raw(:, 1);

% Helper to extract a variant's data as arrays
extractVariant = @(vtbl, vname, col) ...
vtbl.(col)(strcmp(vtbl.variant, vname));

vcolors = lines(nVariants);
vstyles = {'-', '--', '-.', ':', '-', '--'};

% Plot 1: Predicted vs measured fluxes (4 panels: O2, CO2, EtOH, Glc)
key_fluxes = {'qO2', 'qCO2', 'qEtOH', 'qGlucose'};
key_labels = {'O_2 uptake', 'CO_2 production', 'Ethanol production', 'Glucose uptake'};

figure('Name', 'Sim 9: flux comparison');
tl = tiledlayout(2, 2, 'Padding', 'compact', 'TileSpacing', 'compact');
title(tl, 'van Hoek 1998 glucose chemostat: model vs data');

for ki = 1:4
    nexttile; hold on;

    fname_exp = sprintf('%s_exp', key_fluxes{ki});
    fname_pred = sprintf('%s_pred', key_fluxes{ki});

    % Experimental data (same for all variants)
    exp_vals = raw(:, strcmp(exp_names, key_fluxes{ki}));

    plot(mu_vec, exp_vals, 'ko-', 'LineWidth', 2, 'MarkerSize', 8, ...
    'MarkerFaceColor', 'k', 'DisplayName', 'Experimental');

    % Each variant
    for vi = 1:nVariants
        pred = extractVariant(cal_results, variants(vi).name, fname_pred);

        plot(mu_vec, pred, ...
        vstyles{vi}, ...
        'LineWidth', 1.8, ...
        'Color', vcolors(vi,:), ...
        'DisplayName', variants(vi).name);
    end

    title(key_labels{ki});
    xlabel('Growth rate (h^{-1})');
    ylabel('Flux (mmol/gDW/h)');
    grid on;
    box on;

    if ki == 1
        legend('Location', 'best', 'FontSize', 7);
    end

    hold off;
end

saveas(gcf, resultFile(cfg, 'sim09_flux_comparison.png'));

% Plot 2: mitochondrial share and protein usage across growth rates
figure('Name', 'Sim 9: mito share and protein');
tl2 = tiledlayout(1, 2, 'Padding', 'compact');
title(tl2, 'Resource allocation across growth rates');

nexttile; hold on;
for vi = 1:nVariants
    phi_m_v = extractVariant(cal_results, variants(vi).name, 'mito_share');
    plot(mu_vec, phi_m_v, vstyles{vi}, 'LineWidth', 1.8, ...
        'Color', vcolors(vi,:), 'DisplayName', variants(vi).name);
end
xlabel('Growth rate (h^{-1})'); ylabel('(E_m + E_{mm}) / \Sigma_c E_c');
title('Mitochondrial share of enzyme mass'); grid on; box on;
legend('Location', 'best', 'FontSize', 7);
hold off;

nexttile; hold on;
for vi = 1:nVariants
    pf = extractVariant(cal_results, variants(vi).name, 'prot_fraction');
    plot(mu_vec, pf, vstyles{vi}, 'LineWidth', 1.8, ...
        'Color', vcolors(vi,:), 'DisplayName', variants(vi).name);
end
xlabel('Growth rate (h^{-1})'); ylabel('E_{tot} / P_{tot}');
title('Fraction of the protein budget used'); grid on; box on;
hold off;

saveas(gcf, resultFile(cfg, 'sim09_mito_share_protein.png'));

% Plot 3: Total L1 deviation per variant across growth rates
figure('Name', 'Sim 9: fit quality');
hold on;
for vi = 1:nVariants
    dev = extractVariant(cal_results, variants(vi).name, 'L1_deviation');
    plot(mu_vec, dev, vstyles{vi}, 'LineWidth', 1.8, ...
        'Color', vcolors(vi,:), 'DisplayName', variants(vi).name);
end
xlabel('Growth rate (h^{-1})');
ylabel('Weighted L1 deviation');
title('Fit quality: sum of relative absolute errors');
legend('Location', 'best');
grid on; box on; hold off;

saveas(gcf, resultFile(cfg, 'sim09_fit_quality.png'));

% Plot 4: Crabtree-style panel (experimental vs best-fit model)
figure('Name', 'Sim 9: Crabtree overlay');
tl4 = tiledlayout(2, 2, 'Padding', 'compact', 'TileSpacing', 'compact');
title(tl4, sprintf('Crabtree effect: experimental vs model (%s)', best), 'Interpreter', 'none');

for ki = 1:4
    nexttile; hold on;

    fname_exp  = sprintf('%s_exp',  key_fluxes{ki});
    fname_pred = sprintf('%s_pred', key_fluxes{ki});

    % measured values read by name (the panel order differs from the data file)
    plot(mu_vec, extractVariant(cal_results, best, fname_exp), 'ko-', 'LineWidth', 2, ...
        'MarkerFaceColor', 'k', 'DisplayName', 'Experimental');

    plot(mu_vec, extractVariant(cal_results, best, fname_pred), ...
        'b-', 'LineWidth', 1.5, 'DisplayName', 'Model');

    title(key_labels{ki});
    xlabel('Dilution rate (h^{-1})');
    ylabel('Flux (mmol/gDW/h)');
    grid on; box on;
    if ki == 1, legend('Location', 'best', 'FontSize', 7); end
    hold off;
end

saveas(gcf, resultFile(cfg, 'sim09_crabtree_overlay.png'));

% Plot 5: mitochondrial share vs growth with Crabtree transition marked
figure('Name', 'Sim 9: mito share at Crabtree');
tl5 = tiledlayout(1, 2, 'Padding', 'compact', 'TileSpacing', 'compact');
title(tl5, sprintf('Mitochondrial share and ethanol (%s)', best), 'Interpreter', 'none');

nexttile; hold on;
phi_m_best = extractVariant(cal_results, best, 'mito_share');
plot(mu_vec, phi_m_best, 'b-o', 'LineWidth', 2, 'MarkerSize', 6);
ylabel('(E_m + E_{mm}) / \Sigma_c E_c');
xlabel('Growth rate (h^{-1})');
title('Mitochondrial share of enzyme mass'); grid on; box on;
xline(0.28, '--k', 'Crabtree onset', 'LineWidth', 1);
hold off;

nexttile; hold on;
etoh_best  = extractVariant(cal_results, best, 'qEtOH_pred');
plot(mu_vec, etoh_best, 'r-s', 'LineWidth', 2, 'MarkerSize', 6);
ylabel('Ethanol (mmol/gDW/h)');
xlabel('Growth rate (h^{-1})');
title('Ethanol'); grid on; box on;
xline(0.28, '--k', 'Crabtree onset', 'LineWidth', 1);
hold off;

saveas(gcf, resultFile(cfg, 'sim09_mito_share_crabtree.png'));

fprintf('\nCalibration complete. All plots saved to %s\n', cfg.outDir);

toc
