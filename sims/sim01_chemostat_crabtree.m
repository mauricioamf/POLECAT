%% sim01_chemostat_crabtree.m
% Sim 1: glucose and 11 other carbon sources in the chemostat (Crabtree effect).
%
% For each carbon source and model (ecaYeast-GEM of cfg.modelVersion, and
% ecYeast-GEM with the same kcats): mu_max, then 20 growth rates D from 0 to
% 0.98 mu_max. At each D: minimal carbon uptake, uptake fixed to [0.95, 1.05]
% of it, then minimal total protein (prot_pool_exchange). Read-outs: exchange
% fluxes, protein budget E_tot / P_tot, enzyme mass, and the mitochondrial
% (m + mm) and cytosolic shares of the enzyme mass (ecaYeast-GEM only).
%
% Runs every model version in modelVersions ('uncalibrated', then 'calibrated'),
% one after the other; both are needed for Figure 2.
%
% Inputs:   models/ecYeastGEM_<kcats>.mat, models/ecYeastGEMComp_<kcats>_<version>.mat
% Outputs:  results/sim01/<kcats>_<version>_sim01_chemostat_all_carbon_sources.csv
%           results/sim01/<kcats>_<version>_sim01_*.png (fluxes, protein usage and
%           mitochondrial share per carbon source)
% Paper:    Figure 2 (figures/figure2_chemostat_fva.R)
% Requires: setup.m (solver), config, loadCompModel, compartmentProtein, resultFile

clc;clear
addpath(fileparts(fileparts(mfilename('fullpath'))));   % repository root (config.m)
repo = config();

s = settings;
s.matlab.appearance.figure.GraphicsTheme.TemporaryValue = "light";

tic

% Model versions to run, one after the other (both are used in Figure 2)
modelVersions = {'uncalibrated', 'calibrated'};   % 'uncalibrated' | 'calibrated' | 'expData'

for iVersion = 1:numel(modelVersions)
    clearvars -except repo modelVersions iVersion
    fprintf('\n===== Sim 1: %s model =====\n', modelVersions{iVersion});

    %% Load metabolic model and other data

    % Model version
    cfg.modelVersion = modelVersions{iVersion};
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
        fprintf('  %-4s phi = %.6f  pool bound B = %-9.4g <- %s\n', pn, ecModelComp.phiPools.phi.(pn), ...
            ecModelComp.phiPools.poolBound.(pn), strjoin(ecModelComp.phiPools.members{p}', ', '));
    end

    % Biomass reaction
    cfg.rxnBiomass = 'r_2111';

    % Carbon sources to test
    cfg.conditions = {'glucose','galactose','fructose','xylose', ...
                      'malate','citrate','glycerol','succinate', ...
                      'maltose','mannose','acetate','ethanol'};

    % Preferred exchange IDs
    % Leave empty '' to auto-detect
    cfg.exchanges.glucose  = 'r_1714';
    cfg.exchanges.galactose = 'r_1710';
    cfg.exchanges.fructose = 'r_1709';
    cfg.exchanges.xylose = 'r_1718';
    cfg.exchanges.malate = 'r_1552';
    cfg.exchanges.citrate = 'r_1687';
    cfg.exchanges.glycerol = 'r_1808';
    cfg.exchanges.succinate = 'r_2056';
    cfg.exchanges.maltose = 'r_1931';
    cfg.exchanges.mannose = 'r_1715';
    cfg.exchanges.acetate = 'r_1634';
    cfg.exchanges.ethanol  = 'r_1761';
    cfg.exchanges.o2       = 'r_1992';
    cfg.exchanges.co2      = 'r_1672';

    % Output files
    cfg.outDir = fullfile(repo.results, 'sim01');
    if ~exist(cfg.outDir, 'dir')
        mkdir(cfg.outDir);
    end

    %% Simulation 1: Crabtree effect across carbon sources

    disp('============================================================');
    disp('Simulation 1: Crabtree effect');
    disp('============================================================');

    % Fixed exchange reactions to display in every panel
    rxnO2   = 'r_1992';
    rxnCO2  = 'r_1672';
    rxnEtOH = 'r_1761';

    % Models to run: the compartmentalized model and ecYeastGEM (same kcats)
    s1Models = {ecModelComp, ecModel};
    s1Names  = {cfg.modelTag, ['ecYeastGEM' cfg.kcats]};
    s1Labels = {'ecaYeastGEM', 'ecYeastGEM'};
    s1IsComp = [true, false];

    simChemo_rows = {};

    carbonFields = setdiff(fieldnames(cfg.exchanges), {'o2','co2'});

    for mi = 1:numel(s1Models)
    for c = 1:numel(cfg.conditions)

        condName = cfg.conditions{c};
        carbonRxn = cfg.exchanges.(condName);

        fprintf('\n[%s] Running chemostat simulation for %s (%s)\n', s1Labels{mi}, condName, carbonRxn);

        modelChemo = s1Models{mi};   % phi already in S for the compartmentalized model (Step 2)

        % Allow only selected carbon source uptake
        for k = 1:numel(carbonFields)
            otherCarbon = cfg.exchanges.(carbonFields{k});
            modelChemo = changeRxnBounds(modelChemo, otherCarbon, 0, 'l');
        end

        modelChemo = changeRxnBounds(modelChemo, carbonRxn, -1000, 'l');

        % Estimate max feasible growth for this carbon source
        modelMax = modelChemo;
        modelMax = changeObjective(modelMax, cfg.rxnBiomass);

        solMax = optimizeCbModel(modelMax, 'max');

        if isempty(solMax) || ~isfield(solMax, 'f') || isempty(solMax.f) || ...
                isnan(solMax.f) || solMax.f <= 0
            warning('No feasible max-growth solution for %s (%s). Skipping.', condName, s1Labels{mi});
            continue;
        end

        mu_max = solMax.f;

        % Use condition-specific feasible chemostat grid
        gRate_cond = linspace(0, 0.98 * mu_max, 20);

        fprintf('  Max growth = %.5f; testing growth range %.5f to %.5f\n', ...
            mu_max, min(gRate_cond), max(gRate_cond));

        % Objective: minimize carbon uptake by maximizing the carbon exchange
        % flux, since uptake is negative.
        modelChemo.c = zeros(size(modelChemo.rxns));
        modelChemo = changeObjective(modelChemo, carbonRxn, 1);

        carbon_idx = getIndexes(modelChemo, carbonRxn, 'rxns');

        for i = 1:numel(gRate_cond)

            tempModel = modelChemo;

            % Close side exchanges, except if one of them is the selected carbon source
            sideRxns = {'r_1634','r_1631','r_2033'};

            for s = 1:numel(sideRxns)
                if ~strcmp(sideRxns{s}, carbonRxn)
                    tempModel = changeRxnBounds(tempModel, sideRxns{s}, 0, 'b');
                end
            end

            % Step 1: impose growth and minimize carbon uptake
            tempModel = changeRxnBounds(tempModel, cfg.rxnBiomass, gRate_cond(i), 'l');

            solution = optimizeCbModel(tempModel);

            if isempty(solution) || ~isfield(solution, 'x') || isempty(solution.x)
                continue;
            end

            % Fix carbon uptake close to optimum
            tempModel = changeRxnBounds(tempModel, carbonRxn, solution.x(carbon_idx) * 1.05, 'l');
            tempModel = changeRxnBounds(tempModel, carbonRxn, solution.x(carbon_idx) * 0.95, 'u');

            % Step 2: minimize total protein usage.
            tempModel.c(:) = 0;
            poolIdx = strcmp(tempModel.rxns, 'prot_pool_exchange');
            tempModel.c(poolIdx) = 1;

            solution2 = optimizeCbModel(tempModel);

            if isempty(solution2) || ~isfield(solution2, 'x') || isempty(solution2.x)
                continue;
            end

            vCarbon = solution2.x(getIndexes(tempModel, carbonRxn, 'rxns'));
            vO2     = solution2.x(getIndexes(tempModel, rxnO2, 'rxns'));
            vCO2    = solution2.x(getIndexes(tempModel, rxnCO2, 'rxns'));
            vEtOH   = solution2.x(getIndexes(tempModel, rxnEtOH, 'rxns'));

            poolRxn = getIndexes(tempModel, 'prot_pool_exchange', 'rxns');
            ptot    = abs(tempModel.lb(poolRxn));
            vPool   = solution2.x(poolRxn);

            totalProteinFraction = abs(vPool) / ptot;    % weighted budget E_tot / P_tot

            if s1IsComp(mi)
                % Enzyme mass per compartment [mg gDW^-1] and its share of the total
                % enzyme mass (E_tot is the phi-weighted budget, not the mass).
                % Mitochondrion = matrix (m) + inner membrane (mm).
                cp = compartmentProtein(tempModel, solution2.x);

                enzymeMassFraction = cp.enzymeTotal / ptot;  % total enzyme mass / P_tot
                mitoAmount = sum(cp.amount(ismember(cp.compNames, {'m','mm'})));
                cytoAmount = sum(cp.amount(strcmp(cp.compNames, 'c')));
                mitoShare  = mitoAmount / cp.enzymeTotal;
                cytoShare  = cytoAmount / cp.enzymeTotal;
            else
                % ecYeastGEM: no phi, so the budget is the enzyme mass; its usage
                % reactions carry no compartment, so there is no mito/cyto split.
                enzymeMassFraction = totalProteinFraction;
                mitoAmount = NaN;  mitoShare = NaN;
                cytoAmount = NaN;  cytoShare = NaN;
            end

            simChemo_rows(end+1,:) = { ...
                s1Names{mi}, condName, gRate_cond(i), mu_max, ...
                abs(vCarbon), abs(vO2), abs(vCO2), abs(vEtOH), ...
                totalProteinFraction, enzymeMassFraction, ...
                mitoAmount, mitoShare, ...
                cytoAmount, cytoShare ...
                };
        end
    end
    end

    simChemo_results = cell2table(simChemo_rows, 'VariableNames', ...
        {'model','condition','growthRate','muMax', ...
         'carbonFlux','oxygenFlux','co2Flux','ethanolFlux', ...
         'totalProteinUsageFraction','enzymeMassFraction', ...
         'mitoProtein','mitoProteinShare', ...
         'cytoProtein','cytoProteinShare'});

    writetable(simChemo_results, resultFile(cfg, 'sim01_chemostat_all_carbon_sources.csv'));

    % Plot chemostat simulation for all carbon sources
    nCond = numel(cfg.conditions);
    nCols = ceil(sqrt(nCond));
    nRows = ceil(nCond / nCols);

    % One flux figure and one protein-usage figure per model
    for mi = 1:numel(s1Names)

        fig0 = figure('Name', sprintf('Sim 1: fluxes over growth (%s)', s1Labels{mi}));
        t = tiledlayout(nRows, nCols, 'TileSpacing', 'compact', 'Padding', 'compact');

        for c = 1:numel(cfg.conditions)

            condName = cfg.conditions{c};

            nexttile;
            hold on;

            idx = strcmp(simChemo_results.model, s1Names{mi}) & strcmp(simChemo_results.condition, condName);
            tmp = simChemo_results(idx,:);

            if ~isempty(tmp)
                tmp = sortrows(tmp, 'growthRate');

                plot(tmp.growthRate, tmp.carbonFlux,  'LineWidth', 2, 'DisplayName', 'Carbon source');
                plot(tmp.growthRate, tmp.oxygenFlux,  'LineWidth', 2, 'DisplayName', 'O_2');
                plot(tmp.growthRate, tmp.co2Flux,     'LineWidth', 2, 'DisplayName', 'CO_2');
                plot(tmp.growthRate, tmp.ethanolFlux, 'LineWidth', 2, 'DisplayName', 'Ethanol');
            end

            title(condName);
            xlabel('Growth rate \mu (h^{-1})');
            ylabel('Absolute flux (mmol/gDCWh)');
            grid on;
            box on;
        end

        title(t, sprintf('Chemostat simulation across carbon sources (%s)', s1Labels{mi}));
        lgd = legend('Location', 'eastoutside');
        lgd.Layout.Tile = 'east';

        saveas(fig0, resultFile(cfg, sprintf('sim01_chemostat_all_carbon_sources_%s.png', s1Labels{mi})));

        % Plot total protein usage fraction
        fig1 = figure('Name', sprintf('Sim 1: protein usage (%s)', s1Labels{mi}));
        t = tiledlayout(nRows, nCols, 'TileSpacing', 'compact', 'Padding', 'compact');

        for c = 1:numel(cfg.conditions)

            condName = cfg.conditions{c};

            nexttile;
            hold on;

            idx = strcmp(simChemo_results.model, s1Names{mi}) & strcmp(simChemo_results.condition, condName);
            tmp = simChemo_results(idx,:);

            if ~isempty(tmp)
                tmp = sortrows(tmp, 'growthRate');

                if s1IsComp(mi)
                    plot(tmp.growthRate, tmp.totalProteinUsageFraction, ...
                        'LineWidth', 2, 'DisplayName', 'Budget E_{tot} / P_{tot}');
                    plot(tmp.growthRate, tmp.enzymeMassFraction, '--', ...
                        'LineWidth', 2, 'DisplayName', 'Enzyme mass / P_{tot}');
                else
                    % ecYeastGEM: no phi, so the budget is the enzyme mass
                    plot(tmp.growthRate, tmp.totalProteinUsageFraction, ...
                        'LineWidth', 2, 'DisplayName', 'Budget = enzyme mass / P_{tot}');
                end
            end

            title(condName);
            xlabel('Growth rate \mu (h^{-1})');
            ylabel('Fraction of P_{tot}');
            if c == 1, legend('Location', 'best', 'FontSize', 6); end
            grid on;
            box on;
        end

        title(t, sprintf('Total protein-pool usage across carbon sources (%s)', s1Labels{mi}));

        saveas(fig1, resultFile(cfg, sprintf('sim01_chemostat_protein_usage_%s.png', s1Labels{mi})));
    end

    % Plot mitochondrial share of enzyme protein (m + mm)
    fig2 = figure('Name', 'Sim 1: mito protein share');
    t = tiledlayout(nRows, nCols, 'TileSpacing', 'compact', 'Padding', 'compact');

    for c = 1:numel(cfg.conditions)

        condName = cfg.conditions{c};

        nexttile;
        hold on;

        % Only the compartmentalized model has a mitochondrial share
        idx = ismember(simChemo_results.model, s1Names(s1IsComp)) & strcmp(simChemo_results.condition, condName);
        tmp = simChemo_results(idx,:);

        if ~isempty(tmp)
            tmp = sortrows(tmp, 'growthRate');

            plot(tmp.growthRate, tmp.mitoProteinShare, ...
                'LineWidth', 2, 'DisplayName', 'Mitochondrial protein share');
        end

        title(condName);
        xlabel('Growth rate \mu (h^{-1})');
        ylabel('Mito share of enzyme mass');
        ylim([0 1.05]);
        grid on;
        box on;
    end

    title(t, 'Mitochondrial share of enzyme protein (m + mm)');

    saveas(fig2, resultFile(cfg, 'sim01_mito_protein_share.png'));
end
