%% sim03_mito_allocation.m
% Sim 3: mitochondrial enzyme allocation, for one model version.
%
%   Part A  enzyme protein per compartment and per pool at the reference phi,
%           for 12 carbon sources: outputs sim03a_*
%   Part B  growth sensitivity to the mitochondrial phi (pool bounds B_p kept
%           fixed): outputs sim03b_*
%
% Inputs:   models/ecYeastGEM_<kcats>.mat, models/ecYeastGEMComp_<kcats>_<version>.mat
% Outputs:  results/sim03/<kcats>_<version>_sim03a_{compartment_burden,enzyme_burden,
%           top_enzymes}.csv, ..._sim03b_growth_sensitivity.csv, and .png figures
% Paper:    Figure 3 (figures/figure3_mito_allocation.R), with cfg.modelVersion = 'calibrated'
% Requires: setup.m (solver), config, loadCompModel, applyCarbonSource,
%           compartmentProtein, setPhiCoefficients, completePhiCoefficients, resultFile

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

% Carbon uptake / oxygen uptake settings (default unless changed later)
cfg.carbonUptake = 10;   % mmol gDW^-1 h^-1 (applied as lower bound = -10)
cfg.o2Uptake     = 20;   % aerobic oxygen uptake bound
cfg.co2SecretionUB = 1000;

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
cfg.outDir = fullfile(repo.results, 'sim03');
if ~exist(cfg.outDir, 'dir')
    mkdir(cfg.outDir);
end

%% Part A: enzyme protein per compartment at the reference phi
% WT phi = the values Step 2 wrote into the model, with the pool bounds of
% the model version (none for 'uncalibrated'). Protein per compartment is the enzyme mass E_j = sum_i |v(usage)|
% [mg gDW^-1]; its share is E_j / sum_j E_j (cp.share). localConc is the
% implied density |v(usage)| / phi_p.

disp('============================================================');
disp('Sim 3, Part A: enzyme protein per compartment');
disp('============================================================');

sim03a_rows = {};
sim03a_enzyme_rows = {};

for c = 1:numel(cfg.conditions)
    condName = cfg.conditions{c};
    fprintf('\nCondition: %s\n', condName);

    % WT phi is already in S (Step 2)
    model_wtphi = ecModelComp;

    % Apply medium
    model_wtphi = applyCarbonSource(model_wtphi, condName, cfg);

    % Objective
    model_wtphi = changeObjective(model_wtphi, cfg.rxnBiomass);

    % Solve
    sol = optimizeCbModel(model_wtphi, 'max');

    if isempty(sol) || ~isfield(sol, 'f') || isempty(sol.f) || isnan(sol.f)
        mu = 0;
    else
        mu = sol.f;
    end

    fprintf('  Growth = %.5f\n', mu);

    if isempty(sol) || ~isfield(sol, 'x') || isempty(sol.x)
        warning('No solution for %s; skipping.', condName);
        continue;
    end

    % Enzyme protein per compartment and per enzyme
    cp = compartmentProtein(model_wtphi, sol.x);
    fprintf('  E_tot = %.3f, enzyme mass = %.3f mg gDW^-1, pools at their bound: %s (balance err %.1e)\n', ...
        cp.Etot, cp.enzymeTotal, strjoin(cp.poolNames(cp.poolAtBound)', ','), cp.balanceErr);

    % Store compartment-level results
    for i = 1:numel(cp.compNames)
        sim03a_rows(end+1,:) = { ...
            condName, mu, ...
            cp.compNames{i}, ...
            cp.amount(i), ...
            cp.share(i) ...
            }; %#ok<AGROW>
    end

    % Store enzyme-level results (active enzymes only)
    active = find(cp.usageAmount > 0);
    for k = 1:numel(active)
        i = active(k);
        sim03a_enzyme_rows(end+1,:) = { ...
            condName, mu, ...
            strrep(cp.usageRxns{i}, 'usage_prot_', ''), ...
            cp.usageComp{i}, ...
            cp.usageAmount(i), ...
            cp.usageLocal(i) ...
            }; %#ok<AGROW>
    end
end

sim03a_compartment = cell2table(sim03a_rows, 'VariableNames', ...
    {'condition','growth','compartment','protein','fractionOfTotal'});

sim03a_enzyme = cell2table(sim03a_enzyme_rows, 'VariableNames', ...
    {'condition','growth','enzyme','compartment','protein','localConc'});

writetable(sim03a_compartment, resultFile(cfg, 'sim03a_compartment_burden.csv'));
writetable(sim03a_enzyme, resultFile(cfg, 'sim03a_enzyme_burden.csv'));

% Top contributors per condition and compartment
topN = 15;
top_rows = {};

conds = unique(sim03a_enzyme.condition);
comps = unique(sim03a_enzyme.compartment);

for c = 1:numel(conds)
    for k = 1:numel(comps)
        idx = strcmp(sim03a_enzyme.condition, conds{c}) & strcmp(sim03a_enzyme.compartment, comps{k});
        tmp = sim03a_enzyme(idx,:);

        if isempty(tmp)
            continue;
        end

        tmp = sortrows(tmp, 'protein', 'descend');
        nShow = min(topN, height(tmp));
        tmp = tmp(1:nShow,:);

        for i = 1:height(tmp)
            top_rows(end+1,:) = { ...
                conds{c}, comps{k}, i, tmp.enzyme{i}, tmp.protein(i), tmp.localConc(i) ...
                }; 
        end
    end
end

sim03a_top = cell2table(top_rows, 'VariableNames', ...
    {'condition','compartment','rank','enzyme','protein','localConc'});

writetable(sim03a_top, resultFile(cfg, 'sim03a_top_enzymes.csv'));

% Plot Part A: enzyme mass per pool, i.e. per compartment (group) that
% carries a phi. Each pool sums its member compartments, so nothing is left
% out and the stacked bars sum to 1.
PA       = ecModelComp.phiPools;
poolList = PA.names(:)';
preferred = {'c','m','mm','er','n','v','lp'};
poolOrder = [preferred(ismember(preferred, poolList)), ...
             setdiff(poolList, preferred, 'stable')];
nPoolA   = numel(poolOrder);

% member compartments and phi of each pool, for the legend
poolMembers = cell(1, nPoolA);
poolLabel   = cell(1, nPoolA);
for j = 1:nPoolA
    k = find(strcmp(PA.names, poolOrder{j}), 1);
    poolMembers{j} = PA.members{k}(:)';
    if numel(poolMembers{j}) > 1
        poolLabel{j} = sprintf('%s: %s (\\phi = %.3g)', poolOrder{j}, ...
            strjoin(poolMembers{j}, ', '), PA.phi.(poolOrder{j}));
    else
        poolLabel{j} = sprintf('%s (\\phi = %.3g)', poolOrder{j}, PA.phi.(poolOrder{j}));
    end
end

% compartments that carry enzymes but belong to no pool (should be none)
noPool = setdiff(unique(sim03a_compartment.compartment), [poolMembers{:}]);
if ~isempty(noPool)
    warning('Compartments in no pool, not shown: %s', strjoin(noPool', ', '));
end

% Build matrices condition x pool: share of enzyme mass, and enzyme mass
condList  = cfg.conditions;
burdenMat = zeros(numel(condList), nPoolA);
massMat   = zeros(numel(condList), nPoolA);
for i = 1:numel(condList)
    for j = 1:nPoolA
        idx = strcmp(sim03a_compartment.condition, condList{i}) & ...
              ismember(sim03a_compartment.compartment, poolMembers{j});
        burdenMat(i,j) = sum(sim03a_compartment.fractionOfTotal(idx), 'omitnan');
        massMat(i,j)   = sum(sim03a_compartment.protein(idx), 'omitnan');
    end
end

fig3 = figure('Name', 'Sim 3A: pool shares');
bar(categorical(condList, condList), burdenMat, 'stacked');
ylabel('Share of enzyme mass (E_p / \Sigma E)');
title('Enzyme mass per pool by carbon source');
legend(poolLabel, 'Location', 'eastoutside');
grid on;
box on;

saveas(fig3, resultFile(cfg, 'sim03a_compartment_burden_stacked.png'));

% Mito/cyto ratio plot: mitochondrial pool(s) (holding m and mm) over the
% cytosolic pool (holding c)
jMito = cellfun(@(mem) any(ismember({'m','mm'}, mem)), poolMembers);
jCyto = cellfun(@(mem) any(strcmp(mem, 'c')), poolMembers);
mito_ratio = nan(numel(condList),1);
for i = 1:numel(condList)
    cval = sum(massMat(i, jCyto));
    if cval > 0
        mito_ratio(i) = sum(massMat(i, jMito)) / cval;
    end
end

fig3 = figure('Name', 'Sim 3A: mito cyto ratio');
bar(categorical(condList, condList), mito_ratio);
ylabel('Mitochondrial / cytosolic pool enzyme mass');
title('Relative mitochondrial enzyme mass');
grid on;
box on;

saveas(fig3, resultFile(cfg, 'sim03a_mito_cyto_ratio.png'));

%% Part B: growth sensitivity to the mitochondrial phi

disp('============================================================');
disp('Sim 3, Part B: growth sensitivity to mitochondrial allocation');
disp('============================================================');

% Reference phi = the values Step 2 wrote into the model (scale = 1). The
% scaled pool(s) are multiplied by the scale factor and the residual pool
% (cytosol) absorbs the difference, so phi still sums to 1. phi enters S as
% a coefficient (setPhiCoefficients). The pool bounds B_p of the model
% version (build/step3_calibrate_pool_bounds.m) are kept fixed: E_tot,p = phi_p E_p <= B_p, so
% the enzyme mass a bounded pool may hold, B_p / phi_p, grows as its phi
% shrinks ('uncalibrated': no bounds).
P         = ecModelComp.phiPools;
poolNames = P.names(:);
residual  = P.residualPool;
phi_ref   = P.phi;

% Pool holding each mitochondrial compartment. With the 'group' strategy m
% and mm share one pool (the whole organelle, which is what was measured),
% so only the whole-organelle test exists. With 'base'/'sample' they are
% separate pools and all three tests run.
inPool  = @(comp) poolNames{cellfun(@(mem) any(strcmp(mem, comp)), P.members)};
pool_m  = inPool('m');
pool_mm = inPool('mm');

% Three geometry tests:
%   matrix   - scale the pool holding m  (lumen)
%   membrane - scale the pool holding mm (cristae; ETC)
%   both     - scale both (whole organelle)
cfg.sim03b_tests = {'matrix','membrane','both'};
if strcmp(pool_m, pool_mm)
    fprintf(['m and mm share pool "%s" (Step 2 strategy ''%s''): only the ' ...
             'whole-organelle test (''both'') is defined.\n'], pool_m, P.strategy);
    cfg.sim03b_tests = {'both'};
end
targetPools = struct('matrix', {{pool_m}}, 'membrane', {{pool_mm}}, ...
                     'both', {unique({pool_m, pool_mm})});

fprintf('Reference phi: %s = %.6g, %s = %.6g, residual %s = %.6g\n', ...
    pool_m, phi_ref.(pool_m), pool_mm, phi_ref.(pool_mm), residual, phi_ref.(residual));

% phi scaling series
cfg.phi_m_scales = [ ...
    % 10.0 9.00 8.00 7.00 6.00 5.00 4.00 3.00 ...
    % 2.00 1.50 
    1.00 0.80 0.60 0.40 0.20 0.10 ...
    0.08 0.06 0.04 0.02 0.01 0.005 0.002 0.001];

sim03b_rows = {};
nTest = numel(cfg.sim03b_tests);
sim03b_sol_store = cell(numel(cfg.conditions), numel(cfg.phi_m_scales), nTest);
sim03b_phi_store = cell(numel(cfg.conditions), numel(cfg.phi_m_scales), nTest);

for t = 1:nTest
testName = cfg.sim03b_tests{t};
tp = targetPools.(testName);
fprintf('\n============ TEST: %s (pool(s): %s) ============\n', testName, strjoin(tp, ', '));

for c = 1:numel(cfg.conditions)
    condName = cfg.conditions{c};
    fprintf('\nCondition: %s\n', condName);

    for s = 1:numel(cfg.phi_m_scales)
        scale = cfg.phi_m_scales(s);

        % Scale the target pool(s); the residual pool takes what is left
        phi_vals = phi_ref;
        for q = 1:numel(tp)
            phi_vals.(tp{q}) = phi_ref.(tp{q}) * scale;
        end
        others = setdiff(poolNames, {residual});
        phi_vals.(residual) = 1 - sum(cellfun(@(n) phi_vals.(n), others));

        if phi_vals.(residual) <= 0
            error(['Scaled phi produced a non-positive residual (%s) at test %s, ' ...
                   'scale %.3f.'], residual, testName, scale);
        end

        % Write phi into S (normalized there); the stored pool bounds B_p are
        % kept, so the mass allowed in each bounded pool becomes B_p / phi_p
        model_phi = setPhiCoefficients(ecModelComp, phi_vals);

        % Apply the carbon-source condition
        model_phi = applyCarbonSource(model_phi, condName, cfg);

        % Ensure biomass is objective
        model_phi = changeObjective(model_phi, cfg.rxnBiomass);

        % Solve FBA
        sol = optimizeCbModel(model_phi, 'max');

        if isempty(sol) || ~isfield(sol, 'f') || isempty(sol.f) || isnan(sol.f)
            mu = 0;
        else
            mu = sol.f;
        end

        % Record selected exchange fluxes
        v_glc = getFluxValue(sol, model_phi, cfg.exchanges.glucose);
        v_gly = getFluxValue(sol, model_phi, cfg.exchanges.glycerol);
        v_etoh = getFluxValue(sol, model_phi, cfg.exchanges.ethanol);
        v_o2 = getFluxValue(sol, model_phi, cfg.exchanges.o2);
        v_co2 = getFluxValue(sol, model_phi, cfg.exchanges.co2);

        % Enzyme mass per compartment [mg gDW^-1] and its share of the total
        % enzyme mass, plus the implied density of the mitochondrial pool(s)
        % (pool mass / phi) and whether a tested pool is at its bound
        Etot = NaN; Emass = NaN; prot_m = NaN; prot_mm = NaN; prot_c = NaN;
        local_m = NaN; local_mm = NaN; atCap = false;
        if ~isempty(sol) && isfield(sol, 'x') && ~isempty(sol.x)
            cp = compartmentProtein(model_phi, sol.x);
            Etot     = cp.Etot;          % weighted budget sum phi E
            Emass    = cp.enzymeTotal;   % total enzyme mass
            atCap    = any(cp.poolAtBound(ismember(cp.poolNames, tp)));
            prot_m   = sum(cp.amount(strcmp(cp.compNames, 'm')));
            prot_mm  = sum(cp.amount(strcmp(cp.compNames, 'mm')));
            prot_c   = sum(cp.amount(strcmp(cp.compNames, 'c')));
            local_m  = cp.density(strcmp(cp.poolNames, pool_m));
            local_mm = cp.density(strcmp(cp.poolNames, pool_mm));
        end
        if Emass > 0
            mito_fraction = prot_m  / Emass;
            memb_fraction = prot_mm / Emass;
            cyto_fraction = prot_c  / Emass;
        else
            mito_fraction = NaN;
            memb_fraction = NaN;
            cyto_fraction = NaN;
        end

        % Store row (phi of every pool, in model.phiPools.names order)
        phiVec = cellfun(@(n) phi_vals.(n), poolNames);
        sim03b_rows(end+1,:) = [ ...
            {testName, condName, scale}, num2cell(phiVec'), ...
            {mu, v_glc, v_gly, v_etoh, v_o2, v_co2, ...
             Etot, Emass, prot_m, prot_mm, prot_c, ...
             mito_fraction, memb_fraction, cyto_fraction, ...
             local_m, local_mm, atCap} ]; 

        sim03b_sol_store{c,s,t} = sol;
        sim03b_phi_store{c,s,t} = phi_vals;

        fprintf(['  scale = %.3g | phi_%s = %.6g | phi_%s = %.6g | growth = %.5f | ' ...
                 'mito protein (m+mm) = %.4g | density %s = %.4g | at bound = %d\n'], ...
            scale, pool_m, phi_vals.(pool_m), pool_mm, phi_vals.(pool_mm), mu, ...
            prot_m + prot_mm, pool_m, local_m, atCap);
    end
end

end   % end test loop

phiCols = strcat('phi_', poolNames)';
sim03b_results = cell2table(sim03b_rows, 'VariableNames', [ ...
    {'test','condition','phi_m_scale'}, phiCols, ...
    {'growth','v_glucose','v_glycerol','v_ethanol','v_o2','v_co2', ...
     'Etot','enzymeMass','protein_m','protein_mm','protein_c', ...
     'mito_fraction','memb_fraction','cyto_fraction', ...
     'localConc_pool_m','localConc_pool_mm','mitoAtBound'}]);

% Normalize growth by each (test, condition) scale = 1.0 case
sim03b_results.growth_norm = nan(height(sim03b_results),1);
for t = 1:nTest
    testName = cfg.sim03b_tests{t};
    for c = 1:numel(cfg.conditions)
        condName = cfg.conditions{c};
        idx_cond = strcmp(sim03b_results.test, testName) & ...
                   strcmp(sim03b_results.condition, condName);
        idx_ref  = idx_cond & abs(sim03b_results.phi_m_scale - 1.0) < 1e-12;

        if any(idx_ref)
            mu_ref = sim03b_results.growth(idx_ref);
            if mu_ref(1) ~= 0
                sim03b_results.growth_norm(idx_cond) = ...
                    sim03b_results.growth(idx_cond) ./ mu_ref(1);
            end
        end
    end
end

writetable(sim03b_results, resultFile(cfg, 'sim03b_growth_sensitivity.csv'));

% Plot Part B: one panel per geometry test.
% 'matrix' vs 'membrane' only exist when m and mm are separate pools.
fig1 = figure('Name', 'Sim 3B: mito growth sensitivity');
tl1 = tiledlayout(1, nTest, 'Padding','compact','TileSpacing','compact');
title(tl1, 'Growth sensitivity to mitochondrial allocation');

for t = 1:nTest
    testName = cfg.sim03b_tests{t};
    nexttile; hold on;
    for c = 1:numel(cfg.conditions)
        condName = cfg.conditions{c};
        idx = strcmp(sim03b_results.test, testName) & ...
              strcmp(sim03b_results.condition, condName);
        plot(sim03b_results.phi_m_scale(idx), sim03b_results.growth_norm(idx), ...
            '-o', 'LineWidth', 1.5, 'MarkerSize', 4, 'DisplayName', condName);
    end
        xlabel('\phi scaling factor');
    ylabel('Normalized growth (\mu / \mu_{scale=1})');
    title(testName, 'Interpreter','none');
    grid on; box on;
    if t == 1, legend('Location','best','FontSize',6); end
    hold off;
end

saveas(fig1, resultFile(cfg, 'sim03b_growth_sensitivity.png'));

% Second plot: share of enzyme protein in the compartment(s) each test targets
fig2 = figure('Name', 'Sim 3B: mito protein share');
tl2 = tiledlayout(1, nTest, 'Padding','compact','TileSpacing','compact');
title(tl2, 'Compartment share of enzyme mass (E_j / \Sigma E)');

for t = 1:nTest
    testName = cfg.sim03b_tests{t};
    nexttile; hold on;
    for c = 1:numel(cfg.conditions)
        condName = cfg.conditions{c};
        idx = strcmp(sim03b_results.test, testName) & ...
              strcmp(sim03b_results.condition, condName);

        % show the fraction belonging to whatever this test scales
        switch testName
            case 'matrix'
                yy = sim03b_results.mito_fraction(idx);
            case 'membrane'
                yy = sim03b_results.memb_fraction(idx);
            otherwise
                yy = sim03b_results.mito_fraction(idx) + ...
                     sim03b_results.memb_fraction(idx);
        end

        plot(sim03b_results.phi_m_scale(idx), yy, ...
            '-o', 'LineWidth', 1.5, 'MarkerSize', 4, 'DisplayName', condName);
    end
        xlabel('\phi scaling factor');
    ylabel('Share of enzyme protein');
    title(testName, 'Interpreter','none');
    grid on; box on;
    hold off;
end

saveas(fig2, resultFile(cfg, 'sim03b_mito_fraction.png'));
