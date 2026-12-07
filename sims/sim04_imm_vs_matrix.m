%% sim04_imm_vs_matrix.m
% Sim 4: inner mitochondrial membrane (IMM, mm) vs matrix (m), with pool bounds,
% across 12 carbon sources. The method is described in the section
% "Simulation 4" below.
%
%   PART 0  separate pools for m and mm
%   PART 1  reference per carbon source (mu*, B_mm,ref, B_m,ref): output sim04_reference
%   PART 2  compression of B_mm vs B_m (sensitivities, mm share vs growth):
%           outputs sim04_sensitivity, sim04_*_vs_budget_all.png, sim04b_*
%   PART 3  regime map along the B_mm compression: outputs sim04c_*
%   PART 4  oxygen trace, reference vs compressed B_mm: outputs sim04d_*
%
% Inputs:   models/ecYeastGEM_<kcats>.mat, models/ecYeastGEMComp_<kcats>_<version>.mat
% Outputs:  results/sim04/<kcats>_<version>_sim04*_*.csv and .png
% Paper:    Figure 3 (figures/figure3_mito_allocation.R reads sim04_reference and
%           sim04_sensitivity), section 2.3; cfg.modelVersion = 'calibrated'
% Requires: setup.m (solver), config, loadCompModel, separatePool,
%           setPhiCoefficients, applyCarbonSource, resultFile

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
cfg.outDir = fullfile(repo.results, 'sim04');
if ~exist(cfg.outDir, 'dir')
    mkdir(cfg.outDir);
end

%% Simulation 4: inner-membrane (mm) vs matrix (m) -- pool bounds
%
% Formulation (Step 2): E_tot = sum_p phi_p E_p <= P_tot, E_p = enzyme mass of
% pool p; the pool of p is its part of the budget, E_tot,p = phi_p E_p, and a
% pool bound is E_tot,p <= B_p (setPhiCoefficients). Sim 4 adds NO further
% constraint: the capacity of the inner mitochondrial membrane (mm) and of
% the matrix (m) are their pool bounds, B_mm and B_m, and one of them is
% compressed at a time. phi is not changed in the sweeps.
%
% Reference, per carbon source (its own optimum):
%     mu*       maximal growth of the model (m and mm in separate pools)
%     B_p,ref   = min phi_p E_p  s.t.  mu >= mu* (1 - cfg.s04_muTol),  p = mm, m
%               the smallest pool that still supports mu* (one pool at a time,
%               the other pools as in the model)
% Compression, one axis at a time, frac from 1 to cfg.s04_fracMin:
%     axis mm:  B_mm = frac * B_mm,ref      (B_m as in the model)
%     axis m:   B_m  = frac * B_m,ref       (B_mm as in the model)
% At frac = 1 the compressed pool is exactly at its limit, in every condition,
% so the two axes and the carbon sources are comparable. A pool with
% B_p,ref = 0 is not needed at mu* in that condition and is not swept.
%
% Input that is not measured:
%   f = phi_mm / (phi_m + phi_mm). Perktold gives only the whole mitochondrion
%       (1.7/86). f sets the phi weights of m and mm in the budget (the price
%       of their enzymes), not their capacity. PARTS 1-2 are run for every f
%       in cfg.s04_fGrid (how much the results depend on f is reported);
%       PARTS 3-4 use cfg.s04_fGrid(1).
% ASSUMPTION for model versions with pool bounds: the bound of the whole
% mitochondrion is split between the separated pools in proportion to phi,
% B_mm = f B, B_m = (1 - f) B ('uncalibrated': no bounds).
%
% Parts
%   PART 0  separate pools for m and mm; report mu* before and after
%   PART 1  reference per carbon source: mu*, B_mm,ref, B_m,ref
%   PART 2  axis sweeps: compress B_mm vs B_m; sensitivities; mm share vs growth
%   PART 3  regime map along the B_mm compression
%   PART 4  oxygen trace, reference vs compressed B_mm

disp('=========================================================');
disp(' Sim 4: inner-membrane (mm) vs matrix (m), pool bounds');
disp('=========================================================');

% Config
cfg.s04_fGrid   = [0.25 0.5 0.75];   % phi_mm / phi_mito (must be in (0,1))
cfg.s04_nSweep  = 20;                % points per axis sweep
cfg.s04_fracMin = 0.05;              % deepest compression (B > 0 required)
cfg.s04_muTol   = 1e-6;              % mu >= mu* (1 - muTol) when B_ref is computed
cfg.s04_refTol  = 1e-9;              % B_ref below this: pool not needed, not swept
nearWT          = 0.75;              % slope window: frac >= nearWT

rxnO2   = cfg.exchanges.o2;
rxnCO2  = cfg.exchanges.co2;
rxnEtOH = cfg.exchanges.ethanol;         % fermentation indicator

etc_rxn_ids = {'r_0226', ...   % Complex V  (ATP synthase)
               'r_0439', ...   % Complex III (bc1)
               'r_0438', ...   % Complex IV (COX)
               'r_1021', ...   % Complex II (SDH)
               'r_0770', ...   % alternative NADH dehydrogenase
               'r_0773'};      % NADH:ubiquinone oxidoreductase


%% PART 0: separate pools for m and mm
fprintf('\n--- PART 0: separate m and mm pools ---\n');

P0 = ecModelComp.phiPools;
residual = P0.residualPool;
poolOf   = @(PP, comp) PP.names{cellfun(@(mem) any(strcmp(mem, comp)), PP.members)};
pool_m0  = poolOf(P0, 'm');
pool_mm0 = poolOf(P0, 'mm');
% Whole-mitochondrion phi = the MEASURED value stored by Step 2 (not the sum
% of the m and mm pools: with 'base'/'sample' phi_mm is not measured)
if ~all(isfield(P0, {'phiMeasured', 'measuredComps'})) || ~isfield(P0.phiMeasured, 'm')
    error(['ecYeastGEMComp.mat has no measured mitochondrial phi ' ...
           '(phiPools.phiMeasured.m): re-run Step 2.']);
end
if ~all(ismember({'m','mm'}, P0.measuredComps.m))
    error('phiPools.measuredComps.m must contain m and mm (cfg.groups.mm = ''m'' in Step 2).');
end
phi_mito = P0.phiMeasured.m;
fprintf('  whole-mitochondrion phi (measured) = %.6f; pools in the model: %s, %s\n', ...
    phi_mito, pool_m0, pool_mm0);

if any(cfg.s04_fGrid <= 0 | cfg.s04_fGrid >= 1)
    error('cfg.s04_fGrid must lie in (0, 1): both pools need phi > 0.');
end

f0    = cfg.s04_fGrid(1);
Bmito = Inf;                             % bound of the whole mitochondrion to split (Inf = nothing to split)
if strcmp(pool_m0, pool_mm0)
    phiInit = P0.phi;
    phiInit.(pool_m0) = (1 - f0) * phi_mito;
    phiInit.mm        = f0 * phi_mito;
    modelS = separatePool(ecModelComp, 'mm', phiInit);
    if isfield(P0, 'poolBound') && isfield(P0.poolBound, pool_m0) && isfinite(P0.poolBound.(pool_m0))
        Bmito = P0.poolBound.(pool_m0);
    end
else
    modelS = ecModelComp;                % m and mm already in separate pools: bounds as stored
end

PS      = modelS.phiPools;
pool_m  = poolOf(PS, 'm');
pool_mm = poolOf(PS, 'mm');
phiRefS = PS.phi;

% Pool bounds of the model version (Inf = none); the mitochondrial one is
% split per f (ASSUMPTION, see header)
bBase = struct();
for q = 1:numel(PS.names)
    bBase.(PS.names{q}) = Inf;
    if isfield(P0, 'poolBound') && isfield(P0.poolBound, PS.names{q})
        bBase.(PS.names{q}) = P0.poolBound.(PS.names{q});
    end
end
makePhi   = @(f) mitoPhi(phiRefS, pool_m, pool_mm, residual, phi_mito, f);
makeBound = @(f) splitBound(bBase, pool_m, pool_mm, Bmito, f);
modelAt   = @(f) setPhiCoefficients(modelS, makePhi(f), makeBound(f));

modelS = modelAt(f0);
validateRestructuredModel(modelS);
if isfinite(Bmito)
    fprintf('  pool bound of %s (%.4g) split at f = %.2f: %s %.4g, %s %.4g\n', pool_m0, Bmito, f0, ...
        pool_m, (1 - f0) * Bmito, pool_mm, f0 * Bmito);
end

% mu* before and after separating the pools. It changes: m and mm now carry
% their own phi weights (and bounds).
mChk = changeObjective(applyCarbonSource(ecModelComp, 'glucose', cfg), cfg.rxnBiomass);
sChk = optimizeCbModel(mChk, 'max');
mChk = changeObjective(applyCarbonSource(modelS, 'glucose', cfg), cfg.rxnBiomass);
sChS = optimizeCbModel(mChk, 'max');
fprintf('  mu* glucose: grouped pools %.6f, separate pools %.6f (|diff| %.1e)\n', ...
    sChk.f, sChS.f, abs(sChk.f - sChS.f));

%% PART 1: reference per carbon source -- mu*, B_mm,ref, B_m,ref
% For every f and carbon source: maximal growth mu*, then the smallest pool
% (phi_p E_p) of mm and of m that still supports mu*.
fprintf('\n--- PART 1: reference pool sizes per carbon source ---\n');

conditions = cfg.conditions;
nCond = numel(conditions);
nf    = numel(cfg.s04_fGrid);

REF = struct();                          % REF.(fTag).(cond): mC, mu, Bmm, Bm
refRows = {};
for a = 1:nf
    fA   = cfg.s04_fGrid(a);
    fTag = sprintf('f%03d', round(100*fA));
    mF   = modelAt(fA);
    fprintf('  f = %.2f\n  %-11s %10s %12s %12s %12s %12s\n', fA, 'condition', 'mu*', ...
        'B_mm,ref', 'B_m,ref', 'E_mm,min', 'E_m,min');
    for ci = 1:nCond
        cond = conditions{ci};
        mC = changeObjective(applyCarbonSource(mF, cond, cfg), cfg.rxnBiomass);
        s0 = optimizeCbModel(mC, 'max');
        if isempty(s0.x) || ~strcmpi(s0.origStat, 'OPTIMAL') || ~(s0.f > 0), continue; end
        Bmm = minPoolShare(mC, pool_mm, s0.f, cfg);
        Bm  = minPoolShare(mC, pool_m,  s0.f, cfg);
        REF.(fTag).(cond) = struct('mC', mC, 'mu', s0.f, 'Bmm', Bmm, 'Bm', Bm);
        wmm = mC.phiPools.phi.(pool_mm);  wm = mC.phiPools.phi.(pool_m);
        fprintf('  %-11s %10.5f %12.5g %12.5g %12.5g %12.5g\n', cond, s0.f, Bmm, Bm, Bmm/wmm, Bm/wm);
        refRows(end+1, :) = {fA, cond, s0.f, Bmm, Bm, Bmm/wmm, Bm/wm, ...
            mC.phiPools.poolBound.(pool_mm), mC.phiPools.poolBound.(pool_m)}; %#ok<SAGROW>
    end
end
refTable = cell2table(refRows, 'VariableNames', {'f','condition','mu','B_mm_ref','B_m_ref', ...
    'E_mm_min','E_m_min','B_mm_model','B_m_model'});
writetable(refTable, resultFile(cfg, 'sim04_reference.csv'));

%% PART 2: axis sweeps -- compress B_mm vs B_m
% Axis mm: B_mm = frac * B_mm,ref; axis m: B_m = frac * B_m,ref; the other
% pools keep the bounds of the model. Sensitivity = d(O2)/d(frac) near the
% reference (frac >= nearWT).

fprintf('\n--- PART 2: axis sweeps (%d conditions x %d f x 2 axes x %d points) ---\n', ...
    nCond, nf, cfg.s04_nSweep);

frac = linspace(1, cfg.s04_fracMin, cfg.s04_nSweep);
axisNames = {'mm', 'm'};
axisPools = {pool_mm, pool_m};

R  = struct();
WT = struct();

for a = 1:nf
    fTag = sprintf('f%03d', round(100*cfg.s04_fGrid(a)));
    if ~isfield(REF, fTag), continue; end
    WT.(fTag) = struct();
    for ci = 1:nCond
        cond = conditions{ci};
        if ~isfield(REF.(fTag), cond), continue; end
        rf   = REF.(fTag).(cond);
        Bref = [rf.Bmm, rf.Bm];
        for ax = 1:2
            res = struct('frac', frac(:), 'bound', nan(cfg.s04_nSweep,1), ...
                'mu', nan(cfg.s04_nSweep,1), ...
                'vO2', nan(cfg.s04_nSweep,1), 'vCO2', nan(cfg.s04_nSweep,1), ...
                'vEtOH', nan(cfg.s04_nSweep,1), 'RQ', nan(cfg.s04_nSweep,1), ...
                'A_m', nan(cfg.s04_nSweep,1), 'A_mm', nan(cfg.s04_nSweep,1), ...
                'Etot', nan(cfg.s04_nSweep,1), 'Emass', nan(cfg.s04_nSweep,1), ...
                'mmShare', nan(cfg.s04_nSweep,1));
            if Bref(ax) > cfg.s04_refTol                 % pool needed at mu*: sweep it
                for i = 1:cfg.s04_nSweep
                    out = solveBound(rf.mC, axisPools{ax}, frac(i) * Bref(ax), rxnO2, rxnCO2, rxnEtOH);
                    res.bound(i) = frac(i) * Bref(ax);
                    if ~out.ok, continue; end
                    res.mu(i) = out.mu;  res.vO2(i) = out.O2;  res.vCO2(i) = out.CO2;
                    res.vEtOH(i) = out.EtOH;  res.A_m(i) = out.A_m;  res.A_mm(i) = out.A_mm;
                    res.Etot(i) = out.Etot;  res.Emass(i) = out.Emass;
                    res.mmShare(i) = out.A_mm / max(out.Emass, eps);   % share of enzyme mass
                    if out.O2 > 1e-9, res.RQ(i) = out.CO2 / out.O2; end
                end
            end
            R.(fTag).(cond).(axisNames{ax}) = res;
        end
        % reference state: the mm axis at frac = 1 (mm at its smallest pool
        % for mu*); the plain optimum if mm is not needed
        if Bref(1) > cfg.s04_refTol
            r1 = R.(fTag).(cond).mm;
            w  = struct('mu', r1.mu(1), 'O2', r1.vO2(1), 'EtOH', r1.vEtOH(1), 'A_m', r1.A_m(1), ...
                'A_mm', r1.A_mm(1), 'Etot', r1.Etot(1), 'Emass', r1.Emass(1), 'mmShare', r1.mmShare(1));
        else
            o0 = solveBound(rf.mC, '', NaN, rxnO2, rxnCO2, rxnEtOH);
            w  = struct('mu', o0.mu, 'O2', o0.O2, 'EtOH', o0.EtOH, 'A_m', o0.A_m, ...
                'A_mm', o0.A_mm, 'Etot', o0.Etot, 'Emass', o0.Emass, ...
                'mmShare', o0.A_mm / max(o0.Emass, eps));
        end
        if isnan(w.mu), continue; end
        if strcmp(cond, 'ethanol'), w.isFerm = false; else, w.isFerm = w.EtOH > 1e-6; end
        WT.(fTag).(cond) = w;
    end
end

% Sensitivities per f (both axes: a pool bound, in the same units)
sensRows = {};
win = frac(:) >= nearWT;
fprintf('\n=== Respiration sensitivity near the reference (dO2/dfrac) ===\n');
for a = 1:nf
    fTag = sprintf('f%03d', round(100*cfg.s04_fGrid(a)));
    if ~isfield(WT, fTag), continue; end
    fprintf('  f = %.2f\n  %-11s %10s %10s %10s %10s   %s\n', cfg.s04_fGrid(a), 'condition', ...
        'dO2/d(mm)', 'dO2/d(m)', 'dmu/d(mm)', 'dmu/d(m)', 'mode');
    for ci = 1:nCond
        cond = conditions{ci};
        if ~isfield(WT.(fTag), cond), continue; end
        rmm = R.(fTag).(cond).mm;  rm = R.(fTag).(cond).m;
        s_mm  = localSlope(rmm.frac(win), rmm.vO2(win));
        s_m   = localSlope(rm.frac(win),  rm.vO2(win));
        g_mm  = localSlope(rmm.frac(win), rmm.mu(win));
        g_m   = localSlope(rm.frac(win),  rm.mu(win));
        % Block A replacement: does compressing B_m move A_mm?
        sA    = localSlope(rm.frac(win), rm.A_mm(win));
        if WT.(fTag).(cond).isFerm, modeStr = 'fermentative'; else, modeStr = 'respiratory'; end
        fprintf('  %-11s %10.3f %10.3f %10.4f %10.4f   %s\n', cond, s_mm, s_m, g_mm, g_m, modeStr);
        sensRows(end+1, :) = {cfg.s04_fGrid(a), cond, WT.(fTag).(cond).mu, ...
            WT.(fTag).(cond).mmShare, s_mm, s_m, g_mm, g_m, sA, WT.(fTag).(cond).isFerm}; %#ok<SAGROW>
    end
end
sensitivityTable = cell2table(sensRows, 'VariableNames', {'f','condition','mu', ...
    'mm_share','dO2_dmm','dO2_dm','dmu_dmm','dmu_dm','dAmm_dm','fermentative'});
writetable(sensitivityTable, resultFile(cfg, 'sim04_sensitivity.csv'));

% Dependence on f (f sets the phi weights of m and mm, not their capacity)
if nf > 1
    dMM = 0;  dM = 0;
    for ci = 1:nCond
        sel = strcmp(sensitivityTable.condition, conditions{ci});
        if nnz(sel) < 2, continue; end
        dMM = max(dMM, max(sensitivityTable.dO2_dmm(sel)) - min(sensitivityTable.dO2_dmm(sel)));
        dM  = max(dM,  max(sensitivityTable.dO2_dm(sel))  - min(sensitivityTable.dO2_dm(sel)));
    end
    fprintf('  largest change of dO2/dfrac across f: mm axis %.3g, m axis %.3g\n', dMM, dM);
end

% Block B replacement: mm share of enzyme protein vs growth across substrates
% (share of enzyme mass at the reference). Reference f = cfg.s04_fGrid(1).
fTag = sprintf('f%03d', round(100*cfg.s04_fGrid(1)));
feasConds = conditions(cellfun(@(c) isfield(WT.(fTag), c), conditions));
nF = numel(feasConds);
V = struct('mu', nan(nF,1), 'mmShare', nan(nF,1), 'mShare', nan(nF,1), ...
    'qO2', nan(nF,1), 'isFerm', false(nF,1));
for k = 1:nF
    w = WT.(fTag).(feasConds{k});
    V.mu(k) = w.mu;  V.mmShare(k) = w.mmShare;  V.qO2(k) = w.O2;  V.isFerm(k) = w.isFerm;
    V.mShare(k) = w.A_m / max(w.Emass, eps);   % share of enzyme mass
end
ok = ~isnan(V.mmShare) & ~isnan(V.mu);
if nnz(ok) >= 3
    Rmm = corrcoef(V.mmShare(ok), V.mu(ok));  r_mm = Rmm(1,2);
    Rm  = corrcoef(V.mShare(ok),  V.mu(ok));  r_m  = Rm(1,2);
    fprintf('\n  corr(mm share, mu) = %+.3f, corr(m share, mu) = %+.3f  (n = %d)\n', ...
        r_mm, r_m, nnz(ok));
    resp = ok & ~V.isFerm;
    if nnz(resp) >= 3
        nR = nnz(resp);
        Rr = corrcoef(V.mmShare(resp), V.mu(resp));  rR = Rr(1,2);
        tStat = rR * sqrt((nR-2) / max(1 - rR^2, eps));
        fprintf('  within respiratory only: r = %+.3f (n = %d, t = %.2f)\n', rR, nR, tStat);
    end
else
    r_mm = NaN; r_m = NaN;
end
validationTable = table(feasConds(:), V.mu, V.mShare, V.mmShare, V.qO2, V.isFerm, ...
    'VariableNames', {'condition','mu','m_share','mm_share','qO2','fermentative'});
writetable(validationTable, resultFile(cfg, 'sim04b_validation.csv'));

% Figures
nRow = ceil(nF/4);
figure('Name','Sim 4: O2 vs compression');
tl1 = tiledlayout(nRow, 4, 'Padding','compact','TileSpacing','compact');
title(tl1, sprintf('O_2 uptake: compress B_{mm} vs B_m (pool bounds), f = %.2f', cfg.s04_fGrid(1)));
for k = 1:nF
    cond = feasConds{k};
    nexttile; hold on;
    plot(R.(fTag).(cond).mm.frac, R.(fTag).(cond).mm.vO2, '-o', 'LineWidth', 1.8, 'MarkerSize', 2);
    plot(R.(fTag).(cond).m.frac,  R.(fTag).(cond).m.vO2,  '-s', 'LineWidth', 1.8, 'MarkerSize', 2);
    xline(nearWT, ':k', 'LineWidth', 1);
    set(gca, 'XDir', 'reverse');
    xlabel('B / B_{ref}'); ylabel('O_2');
    if WT.(fTag).(cond).isFerm, tag = 'F'; else, tag = 'R'; end
    title(sprintf('%s [%s]', cond, tag), 'Interpreter','none');
    grid on; box on;
    if k == 1, legend({'B_{mm}','B_m'}, 'Location','southwest','FontSize',7); end
    hold off;
end
saveas(gcf, resultFile(cfg, 'sim04_O2_vs_budget_all.png'));

figure('Name','Sim 4: growth vs compression');
tl2 = tiledlayout(nRow, 4, 'Padding','compact','TileSpacing','compact');
title(tl2, sprintf('Growth: compress B_{mm} vs B_m (pool bounds), f = %.2f', cfg.s04_fGrid(1)));
for k = 1:nF
    cond = feasConds{k};
    nexttile; hold on;
    plot(R.(fTag).(cond).mm.frac, R.(fTag).(cond).mm.mu, '-o', 'LineWidth', 1.8, 'MarkerSize', 2);
    plot(R.(fTag).(cond).m.frac,  R.(fTag).(cond).m.mu,  '-s', 'LineWidth', 1.8, 'MarkerSize', 2);
    xline(nearWT, ':k', 'LineWidth', 1);
    set(gca, 'XDir', 'reverse');
    xlabel('B / B_{ref}'); ylabel('\mu');
    title(cond, 'Interpreter','none');
    grid on; box on;
    if k == 1, legend({'B_{mm}','B_m'}, 'Location','southwest','FontSize',7); end
    hold off;
end
saveas(gcf, resultFile(cfg, 'sim04_growth_vs_budget_all.png'));

figure('Name','Sim 4B: mm share vs growth');
hold on;
scatter(V.mmShare(ok & ~V.isFerm), V.mu(ok & ~V.isFerm), 90, [0.85 0.35 0.15], 'filled');
scatter(V.mmShare(ok &  V.isFerm), V.mu(ok &  V.isFerm), 90, [0.20 0.45 0.75], 'filled');
for k = find(ok)'
    text(V.mmShare(k), V.mu(k), sprintf('  %s', feasConds{k}), 'FontSize', 7, 'Interpreter', 'none');
end
xlabel('mm share of enzyme mass at the reference'); ylabel('\mu (h^{-1})');
title(sprintf('inner-membrane share of enzyme protein vs growth (r = %+.3f)', r_mm));
legend({'respiratory','fermentative'}, 'Location','southeast','FontSize',8);
grid on; box on; hold off;
saveas(gcf, resultFile(cfg, 'sim04b_mmshare_vs_growth.png'));

%% PART 3: regime map along the B_mm compression
% Glucose and malate, f = cfg.s04_fGrid(1). Per-enzyme mm amounts, flux per
% ETC parent reaction, and O2 per unit mm protein, at the near-WT point
% (fracCompare) and at the deepest feasible compression.

disp('=========================================================');
disp(' Sim 4 PART 3: regime map along the B_mm compression');
disp('=========================================================');

rc.conditions  = {'glucose', 'malate'};
rc.nMovers     = 8;
rc.fracCompare = 0.85;
rc.nPoints     = 40;

% conditions with a reference and an mm pool that is needed
rc.conditions = rc.conditions(cellfun(@(c) isfield(REF.(fTag), c) && ...
    REF.(fTag).(c).Bmm > cfg.s04_refTol, rc.conditions));
if isempty(rc.conditions), error('Sim 4 PART 3: no condition with a reference B_mm > 0.'); end

nParent = numel(etc_rxn_ids);
parentCols = cell(nParent,1);
for e = 1:nParent
    parentCols{e} = find(startsWith(modelS.rxns, etc_rxn_ids{e}) & ...
                        ~startsWith(modelS.rxns, 'usage_prot_') & ...
                        ~startsWith(modelS.rxns, 'prot_'));
end

mmSel   = find(strcmp(PS.usageComp(:), 'mm'));
mmNames = PS.usageRxns(mmSel);
fprintf('  %d usage reactions in mm.\n', numel(mmSel));

fracRc = linspace(1, cfg.s04_fracMin, rc.nPoints);
Q = struct();
for ci = 1:numel(rc.conditions)
    cond = rc.conditions{ci};
    rf   = REF.(fTag).(cond);
    q = struct('frac', fracRc(:), 'mu', nan(rc.nPoints,1), 'vO2', nan(rc.nPoints,1), ...
        'mmProtein', nan(rc.nPoints,1), 'etcFlux', nan(rc.nPoints, nParent), ...
        'enzProt', nan(rc.nPoints, numel(mmSel)));
    for i = 1:numel(fracRc)
        out = solveBound(rf.mC, pool_mm, fracRc(i) * rf.Bmm, rxnO2, rxnCO2, rxnEtOH);
        if ~out.ok, continue; end
        q.mu(i) = out.mu;  q.vO2(i) = out.O2;
        q.enzProt(i,:) = out.cp.usageAmount(mmSel)';
        q.mmProtein(i) = sum(q.enzProt(i,:));
        for e = 1:nParent
            if ~isempty(parentCols{e}), q.etcFlux(i,e) = sum(abs(out.x(parentCols{e}))); end
        end
    end
    q.o2PerProtein = q.vO2 ./ max(q.mmProtein, eps);
    Q.(cond) = q;
end

fprintf('\n  O2 per unit mm protein (reference -> near-WT -> deepest feasible):\n');
for ci = 1:numel(rc.conditions)
    cond = rc.conditions{ci};
    q = Q.(cond);
    valid = find(~isnan(q.mu));
    if isempty(valid), continue; end
    [~, iNear] = min(abs(q.frac - rc.fracCompare));
    iDeep = valid(end);
    e0 = q.o2PerProtein(1);
    fprintf('  %-9s %.3f -> %.3f (%+.1f%%, frac %.2f) -> %.3f (%+.1f%%, frac %.2f)\n', cond, ...
        e0, q.o2PerProtein(iNear), 100*(q.o2PerProtein(iNear)/e0 - 1), q.frac(iNear), ...
        q.o2PerProtein(iDeep), 100*(q.o2PerProtein(iDeep)/e0 - 1), q.frac(iDeep));
end

cond = rc.conditions{1};
q = Q.(cond);
[~, iComp] = min(abs(q.frac - rc.fracCompare));
delta = q.enzProt(iComp,:) - q.enzProt(1,:);
[~, ord] = sort(abs(delta), 'descend');
fprintf('\n  biggest per-enzyme movers, %s (near WT):\n', cond);
fprintf('  %-34s %10s %10s %10s\n', 'usage reaction', 'reference', 'near-WT', 'change');
for t = ord(1:min(rc.nMovers, numel(ord)))
    fprintf('  %-34s %10.4f %10.4f %+10.4f\n', mmNames{t}, q.enzProt(1,t), q.enzProt(iComp,t), delta(t));
end
fprintf('  across all mm enzymes: %d increased, %d decreased.\n', ...
    nnz(delta > 1e-9), nnz(delta < -1e-9));

nC = numel(rc.conditions);
figure('Name','Sim 4C: regime map');
tlR = tiledlayout(3, nC, 'Padding','compact','TileSpacing','compact');
title(tlR, 'Regime map along the B_{mm} compression (pool bound)');
for ci = 1:nC
    cond = rc.conditions{ci};
    q = Q.(cond);
    nexttile(ci); hold on;
    yyaxis left;  plot(q.frac, q.mu, '-o', 'LineWidth', 1.8, 'MarkerSize', 2); ylabel('\mu');
    yyaxis right; plot(q.frac, q.vO2, ':', 'LineWidth', 2); ylabel('O_2');
    xline(rc.fracCompare, ':k', 'LineWidth', 1);
    set(gca,'XDir','reverse'); xlabel('B_{mm} / B_{mm,ref}');
    title(sprintf('%s: growth and O_2', cond), 'Interpreter','none'); grid on; box on; hold off;

    nexttile(nC + ci); hold on;
    plot(q.frac, q.o2PerProtein, '-o', 'LineWidth', 2, 'MarkerSize', 3, 'Color', [0.85 0.35 0.15]);
    xline(rc.fracCompare, ':k', 'LineWidth', 1);
    set(gca,'XDir','reverse'); xlabel('B_{mm} / B_{mm,ref}');
    ylabel('O_2 per unit mm protein');
    title(sprintf('%s: respiratory efficiency', cond), 'Interpreter','none'); grid on; box on; hold off;

    nexttile(2*nC + ci); hold on;
    for e = 1:nParent
        if all(isnan(q.etcFlux(:,e))) || max(q.etcFlux(:,e)) < 1e-6, continue; end
        plot(q.frac, q.etcFlux(:,e), '-', 'LineWidth', 1.6, 'DisplayName', etc_rxn_ids{e});
    end
    xline(rc.fracCompare, ':k', 'LineWidth', 1, 'HandleVisibility','off');
    set(gca,'XDir','reverse'); xlabel('B_{mm} / B_{mm,ref}'); ylabel('flux');
    title(sprintf('%s: ETC flux by complex', cond), 'Interpreter','none'); grid on; box on;
    if ci == 1, legend('Location','best','FontSize',6); end
    hold off;
end
saveas(gcf, resultFile(cfg, 'sim04c_regime_map.png'));

q = Q.(rc.conditions{1});
routeTable = table(q.frac, q.mu, q.vO2, q.mmProtein, q.o2PerProtein, ...
    'VariableNames', {'frac','mu','vO2','mmProtein','O2_per_protein'});
writetable(routeTable, resultFile(cfg, sprintf('sim04c_%s_trace.csv', rc.conditions{1})));

%% PART 4: oxygen trace, reference vs compressed B_mm
% Where does the O2 go when the inner-membrane pool is compressed to
% ot.fracCompare of its reference? Three readings: (A) uncoupled respiration
% (ETC runs, ATP synthase off), (B) O2 moves to non-mitochondrial sinks,
% (C) respiration scales down with the pool while staying mitochondrial.

disp('=========================================================');
disp(' Sim 4 PART 4: oxygen trace, reference vs compressed B_mm');
disp('=========================================================');

ot.condition   = 'glucose';
ot.nTopShow    = 15;
ot.fluxTol     = 1e-9;
ot.fracCompare = 0.85;
ot.loopTol     = 100;

if ~isfield(REF.(fTag), ot.condition) || ~(REF.(fTag).(ot.condition).Bmm > cfg.s04_refTol)
    error('Sim 4 PART 4: no reference B_mm > 0 for %s.', ot.condition);
end
rf = REF.(fTag).(ot.condition);

o2Rows = find(strcmpi(strtrim(modelS.metNames), 'oxygen'));
if isempty(o2Rows)
    o2Rows = find(contains(lower(modelS.metNames), 'oxygen') & ...
                 ~contains(lower(modelS.metNames), 'oxygen-'));
end
if isempty(o2Rows), error('No oxygen metabolite found.'); end
o2Comp = cell(numel(o2Rows),1);
for r = 1:numel(o2Rows)
    o2Comp{r} = modelS.comps{modelS.metComps(o2Rows(r))};
end

outF = solveBound(rf.mC, pool_mm, rf.Bmm, rxnO2, rxnCO2, rxnEtOH);
outC = solveBound(rf.mC, pool_mm, ot.fracCompare * rf.Bmm, rxnO2, rxnCO2, rxnEtOH);
if ~outF.ok || ~outC.ok, error('Sim 4 PART 4: reference or compressed solve infeasible.'); end
xF = outF.x;  xC = outC.x;

fprintf('  reference  : mu=%.4f  O2=%.3f  A_mm=%.3f\n', outF.mu, outF.O2, outF.A_mm);
fprintf('  compressed : mu=%.4f  O2=%.3f  A_mm=%.3f  (B_mm x %.2f)\n', ...
    outC.mu, outC.O2, outC.A_mm, ot.fracCompare);

consumeFree = []; consumeComp = []; rxnIdxAll = []; rxnCompAll = {};
for r = 1:numel(o2Rows)
    row  = o2Rows(r);
    cols = find(modelS.S(row, :) ~= 0);
    coefs = full(modelS.S(row, cols))';
    cF = -coefs .* xF(cols);
    cC = -coefs .* xC(cols);
    keep = abs(cF) > ot.fluxTol | abs(cC) > ot.fluxTol;
    consumeFree = [consumeFree; cF(keep)];            %#ok<AGROW>
    consumeComp = [consumeComp; cC(keep)];            %#ok<AGROW>
    rxnIdxAll   = [rxnIdxAll;   cols(keep)'];         %#ok<AGROW>
    rxnCompAll  = [rxnCompAll;  repmat(o2Comp(r), nnz(keep), 1)]; %#ok<AGROW>
end
delta = consumeComp - consumeFree;
[~, ordD] = sort(abs(delta), 'descend');
fprintf('  (positive = consumes O2; sorted by change)\n');
fprintf('  %-22s %-5s %10s %10s %10s  %s\n', 'reaction', 'comp', 'ref', 'compr', 'change', 'name');
for t = ordD(1:min(ot.nTopShow, numel(ordD)))'
    j = rxnIdxAll(t);
    nm = modelS.rxnNames{j};
    if numel(nm) > 44, nm = [nm(1:41) '...']; end
    fprintf('  %-22s %-5s %10.4f %10.4f %+10.4f  %s\n', modelS.rxns{j}, rxnCompAll{t}, ...
        consumeFree(t), consumeComp(t), delta(t), nm);
end

isLoop = abs(xF(rxnIdxAll)) > ot.loopTol | abs(xC(rxnIdxAll)) > ot.loopTol;
isTransport = false(size(rxnIdxAll));
[uRxn, ~, grp] = unique(rxnIdxAll);
for g = 1:numel(uRxn)
    sel = (grp == g);
    if nnz(sel) > 1, isTransport(sel) = true; end
end
metabolic = ~isLoop & ~isTransport;

mitoFree = 0; mitoComp = 0;
uComps = unique(rxnCompAll);
fprintf('\n  metabolic O2 consumption by compartment (loops, transport removed):\n');
for u = 1:numel(uComps)
    sel = strcmp(rxnCompAll, uComps{u}) & metabolic;
    fF = sum(consumeFree(sel & consumeFree > 0));
    fC = sum(consumeComp(sel & consumeComp > 0));
    if fF < ot.fluxTol && fC < ot.fluxTol, continue; end
    fprintf('  [%-22s] %10.4f %10.4f %+10.4f\n', uComps{u}, fF, fC, fC - fF);
    if any(strcmpi(uComps{u}, {'m','mm','mitochondrion','mitochondrial membrane'}))
        mitoFree = mitoFree + fF;  mitoComp = mitoComp + fC;
    end
end
fracMitoFree = mitoFree / max(outF.O2, eps);
fracMitoComp = mitoComp / max(outC.O2, eps);
fprintf('  O2 uptake: %.4f -> %.4f (%+.1f%%); mito share %.1f%% -> %.1f%%\n', ...
    outF.O2, outC.O2, 100*(outC.O2/max(outF.O2,eps) - 1), 100*fracMitoFree, 100*fracMitoComp);

atpCols = find(startsWith(modelS.rxns, 'r_0226') & ~startsWith(modelS.rxns, 'usage_prot_'));
atpFree = sum(abs(xF(atpCols)));  atpComp = sum(abs(xC(atpCols)));
fprintf('  ATP synthase (r_0226) flux: %.4f -> %.4f\n', atpFree, atpComp);

fprintf('\n=== VERDICT ===\n');
if fracMitoComp < 0.5 * fracMitoFree
    fprintf('  (B) O2 moved to non-mitochondrial sinks (share %.1f%% -> %.1f%%).\n', ...
        100*fracMitoFree, 100*fracMitoComp);
elseif atpComp < ot.fluxTol && mitoComp > 0.5*mitoFree
    fprintf('  (A) Uncoupled respiration: O2 still consumed in the mitochondrion, ATP synthase off.\n');
elseif fracMitoComp > 0.8 * fracMitoFree
    fprintf(['  (C) Respiration stays mitochondrial and scales with the inner-membrane pool: ' ...
             'O2 %+.1f%%, ATP synthase %+.1f%%, A_mm %+.1f%%.\n'], ...
        100*(outC.O2/max(outF.O2,eps) - 1), 100*(atpComp/max(atpFree,eps) - 1), ...
        100*(outC.A_mm/max(outF.A_mm,eps) - 1));
else
    fprintf('  MIXED / no clean pattern; read the tables above.\n');
end

o2Table = table(modelS.rxns(rxnIdxAll), rxnCompAll, consumeFree, consumeComp, delta, ...
    'VariableNames', {'reaction','compartment','O2_reference','O2_compressed','change'});
o2Table = sortrows(o2Table, 'change', 'descend', 'ComparisonMethod','abs');
writetable(o2Table, resultFile(cfg, 'sim04d_oxygen_trace.csv'));

fprintf('\nSim 4 complete -> %s\n', cfg.outDir);

toc

%% Local functions
function phi = mitoPhi(phiRef, pool_m, pool_mm, residual, phi_mito, f)
% phi with phi_mm = f*phi_mito, phi_m = (1-f)*phi_mito; residual absorbs.
    phi = phiRef;
    phi.(pool_mm) = f * phi_mito;
    phi.(pool_m)  = (1 - f) * phi_mito;
    others = setdiff(fieldnames(phi), {residual});
    phi.(residual) = 1 - sum(cellfun(@(n) phi.(n), others));
    if phi.(residual) <= 0
        error('mitoPhi: residual pool %s would get phi <= 0.', residual);
    end
end

function b = splitBound(bBase, pool_m, pool_mm, Bmito, f)
% Pool bounds of the model; the whole-mitochondrion bound Bmito (if finite)
% is split B_mm = f Bmito, B_m = (1 - f) Bmito.
    b = bBase;
    if isfinite(Bmito)
        b.(pool_mm) = f * Bmito;
        b.(pool_m)  = (1 - f) * Bmito;
    end
end

function B = minPoolShare(mC, pool, muStar, cfg)
% Smallest pool phi_p E_p that still supports mu* (the other pools as in mC):
%   min phi_p * v(synth_comp_prot_pool_p)  s.t.  mu >= mu* (1 - cfg.s04_muTol)
% NaN if infeasible.
    P = mC.phiPools;
    k = find(strcmp(P.names, pool), 1);
    iSynth = strcmp(mC.rxns, P.synthRxns{k});
    m = mC;
    m.lb(strcmp(m.rxns, cfg.rxnBiomass)) = muStar * (1 - cfg.s04_muTol);
    m.c(:) = 0;  m.c(iSynth) = P.phi.(pool);
    s = optimizeCbModel(m, 'min');
    B = NaN;
    if ~isempty(s.x) && strcmpi(s.origStat, 'OPTIMAL'), B = max(s.f, 0); end
end

function m = setPoolBound(m, pool, B)
% Pool bound phi_p E_p <= B of one pool (as setPhiCoefficients writes it:
% ub of synth_comp_prot_pool_p = B / phi_p); phi and the other pools unchanged.
    P = m.phiPools;
    k = find(strcmp(P.names, pool), 1);
    m.ub(strcmp(m.rxns, P.synthRxns{k})) = B / P.phi.(pool);
    m.phiPools.poolBound.(pool) = B;
end

function out = solveBound(mC, pool, B, rxnO2, rxnCO2, rxnEtOH)
% Max growth of mC (medium and objective set) with the pool bound of `pool`
% set to B (pool = '': mC as it is).
    m = mC;
    if ~isempty(pool), m = setPoolBound(m, pool, B); end
    s = optimizeCbModel(m, 'max');
    out = struct('ok', false, 'mu', NaN, 'O2', NaN, 'CO2', NaN, 'EtOH', NaN, ...
        'A_m', NaN, 'A_mm', NaN, 'Etot', NaN, 'Emass', NaN);
    if isempty(s.x) || ~strcmpi(s.origStat, 'OPTIMAL'), return; end
    cp = compartmentProtein(m, s.x);
    out.ok   = true;
    out.x    = s.x;
    out.mu   = s.f;
    out.O2   = abs(s.x(strcmp(m.rxns, rxnO2)));
    out.CO2  = abs(s.x(strcmp(m.rxns, rxnCO2)));
    out.EtOH = s.x(strcmp(m.rxns, rxnEtOH));
    out.A_m  = sum(cp.amount(strcmp(cp.compNames, 'm')));
    out.A_mm = sum(cp.amount(strcmp(cp.compNames, 'mm')));
    out.Etot = cp.Etot;          % budget sum phi_p E_p
    out.Emass = cp.enzymeTotal;  % total enzyme mass
    out.cp   = cp;
end

function sl = localSlope(x, y)
    good = ~isnan(x) & ~isnan(y);
    if nnz(good) < 2, sl = NaN; return; end
    p = polyfit(x(good), y(good), 1);
    sl = p(1);
end
