%% step3_calibrate_pool_bounds.m
% Step 3: bounds on the compartment pools (run after Step 2), fitted by
% sampling all six pools together.
%
% Model (Step 2): E_tot,p = phi_p E_p,  sum_p E_tot,p = E_tot <= P_tot, and the
% bound fixes the size of each pool:
%
%     E_tot,p <= B_p   [mg gDW^-1]      (ub of synth_comp_prot_pool_p = B_p / phi_p)
%
% PART 1  reference: ecYeastGEM<kcats> in the glucose chemostat: overflow onset
%         D* (or a measured value, cfg.cal_target), mu_max, and its curves on
%         the fit grid D_k = 0 ... 0.98 mu_max (cfg.cal_nDfit points)
% PART 2  reference pool size per pool, B_ref,p:
%           B_p*      smallest pool p that still allows fully respiratory growth
%                     at D* (minPoolSize: min phi_p E_p s.t. mu >= D*, glucose
%                     uptake <= respiratory minimum), where B_p* > 0
%           S_p       otherwise (B_p* = 0: no enzyme needed at D*): the size of
%                     pool p in the fully respiratory solution at D* with minimal
%                     E_tot (uncalibrated model)
%         Pools with B_ref,p = 0 are not sampled (no bound).
% PART 3  Latin hypercube over the sampled pools: cfg.cal_nSamples combinations
%         of B_p = r_p B_ref,p, log10 r_p uniform in cfg.cal_logRange (all pools
%         bounded at once). Each sample: mu_max and the curves on the fit grid
%         (overflowCurves, Sim 1 protocol), and its distance to ecYeastGEM:
%
%           d = w_glc e_glc + w_O2 e_O2 + w_EtOH e_EtOH + w_mu |mu_max - mu_max,GECKO| / mu_max,GECKO
%
%           e_y = root mean square over the grid of (y - y_GECKO) / max|y_GECKO|;
%                 a grid point the sample cannot reach (D > its mu_max) counts as 1
%           weights w: cfg.cal_fitWeights
% PART 4  the cfg.cal_nTop samples with the smallest d: Crabtree test
%         (crabtreeTest: onset with growth beyond it and ethanol > cfg.cal_etohMin
%         at mu_max) and full chemostat curves (chemostatSweep). Best = the one
%         with the smallest d among those labelled 'Crabtree'.
% PART 5  model versions: 'calibrated' = the best sample's bounds on all sampled
%         pools; 'expData' = cfg.cal_measured. Saved as
%         models/ecYeastGEMComp_<kcats>_<version>.mat
%
% Outputs (results/calibration, names start with cfg.kcats, resultFile):
%   <kcats>_step3_reference.csv   B_p*, S_p and B_ref,p per pool
%   <kcats>_step3_samples.csv     every sample: r_p, B_p, mu_max, error terms, d
%   <kcats>_step3_top.csv         best samples: d, onset, mu_max, ethanol, class
%   <kcats>_step3_sampling.mat    all samples, settings and curves
%
% Runtime: each sample is 1 + 2 x cfg.cal_nDfit LPs (31 with 15 grid points);
% 10000 samples = 310000 LPs. cfg.cal_parallel = true runs them in a parfor
% (Parallel Computing Toolbox); try a small cfg.cal_nSamples first.
% DO NOT RERUN for the paper: the calibrated models and the sampling record are
% shipped (models/, results/calibration/). The paper used kcats = 'relaxed'.
%
% Inputs:   models/ecYeastGEM_<kcats>.mat, models/ecYeastGEMComp_<kcats>_uncalibrated.mat
% Paper:    Methods (calibration of B_p); every calibrated result
% Requires: config, loadCompModel, setPhiCoefficients, chemostatOptions,
% glucoseChemostatModel, minGlucoseUptake, overflowOnset, chemostatSweep,
% minPoolSize, crabtreeTest, ethanolAtGrowth, overflowCurves, resultFile,
% validateRestructuredModel.

%% Solver (the script was run as a batch job on an HPC cluster; COBRA Toolbox,
% RAVEN and Gurobi must be on the MATLAB path)
initCobraToolbox(false);
changeCobraSolver('gurobi', 'LP');
changeCobraSolverParams('LP', 'feasTol', 1e-9);
clc;clear

addpath(fileparts(fileparts(mfilename('fullpath'))));   % repository root (config.m)
repo   = config();
srcDir = repo.src;         % added on the parallel workers too

tStart = tic;

%% Configuration
cfg.kcats          = 'relaxed';        % 'unrelaxed' | 'relaxed': ecYeastGEM_<kcats>.mat, ecYeastGEMComp_<kcats>_*.mat
cfg.modelTag       = cfg.kcats;     % output names (resultFile); Step 3 writes several versions
cfg.cal_target     = 'gecko';       % 'gecko' = onset of ecYeastGEM<kcats>, or a measured D_crit [h^-1]
cfg.cal_nSamples   = 10000;         % Latin hypercube samples
cfg.cal_logRange   = [-2 1];        % log10 r: r in [0.01, 10]
cfg.cal_seed       = 1;             % random seed of the sampling
cfg.cal_nDfit      = 15;            % fit grid: D = 0 ... 0.98 mu_max of ecYeastGEM
cfg.cal_fitWeights = struct('glucose', 1, 'oxygen', 1, 'ethanol', 1, 'muMax', 1);
cfg.cal_nTop       = 20;            % best samples given the Crabtree test and full curves
cfg.cal_margin     = 0.05;          % relative margin of the classes (crabtreeTest)
cfg.cal_etohMin    = 0.05;          % mmol gDW^-1 h^-1: ethanol that counts as Crabtree
cfg.cal_parallel   = true;          % parfor over samples (Parallel Computing Toolbox)
cfg.cal_solver     = 'gurobi';      % solver set on the parallel workers
cfg.cal_report     = 500;           % progress message every this many samples
cfg.cal_measured   = struct();      % 'expData': one value per pool, e.g. struct('m', 1.2)
cfg.cal_measuredAs = 'pool';        % 'pool': values are B_p = phi_p E_p | 'mass': values are E_p
cfg.cal_nD         = 25;            % growth rates per full chemostat curve (PART 4)

opts = chemostatOptions();          % glucose chemostat medium and reaction IDs
opts.Ptot       = 125;              % mg gDW^-1
opts.bisectIter = 20;               % onset resolution mu_max / 2^20 (default 40)
opts.nD         = cfg.cal_nD;

cfg.outDir = fullfile(repo.results, 'calibration');
if ~exist(cfg.outDir, 'dir'), mkdir(cfg.outDir); end

%% Load models
load(fullfile(repo.models, ['ecYeastGEM_' cfg.kcats '.mat']))   % ecModel (GECKO reference)
[base, tagBase] = loadCompModel('uncalibrated', [], cfg.kcats);   % Step 2 model, no bounds

P     = base.phiPools;
pools = P.names(:);
nPool = numel(pools);
if isfield(P, 'phiInput'), phi0 = P.phiInput; else, phi0 = P.phi; end
w = cellfun(@(n) phi0.(n), pools);  w = w / sum(w);        % phi as written into S
[~, synthIdx] = ismember(P.synthRxns(:), base.rxns);
poolLabel = cellfun(@(n, m) sprintf('%s (%s)', n, strjoin(m(:)', '+')), pools, P.members(:), ...
    'UniformOutput', false);
labG = ['ecYeastGEM' cfg.kcats];
labU = ['uncalibrated' upper(cfg.kcats(1)) cfg.kcats(2:end)];

%% Parallel workers
if cfg.cal_parallel
    nW = str2double(getenv('SLURM_CPUS_PER_TASK'));  if isnan(nW), nW = feature('numcores'); end
    c  = parcluster('local');
    c.JobStorageLocation = fullfile(tempdir, ['pjob_' getenv('SLURM_JOB_ID')]);
    if ~exist(c.JobStorageLocation, 'dir'), mkdir(c.JobStorageLocation); end
    if isempty(gcp('nocreate')), parpool(c, nW); end
    solverName = cfg.cal_solver;
    feasTolC   = getCobraSolverParams('LP', 'feasTol');
    spmd
        changeCobraSolver(solverName, 'LP', 0);
        changeCobraSolverParams('LP', 'feasTol', feasTolC);
        [~, logName] = fileparts(tempname);
        changeCobraSolverParams('LP', 'logFile', fullfile(tempdir, [logName '.log']));
        maxNumCompThreads(1);
        addpath(srcDir);
    end
end
nWorkers = 0;  if cfg.cal_parallel, nWorkers = Inf; end      % parfor (i = ..., nWorkers)

%% PART 1: reference
fprintf('\n--- PART 1: reference ---\n');
gk   = glucoseChemostatModel(ecModel, opts);
gref = glucoseChemostatModel(ecModel, opts, opts.refPtot);     % fully respiratory minimum
[onsetG, muG] = overflowOnset(gk, gref, opts);
if ischar(cfg.cal_target) || isstring(cfg.cal_target)
    Dstar = onsetG;
else
    Dstar = cfg.cal_target;
end
if ~(Dstar > 0), error('No overflow onset to calibrate to (D* = %g).', Dstar); end
g0 = glucoseChemostatModel(setPhiCoefficients(base, phi0, struct()), opts);   % no bounds
[onset0, mu0] = overflowOnset(g0, gref, opts);
if ~(mu0 > Dstar), error('The model without bounds does not grow at D* = %.4f (mu_max %.4f).', Dstar, mu0); end
gRefStar = minGlucoseUptake(gref, Dstar, opts);
etG = ethanolAtGrowth(gk, 0.999 * muG, opts);
et0 = ethanolAtGrowth(g0, 0.999 * mu0, opts);
Dfit = linspace(0, 0.98 * muG, cfg.cal_nDfit);
[~, YG] = overflowCurves(gk, Dfit, opts);                       % 3 x nDfit: glucose, O2, ethanol
fprintf('  %s: onset %.4f, mu_max %.4f h^-1, ethanol at mu_max %.3g; target D* = %.4f\n', ...
    labG, onsetG, muG, etG, Dstar);
fprintf('  %s: onset %.4f, mu_max %.4f h^-1, ethanol at mu_max %.3g\n', labU, onset0, mu0, et0);
if ~(etG > cfg.cal_etohMin)
    warning('%s itself secretes no ethanol (> %g) at mu_max: no sample can be labelled Crabtree.', ...
        labG, cfg.cal_etohMin);
end
fprintf('  [%5.0f s]\n', toc(tStart));

%% PART 2: reference pool sizes
fprintf('\n--- PART 2: reference pool sizes at D* = %.4f ---\n', Dstar);
Bstar = nan(nPool, 1);
for p = 1:nPool
    Bstar(p) = minPoolSize(g0, synthIdx(p), w(p), Dstar, gRefStar, opts);
end
% S_p: pool sizes in the fully respiratory solution at D* with minimal E_tot
mS = g0;
mS.lb(strcmp(mS.rxns, opts.rxnBiomass)) = Dstar;
mS.lb(strcmp(mS.rxns, opts.rxnGlc)) = -(gRefStar * (1 + opts.onsetTol) + 1e-9);
mS.c(:) = 0;  mS.c(strcmp(mS.rxns, 'prot_pool_exchange')) = 1;   % max exchange = min |E_tot|
sS = optimizeCbModel(mS, 'max');
if sS.stat ~= 1, error('No fully respiratory solution at D* in %s.', labU); end
Sp = w .* sS.x(synthIdx);
Bref = Bstar;  src = repmat({'B*'}, nPool, 1);
useS = ~(Bstar > 1e-9);
Bref(useS) = Sp(useS);  src(useS) = {'size at D*'};
sampled = find(Bref > 1e-9 & isfinite(Bref));
src(setdiff(1:nPool, sampled)) = {'not sampled'};
fprintf('  %-16s %12s %12s %12s   %s\n', 'pool', 'B*', 'size at D*', 'B_ref', 'reference');
for p = 1:nPool
    fprintf('  %-16s %12.4g %12.4g %12.4g   %s\n', poolLabel{p}, Bstar(p), Sp(p), Bref(p), src{p});
end
refTbl = table(pools, w, Bstar, Sp, Bref, src, ...
    'VariableNames', {'pool','phi','Bstar','sizeAtDstar','Bref','reference'});
writetable(refTbl, resultFile(cfg, 'step3_reference.csv'));
if isempty(sampled), error('No pool has a reference size > 0: nothing to sample.'); end
fprintf('  [%5.0f s]\n', toc(tStart));

%% PART 3: Latin hypercube over all sampled pools
nS   = cfg.cal_nSamples;
nDim = numel(sampled);
fprintf('\n--- PART 3: %d samples over %d pools (%s), r in [%g, %g] ---\n', nS, nDim, ...
    strjoin(pools(sampled)', ', '), 10^cfg.cal_logRange(1), 10^cfg.cal_logRange(2));
rng(cfg.cal_seed);
U = zeros(nS, nDim);
for d = 1:nDim                                    % one stratum per sample in every dimension
    U(:, d) = (randperm(nS)' - rand(nS, 1)) / nS;
end
R  = 10 .^ (cfg.cal_logRange(1) + U * diff(cfg.cal_logRange));   % nS x nDim
Bs = R .* Bref(sampled)';                                          % pool bounds B_p
sIdx = synthIdx(sampled);
wS   = w(sampled);

muS = zeros(nS, 1);
Yg  = nan(nS, cfg.cal_nDfit);  Yo = Yg;  Ye = Yg;
every = cfg.cal_report;
if cfg.cal_parallel                               % progress messages from the workers
    dq = parallel.pool.DataQueue;
    afterEach(dq, @(i) fprintf('  sample %d of %d evaluated [%5.0f s]\n', i, nS, toc(tStart)));
else
    dq = [];
end
parfor (i = 1:nS, nWorkers)
    m = g0;
    m.ub(sIdx) = Bs(i, :)' ./ wS;                 % E_tot,p <= B_p (as setPhiCoefficients)
    [mu, Yi] = overflowCurves(m, Dfit, opts);
    muS(i) = mu;
    Yg(i, :) = Yi(1, :);  Yo(i, :) = Yi(2, :);  Ye(i, :) = Yi(3, :);
    if mod(i, every) == 0
        if isempty(dq), fprintf('  sample %d of %d evaluated\n', i, nS); else, send(dq, i); end
    end
end
fprintf('  sampling done [%5.0f s]\n', toc(tStart));

% distance to ecYeastGEM
if any(isnan(YG(:))), warning('%s has no solution at some fit grid points.', labG); end
sc  = max(abs(YG), [], 2);  sc(~(sc > 1e-9)) = 1;              % scale per read-out
Yall = {Yg, Yo, Ye};  eY = cell(1, 3);
for k = 1:3
    Ek = (Yall{k} - YG(k, :)) / sc(k);
    Ek(isnan(Ek)) = 1;                            % grid point not reached: error 1 (full scale)
    eY{k} = sqrt(mean(Ek .^ 2, 2));
end
[eGlc, eO2, eEt] = eY{:};
eMu  = abs(muS - muG) / muG;
fw   = cfg.cal_fitWeights;
dist = fw.glucose * eGlc + fw.oxygen * eO2 + fw.ethanol * eEt + fw.muMax * eMu;
[~, order] = sort(dist);

rNames = strcat('r_', pools(sampled))';
bNames = strcat('B_', pools(sampled))';
sampTbl = [array2table((1:nS)', 'VariableNames', {'sample'}), ...
           array2table(R, 'VariableNames', rNames), array2table(Bs, 'VariableNames', bNames), ...
           table(muS, eGlc, eO2, eEt, eMu, dist, ...
                 'VariableNames', {'muMax','errGlucose','errOxygen','errEthanol','errMuMax','distance'})];
writetable(sampTbl(order, :), resultFile(cfg, 'step3_samples.csv'));

%% PART 4: best samples: Crabtree test and full curves
nTop = min(cfg.cal_nTop, nS);
iTop = order(1:nTop);
fprintf('\n--- PART 4: Crabtree test of the %d best samples ---\n', nTop);
topOn = nan(nTop, 1);  topMu = nan(nTop, 1);  topEt = nan(nTop, 1);
topCls = cell(nTop, 1);  topCurves = cell(nTop, 1);
BsTop = Bs(iTop, :);
margin = cfg.cal_margin;  etohMin = cfg.cal_etohMin;
parfor (k = 1:nTop, nWorkers)
    m = g0;
    m.ub(sIdx) = BsTop(k, :)' ./ wS;
    [on, mu, et, cl] = crabtreeTest(m, gref, opts, mu0, margin, etohMin);
    topOn(k) = on;  topMu(k) = mu;  topEt(k) = et;  topCls{k} = cl;
    if mu > 0
        topCurves{k} = chemostatSweep(m, opts, mu, sprintf('rank %d', k));
    end
end
fprintf('  %4s %8s %9s %8s %8s %9s  %-20s %s\n', 'rank', 'sample', 'distance', 'onset', 'mu_max', ...
    'ethanol', 'class', strjoin(rNames, '  '));
for k = 1:nTop
    fprintf('  %4d %8d %9.4f %8.4f %8.4f %9.3g  %-20s %s\n', k, iTop(k), dist(iTop(k)), topOn(k), ...
        topMu(k), topEt(k), topCls{k}, sprintf('%7.3g ', R(iTop(k), :)));
end
topTbl = [table((1:nTop)', iTop, dist(iTop), topOn, topMu, topEt, topCls, ...
                'VariableNames', {'rank','sample','distance','onset','muMax','ethanolTop','class'}), ...
          array2table(R(iTop, :), 'VariableNames', rNames), ...
          array2table(Bs(iTop, :), 'VariableNames', bNames)];
writetable(topTbl, resultFile(cfg, 'step3_top.csv'));

kBest = find(strcmp(topCls, 'Crabtree'), 1);
isC   = strcmp(topCls, 'Crabtree');
fprintf('\n=== Best combination (ecYeastGEM%s: onset %.4f, mu_max %.4f) ===\n', cfg.kcats, onsetG, muG);
if isempty(kBest)
    iBest = [];
    warning(['None of the %d best samples is labelled Crabtree; ''calibrated'' not written. ' ...
             'Increase cfg.cal_nTop or cfg.cal_nSamples, or change cfg.cal_logRange.'], nTop);
else
    iBest = iTop(kBest);
    fprintf('  rank %d (sample %d): distance %.4f (glucose %.3f, O2 %.3f, ethanol %.3f, mu_max %.3f)\n', ...
        kBest, iBest, dist(iBest), eGlc(iBest), eO2(iBest), eEt(iBest), eMu(iBest));
    fprintf('  onset %.4f, mu_max %.4f, ethanol at mu_max %.3g\n', topOn(kBest), topMu(kBest), topEt(kBest));
    for d = 1:nDim
        p = sampled(d);
        fprintf('    %-16s r = %8.4g  B = %10.4g mg gDW^-1  (mass allowed %10.4g)\n', poolLabel{p}, ...
            R(iBest, d), Bs(iBest, d), Bs(iBest, d) / w(p));
    end
    fprintf('  r range over the %d Crabtree samples among the %d best:\n', nnz(isC), nTop);
    for d = 1:nDim
        fprintf('    %-16s %8.4g - %8.4g\n', poolLabel{sampled(d)}, min(R(iTop(isC), d)), max(R(iTop(isC), d)));
    end
end

refG = chemostatSweep(gk, opts, muG, labG);
refU = chemostatSweep(g0, opts, mu0, labU);
save(resultFile(cfg, 'step3_sampling.mat'), 'cfg', 'opts', 'labG', 'labU', 'tagBase', 'pools', ...
    'poolLabel', 'w', 'Dstar', 'onsetG', 'muG', 'etG', 'onset0', 'mu0', 'et0', 'Bstar', 'Sp', 'Bref', ...
    'sampled', 'R', 'Bs', 'muS', 'Dfit', 'YG', 'Yg', 'Yo', 'Ye', 'eGlc', 'eO2', 'eEt', 'eMu', 'dist', ...
    'order', 'iTop', 'topOn', 'topMu', 'topEt', 'topCls', 'topCurves', 'iBest', 'refG', 'refU');
fprintf('  [%5.0f s]\n', toc(tStart));

%% PART 5: model versions
fprintf('\n--- PART 5: model versions ---\n');
% 'calibrated': bounds of the best sample on every sampled pool
if ~isempty(iBest)
    Bcal = cell2struct(num2cell(Bs(iBest, :)'), pools(sampled), 1);
    saveVersion(base, phi0, Bcal, 'calibrated', gref, onsetG, muG, Dstar, mu0, opts, cfg, ...
        struct('method', 'latinHypercube', 'sample', iBest, 'distance', dist(iBest), ...
               'r', cell2struct(num2cell(R(iBest, :)'), pools(sampled), 1), ...
               'Bref', cell2struct(num2cell(Bref(sampled)), pools(sampled), 1), ...
               'nSamples', nS, 'logRange', cfg.cal_logRange, 'seed', cfg.cal_seed, ...
               'fitWeights', cfg.cal_fitWeights, 'target', cfg.cal_target));
end
% 'expData'
if ~isempty(fieldnames(cfg.cal_measured))
    Bexp = struct();  fm = fieldnames(cfg.cal_measured);
    for k = 1:numel(fm)
        pk = find(strcmp(pools, fm{k}));
        if isempty(pk), error('cfg.cal_measured.%s: not a pool.', fm{k}); end
        val = cfg.cal_measured.(fm{k});
        if strcmpi(cfg.cal_measuredAs, 'mass'), val = w(pk) * val; end   % E_p -> B_p = phi_p E_p
        Bexp.(fm{k}) = val;
    end
    saveVersion(base, phi0, Bexp, 'expData', gref, onsetG, muG, Dstar, mu0, opts, cfg, ...
        struct('measured', cfg.cal_measured, 'measuredAs', cfg.cal_measuredAs));
end
fprintf('\nStep 3 done in %.0f s -> %s\n', toc(tStart), cfg.outDir);

%% Local functions
function saveVersion(base, phi0, Bs, version, gref, onsetG, muG, Dstar, mu0, opts, cfg, extra)
% write the bounds, check onset and mu_max, store the record, save the file
    m = setPhiCoefficients(base, phi0, Bs);
    [onB, muB, etB, clsB] = crabtreeTest(glucoseChemostatModel(m, opts), gref, opts, mu0, cfg.cal_margin, cfg.cal_etohMin);
    rec = struct('version', version, 'kcats', cfg.kcats, 'poolBound', m.phiPools.poolBound, ...
        'onsetTarget', Dstar, 'onsetGecko', onsetG, 'muMaxGecko', muG, 'onsetBounded', onB, ...
        'muMaxBounded', muB, 'ethanolTop', etB, 'class', clsB, 'opts', opts, ...
        'date', char(datetime('now')), 'source', 'Step3_calibration');
    fe = fieldnames(extra);
    for k = 1:numel(fe), rec.(fe{k}) = extra.(fe{k}); end
    m.phiPools.modelVersion = version;
    m.phiPools.calibration  = rec;
    validateRestructuredModel(m);
    ecModelComp = m; %#ok<NASGU>
    repo = config();
    f = fullfile(repo.models, sprintf('ecYeastGEMComp_%s_%s.mat', cfg.kcats, version));
    save(f, 'ecModelComp');
    bn = fieldnames(Bs);
    fprintf(['  %-11s bounds: %s\n              onset %.4f (D* %.4f), mu_max %.4f (ecYeastGEM %.4f), ' ...
             'ethanol at mu_max %.3g, %s; saved %s\n'], ...
        version, strjoin(cellfun(@(n) sprintf('%s = %.4g', n, Bs.(n)), bn, 'UniformOutput', false)', ', '), ...
        onB, Dstar, muB, muG, etB, rec.class, f);
    if ~strcmp(rec.class, 'Crabtree')
        warning('Version ''%s'' is ''%s'', not ''Crabtree''.', version, rec.class);
    end
end
