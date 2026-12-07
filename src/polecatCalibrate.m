function [ecModelCal, calib] = polecatCalibrate(ecModel, ecModelComp, opts, cal)
% polecatCalibrate  POLECAT step 3 (optional): calibrate the pool bounds B_p of a POLECAT model so that it
% reproduces the chemostat phenotype of the GECKO model it was built from
% (overflow onset, mu_max, and carbon uptake, O2 uptake and by-product
% secretion over the growth rate).
%
%   [ecModelCal, calib] = polecatCalibrate(ecModel, ecModelComp, opts, cal)
%
% ecModel      the GECKO 3 ecModel (reference phenotype)
% ecModelComp  its uncalibrated POLECAT model (polecatRestructure, then
%              polecatSetVolumeFractions)
% opts         complete chemostat settings, as returned by chemostatOptions
%              (not filled in here): reaction IDs of biomass,
%              carbon source (opts.rxnGlc), by-product (opts.rxnEtOH) and O2,
%              medium (opts.carbonRxns, opts.sideRxns), P_tot (opts.Ptot), ...
% cal          calibration settings, every field optional (defaults = the paper,
%              build/step3_calibrate_pool_bounds.m):
%   target       'gecko' = overflow onset of ecModel, or a measured onset D_crit [h^-1]
%   nSamples     Latin hypercube samples                                  [10000]
%   logRange     log10 of the factor r on the reference pool size         [-2 1]
%   seed         random seed of the sampling                              [1]
%   nDfit        growth rates of the fit grid, 0 ... 0.98 mu_max(GECKO)   [15]
%   fitWeights   struct glucose, oxygen, ethanol, muMax (weights of the distance) [1 each]
%   nTop         best samples given the overflow test                     [20]
%   margin       relative margin of the classes (crabtreeTest)            [0.05]
%   etohMin      by-product secretion that counts as overflow [mmol gDW^-1 h^-1] [0.05]
%   requireOverflow  true: the best sample must be classed 'Crabtree' (onset,
%                growth beyond it, by-product at mu_max); false: smallest
%                distance among the nTop, whatever its class           [true]
%   parallel     parfor over samples (needs a parallel pool or the Parallel
%                Computing Toolbox)                                       [false]
%   solver       LP solver set on the parallel workers                    ['gurobi']
%   report       progress message every this many samples                 [500]
%
% ecModelCal   POLECAT model with the calibrated bounds ([] if no sample passed)
% calib        record: reference values, reference pool sizes (calib.reference),
%              every sample (calib.samples), the best samples (calib.top), the
%              chosen bounds (calib.poolBound) and all settings
%
% Method (Step 3, PARTS 1-5):
%   1. Reference: overflow onset D* and mu_max of ecModel, and its curves on the
%      fit grid.
%   2. Reference size per pool: the smallest pool still allowing fully
%      respiratory growth at D* (minPoolSize), or, where that is 0, the pool
%      size in the minimal-E_tot respiratory solution at D*.
%   3. Latin hypercube over r_p (B_p = r_p B_ref,p, all pools at once); each
%      sample: mu_max and the curves; distance to ecModel
%        d = w_glc e_glc + w_O2 e_O2 + w_EtOH e_EtOH + w_mu |mu_max - mu_max,GECKO| / mu_max,GECKO
%   4. The nTop closest samples: overflow test (crabtreeTest). Best = the closest
%      one classed 'Crabtree' (or the closest, if cal.requireOverflow = false).
%   5. Bounds of the best sample written with setPhiCoefficients, checked again.
%
% Runtime: 1 + 2 x nDfit LPs per sample (31 with 15 grid points). Try a few
% hundred samples first.
%
% Requires: COBRA Toolbox (optimizeCbModel, changeRxnBounds), glucoseChemostatModel,
% overflowOnset, overflowCurves, minGlucoseUptake, minPoolSize, ethanolAtGrowth,
% crabtreeTest, setPhiCoefficients, validateRestructuredModel

    if nargin < 4 || isempty(cal), cal = struct(); end
    cal  = fillDefaults(cal);
    tStart = tic;

    if ~isfield(ecModelComp, 'phiPools') || (isfield(ecModelComp.phiPools, 'modelVersion') && ...
            strcmp(ecModelComp.phiPools.modelVersion, 'blank'))
        error('polecatCalibrate: set the volume fractions first (polecatSetVolumeFractions).');
    end
    P     = ecModelComp.phiPools;
    pools = P.names(:);
    nPool = numel(pools);
    if isfield(P, 'phiInput'), phi0 = P.phiInput; else, phi0 = P.phi; end
    w = cellfun(@(n) phi0.(n), pools);  w = w / sum(w);        % phi as written into S
    [~, synthIdx] = ismember(P.synthRxns(:), ecModelComp.rxns);
    poolLabel = cellfun(@(n, m) sprintf('%s (%s)', n, strjoin(m(:)', '+')), pools, P.members(:), ...
        'UniformOutput', false);

    %% Parallel workers
    nWorkers = 0;
    if cal.parallel
        if isempty(gcp('nocreate')), parpool; end
        srcDir     = fileparts(mfilename('fullpath'));
        solverName = cal.solver;
        feasTolC   = getCobraSolverParams('LP', 'feasTol');
        spmd
            changeCobraSolver(solverName, 'LP', 0);
            changeCobraSolverParams('LP', 'feasTol', feasTolC);
            maxNumCompThreads(1);
            addpath(srcDir);
        end
        nWorkers = Inf;
    end

    %% PART 1: reference phenotype of the GECKO model
    fprintf('\n--- Calibration 1/5: reference phenotype of the GECKO model ---\n');
    gk   = glucoseChemostatModel(ecModel, opts);
    gref = glucoseChemostatModel(ecModel, opts, opts.refPtot);     % fully respiratory minimum
    [onsetG, muG] = overflowOnset(gk, gref, opts);
    if ischar(cal.target) || isstring(cal.target)
        Dstar = onsetG;
    else
        Dstar = cal.target;
    end
    if ~(Dstar > 0)
        error(['polecatCalibrate: the GECKO model shows no overflow onset (D* = %g), so there ' ...
               'is no phenotype to calibrate to. Give a measured onset in cal.target.'], Dstar);
    end
    g0 = glucoseChemostatModel(setPhiCoefficients(ecModelComp, phi0, struct()), opts);   % no bounds
    [onset0, mu0] = overflowOnset(g0, gref, opts);
    if ~(mu0 > Dstar)
        error('polecatCalibrate: the model without bounds does not grow at D* = %.4f (mu_max %.4f).', ...
            Dstar, mu0);
    end
    gRefStar = minGlucoseUptake(gref, Dstar, opts);
    etG = ethanolAtGrowth(gk, 0.999 * muG, opts);
    et0 = ethanolAtGrowth(g0, 0.999 * mu0, opts);
    Dfit = linspace(0, 0.98 * muG, cal.nDfit);
    [~, YG] = overflowCurves(gk, Dfit, opts);
    fprintf('  GECKO:        onset %.4f, mu_max %.4f h^-1, by-product at mu_max %.3g; target D* = %.4f\n', ...
        onsetG, muG, etG, Dstar);
    fprintf('  uncalibrated: onset %.4f, mu_max %.4f h^-1, by-product at mu_max %.3g\n', onset0, mu0, et0);
    if cal.requireOverflow && ~(etG > cal.etohMin)
        warning(['The GECKO model itself secretes no by-product (> %g) at mu_max: no sample can be ' ...
                 'classed Crabtree. Consider cal.requireOverflow = false.'], cal.etohMin);
    end

    %% PART 2: reference pool sizes
    fprintf('\n--- Calibration 2/5: reference pool sizes at D* = %.4f ---\n', Dstar);
    Bstar = nan(nPool, 1);
    for p = 1:nPool
        Bstar(p) = minPoolSize(g0, synthIdx(p), w(p), Dstar, gRefStar, opts);
    end
    mS = g0;
    mS.lb(strcmp(mS.rxns, opts.rxnBiomass)) = Dstar;
    mS.lb(strcmp(mS.rxns, opts.rxnGlc)) = -(gRefStar * (1 + opts.onsetTol) + 1e-9);
    mS.c(:) = 0;  mS.c(strcmp(mS.rxns, 'prot_pool_exchange')) = 1;   % max exchange = min |E_tot|
    sS = optimizeCbModel(mS, 'max');
    if sS.stat ~= 1, error('polecatCalibrate: no fully respiratory solution at D*.'); end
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
    if isempty(sampled), error('polecatCalibrate: no pool has a reference size > 0.'); end

    %% PART 3: Latin hypercube
    nS   = cal.nSamples;
    nDim = numel(sampled);
    fprintf('\n--- Calibration 3/5: %d samples over %d pools (%s), r in [%g, %g] ---\n', nS, nDim, ...
        strjoin(pools(sampled)', ', '), 10^cal.logRange(1), 10^cal.logRange(2));
    rng(cal.seed);
    U = zeros(nS, nDim);
    for d = 1:nDim                                    % one stratum per sample in every dimension
        U(:, d) = (randperm(nS)' - rand(nS, 1)) / nS;
    end
    R  = 10 .^ (cal.logRange(1) + U * diff(cal.logRange));
    Bs = R .* Bref(sampled)';
    sIdx = synthIdx(sampled);
    wS   = w(sampled);

    muS = zeros(nS, 1);
    Yg  = nan(nS, cal.nDfit);  Yo = Yg;  Ye = Yg;
    every = cal.report;
    if cal.parallel
        dq = parallel.pool.DataQueue;
        afterEach(dq, @(i) fprintf('  sample %d of %d evaluated [%5.0f s]\n', i, nS, toc(tStart)));
    else
        dq = [];
    end
    parfor (i = 1:nS, nWorkers)
        m = g0;
        m.ub(sIdx) = Bs(i, :)' ./ wS;                 % E_tot,p <= B_p
        [mu, Yi] = overflowCurves(m, Dfit, opts);
        muS(i) = mu;
        Yg(i, :) = Yi(1, :);  Yo(i, :) = Yi(2, :);  Ye(i, :) = Yi(3, :);
        if mod(i, every) == 0
            if isempty(dq), fprintf('  sample %d of %d evaluated\n', i, nS); else, send(dq, i); end
        end
    end
    fprintf('  sampling done [%5.0f s]\n', toc(tStart));

    if any(isnan(YG(:))), warning('The GECKO model has no solution at some fit grid points.'); end
    sc  = max(abs(YG), [], 2);  sc(~(sc > 1e-9)) = 1;
    Yall = {Yg, Yo, Ye};  eY = cell(1, 3);
    for k = 1:3
        Ek = (Yall{k} - YG(k, :)) / sc(k);
        Ek(isnan(Ek)) = 1;                            % grid point not reached: error 1
        eY{k} = sqrt(mean(Ek .^ 2, 2));
    end
    [eGlc, eO2, eEt] = eY{:};
    eMu  = abs(muS - muG) / muG;
    fw   = cal.fitWeights;
    dist = fw.glucose * eGlc + fw.oxygen * eO2 + fw.ethanol * eEt + fw.muMax * eMu;
    [~, order] = sort(dist);

    rNames = strcat('r_', pools(sampled))';
    bNames = strcat('B_', pools(sampled))';
    sampTbl = [array2table((1:nS)', 'VariableNames', {'sample'}), ...
               array2table(R, 'VariableNames', rNames), array2table(Bs, 'VariableNames', bNames), ...
               table(muS, eGlc, eO2, eEt, eMu, dist, 'VariableNames', ...
                     {'muMax','errGlucose','errOxygen','errEthanol','errMuMax','distance'})];
    sampTbl = sampTbl(order, :);

    %% PART 4: overflow test of the best samples
    nTop = min(cal.nTop, nS);
    iTop = order(1:nTop);
    fprintf('\n--- Calibration 4/5: overflow test of the %d best samples ---\n', nTop);
    topOn = nan(nTop, 1);  topMu = nan(nTop, 1);  topEt = nan(nTop, 1);
    topCls = cell(nTop, 1);
    BsTop = Bs(iTop, :);
    margin = cal.margin;  etohMin = cal.etohMin;
    parfor (k = 1:nTop, nWorkers)
        m = g0;
        m.ub(sIdx) = BsTop(k, :)' ./ wS;
        [on, mu, et, cl] = crabtreeTest(m, gref, opts, mu0, margin, etohMin);
        topOn(k) = on;  topMu(k) = mu;  topEt(k) = et;  topCls{k} = cl;
    end
    topTbl = [table((1:nTop)', iTop, dist(iTop), topOn, topMu, topEt, topCls, ...
                    'VariableNames', {'rank','sample','distance','onset','muMax','ethanolTop','class'}), ...
              array2table(R(iTop, :), 'VariableNames', rNames), ...
              array2table(Bs(iTop, :), 'VariableNames', bNames)];
    disp(topTbl(:, 1:7));

    if cal.requireOverflow
        kBest = find(strcmp(topCls, 'Crabtree'), 1);
    else
        kBest = 1;
    end

    calib = struct('cal', cal, 'opts', opts, 'Dstar', Dstar, 'onsetGecko', onsetG, ...
        'muMaxGecko', muG, 'ethanolGecko', etG, 'onsetUncalibrated', onset0, ...
        'muMaxUncalibrated', mu0, 'ethanolUncalibrated', et0, 'Dfit', Dfit, 'YGecko', YG, ...
        'reference', refTbl, 'samples', sampTbl, 'top', topTbl, 'poolBound', struct(), ...
        'bestSample', []);

    %% PART 5: calibrated model
    fprintf('\n--- Calibration 5/5: calibrated model ---\n');
    if isempty(kBest)
        ecModelCal = [];
        warning(['None of the %d best samples is classed Crabtree; no calibrated model. ' ...
                 'Increase cal.nTop or cal.nSamples, change cal.logRange, or set ' ...
                 'cal.requireOverflow = false.'], nTop);
        return
    end
    iBest = iTop(kBest);
    Bcal = cell2struct(num2cell(Bs(iBest, :)'), pools(sampled), 1);
    m = setPhiCoefficients(ecModelComp, phi0, Bcal);
    [onB, muB, etB, clsB] = crabtreeTest(glucoseChemostatModel(m, opts), gref, opts, mu0, ...
        cal.margin, cal.etohMin);
    rec = struct('version', 'calibrated', 'poolBound', m.phiPools.poolBound, ...
        'onsetTarget', Dstar, 'onsetGecko', onsetG, 'muMaxGecko', muG, 'onsetBounded', onB, ...
        'muMaxBounded', muB, 'ethanolTop', etB, 'class', clsB, 'opts', opts, ...
        'date', char(datetime('now')), 'source', 'polecatCalibrate', ...
        'method', 'latinHypercube', 'sample', iBest, 'distance', dist(iBest), ...
        'r', cell2struct(num2cell(R(iBest, :)'), pools(sampled), 1), ...
        'Bref', cell2struct(num2cell(Bref(sampled)), pools(sampled), 1), ...
        'nSamples', nS, 'logRange', cal.logRange, 'seed', cal.seed, ...
        'fitWeights', cal.fitWeights, 'target', cal.target);
    m.phiPools.modelVersion = 'calibrated';
    m.phiPools.calibration  = rec;
    validateRestructuredModel(m);
    ecModelCal = m;
    calib.poolBound  = Bcal;
    calib.bestSample = iBest;

    fprintf('  sample %d (rank %d): distance %.4f; onset %.4f (D* %.4f), mu_max %.4f (GECKO %.4f), %s\n', ...
        iBest, kBest, dist(iBest), onB, Dstar, muB, muG, clsB);
    for d = 1:nDim
        p = sampled(d);
        fprintf('    %-16s B = %10.4g mg gDW^-1  (enzyme mass allowed %10.4g)\n', poolLabel{p}, ...
            Bs(iBest, d), Bs(iBest, d) / w(p));
    end
    fprintf('  calibration done in %.0f s\n', toc(tStart));
end

function cal = fillDefaults(cal)
% settings of the paper (build/step3_calibrate_pool_bounds.m)
    d.target          = 'gecko';
    d.nSamples        = 10000;
    d.logRange        = [-2 1];
    d.seed            = 1;
    d.nDfit           = 15;
    d.fitWeights      = struct('glucose', 1, 'oxygen', 1, 'ethanol', 1, 'muMax', 1);
    d.nTop            = 20;
    d.margin          = 0.05;
    d.etohMin         = 0.05;
    d.requireOverflow = true;
    d.parallel        = false;
    d.solver          = 'gurobi';
    d.report          = 500;
    f = fieldnames(d);
    for k = 1:numel(f)
        if ~isfield(cal, f{k}) || isempty(cal.(f{k})), cal.(f{k}) = d.(f{k}); end
    end
end
