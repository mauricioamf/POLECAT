function ecModelComp = polecatSetVolumeFractions(ecModelComp, cfg)
% polecatSetVolumeFractions  POLECAT step 2: weight every compartment pool by the
% volume fraction phi_p of its compartment(s) (the 'uncalibrated' model).
%
%   ecModelComp = polecatSetVolumeFractions(ecModelComp)        yeast values (as the paper)
%   ecModelComp = polecatSetVolumeFractions(ecModelComp, cfg)
%
% ecModelComp  blank slate from polecatRestructure (or a POLECAT model whose phi
%              should be replaced; existing pool bounds are kept)
%
% After this step each mg of enzyme in pool p costs phi_p mg of the protein
% budget: E_tot = sum_p phi_p E_p <= P_tot (manuscript Eq. 4). phi_p is written
% into S as the coefficient of prot_pool in synth_comp_prot_pool_<p>, so every
% problem stays a linear program. The phi values sum to 1.
%
% cfg (every field optional; defaults = the ecaYeast-GEM values of the paper,
% build/step2_build_ecayeastgem.m):
%   phiMeasured   struct, measured volume fraction per pool (fraction of the cell
%                 volume). Yeast: Perktold et al. 2007, cell volume 86 um^3 (Chan
%                 and Marshall 2014).
%   residualPool  pool that receives 1 - sum(all other phi)                 ['c']
%   baseValue     phi of each unmeasured pool, strategy 'base'              [1e-3]
%   sampleAlpha   Dirichlet concentrations, strategy 'sample'               [struct()]
%   sampleSeed    seed of the Dirichlet draw, strategy 'sample'             [1]
% The strategy for pools without a measured value ('group', 'base', 'sample') was
% chosen in polecatRestructure (phiPools.strategy); see completePhiCoefficients.
%
% The code is that of Step 2 section 6 and the version record of section 7
% (build/step2_build_ecayeastgem.m).
%
% Requires: completePhiCoefficients, setPhiCoefficients, validateRestructuredModel

    if nargin < 2 || isempty(cfg), cfg = struct(); end
    cfg = fillDefaults(cfg);
    if ~isfield(ecModelComp, 'phiPools')
        error('polecatSetVolumeFractions: no phiPools; run polecatRestructure first.');
    end
    P = ecModelComp.phiPools;
    pool_names = P.names;
    used_comps = P.usedComps;
    poolOf     = P.poolOfComp;
    groups     = P.groups;

    % Measured phi and the compartments each value covers (whole organelle: the
    % measured compartment plus the ones groups maps onto it, e.g. m -> {m, mm}).
    % Not used to build the model; kept for comparisons with morphometry.
    ecModelComp.phiPools.residualPool = cfg.residualPool;
    ecModelComp.phiPools.phiMeasured  = cfg.phiMeasured;
    measuredComps = struct();
    gFields = fieldnames(groups);
    mFields = fieldnames(cfg.phiMeasured);
    for k = 1:numel(mFields)
        covered = [mFields(k); gFields(cellfun(@(g) strcmp(groups.(g), mFields{k}), gFields))];
        measuredComps.(mFields{k}) = intersect(covered, used_comps, 'stable');
    end
    ecModelComp.phiPools.measuredComps = measuredComps;

    % Full phi vector (one value per pool, sum 1) and write it into S
    phiOpts = struct('baseValue', cfg.baseValue, 'alpha', cfg.sampleAlpha, ...
                     'seed', cfg.sampleSeed);
    phi = completePhiCoefficients(cfg.phiMeasured, pool_names, cfg.residualPool, ...
                                  P.strategy, phiOpts);
    ecModelComp = setPhiCoefficients(ecModelComp, phi);    % keeps stored pool bounds

    % Per-compartment view, kept for scripts that list model compartments
    ecModelComp.phi_compartments = struct();
    for k = 1:numel(used_comps)
        ecModelComp.phi_compartments.(used_comps{k}) = phi.(poolOf{k});
    end

    Ptot = abs(ecModelComp.lb(strcmp(ecModelComp.rxns, 'prot_pool_exchange')));
    fprintf('\nphi written into S (sum = %.6f), Ptot = %.4g:\n', ...
        sum(cellfun(@(n) phi.(n), pool_names)), Ptot);
    for p = 1:numel(pool_names)
        fprintf('  %-4s phi = %.6f  <- %s\n', pool_names{p}, phi.(pool_names{p}), ...
            strjoin(P.members{p}(:)', ', '));
    end

    % Version record
    ecModelComp.phiPools.modelVersion = 'uncalibrated';
    ecModelComp.phiPools.calibration  = struct('version', 'uncalibrated', ...
        'poolBound', ecModelComp.phiPools.poolBound, 'onsetTarget', NaN, 'onsetGecko', NaN, ...
        'muMaxGecko', NaN, 'onsetBounded', NaN, 'muMaxBounded', NaN, ...
        'date', char(datetime('now')), 'source', 'polecatSetVolumeFractions');
    validateRestructuredModel(ecModelComp);
    disp('POLECAT: volume fractions set (uncalibrated model validated).');
end

function cfg = fillDefaults(cfg)
% ecaYeast-GEM values of the paper (build/step2_build_ecayeastgem.m)
    d.phiMeasured = struct( ...                    % Perktold et al. 2007; 86 um^3, Chan and Marshall 2014
        'er', 0.4/86, ...                          % endoplasmic reticulum
        'lp', 0.4/86, ...                          % lipid particle
        'm',  1.7/86, ...                          % mitochondrion (matrix + inner membrane)
        'n',  5.3/86, ...                          % nucleus
        'v',  14.1/86);                            % vacuole
    d.residualPool = 'c';
    d.baseValue    = 1e-3;
    d.sampleAlpha  = struct();
    d.sampleSeed   = 1;
    f = fieldnames(d);
    for k = 1:numel(f)
        if ~isfield(cfg, f{k}), cfg.(f{k}) = d.(f{k}); end
    end
end
