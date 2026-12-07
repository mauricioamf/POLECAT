function [ecModelComp, tag] = loadCompModel(version, modelDir, kcats)
% loadCompModel  Load one version of the compartment model.
%
%   ecModelComp        = loadCompModel(version)
%   ecModelComp        = loadCompModel(version, modelDir)     default modelDir = models/ (config)
%   [ecModelComp, tag] = loadCompModel(version, modelDir, kcats)
%
% version:  'uncalibrated' (written by Step 2) | 'calibrated' | 'expData'
%           (written by build/step3_calibrate_pool_bounds.m)
% kcats:    'unrelaxed' (default) | 'relaxed': kcats of the GECKO model the
%           compartment model was built from (ecYeastGEM_unrelaxed /
%           ecYeastGEM_relaxed)
% File:     <modelDir>/ecYeastGEMComp_<kcats>_<version>.mat (variable ecModelComp),
%           e.g. ecYeastGEMComp_relaxed_calibrated.mat
% tag:      '<kcats>_<version>', e.g. 'relaxed_calibrated': the name part that
%           identifies the loaded model, for output file names (resultFile)
% The model is validated, and its phi, pool bounds and calibration record
% are printed.

    if nargin < 2 || isempty(modelDir), repo = config(); modelDir = repo.models; end
    if nargin < 3 || isempty(kcats), kcats = 'unrelaxed'; end
    valid = {'uncalibrated', 'calibrated', 'expData'};
    if ~(ischar(version) || isstring(version)) || ~any(strcmp(version, valid))
        error('loadCompModel: version must be one of: %s.', strjoin(valid, ', '));
    end
    version = char(version);
    kcats   = char(kcats);
    tag     = sprintf('%s_%s', kcats, version);
    f = fullfile(modelDir, sprintf('ecYeastGEMComp_%s.mat', tag));
    if ~isfile(f)
        if strcmp(version, 'uncalibrated'), src = 'build/step2_build_ecayeastgem.m'; else, src = 'build/step3_calibrate_pool_bounds.m'; end
        error('loadCompModel: %s not found. Run %s first.', f, src);
    end
    S = load(f, 'ecModelComp');
    if ~isfield(S, 'ecModelComp'), error('loadCompModel: %s has no variable ecModelComp.', f); end
    ecModelComp = S.ecModelComp;
    validateRestructuredModel(ecModelComp);

    P = ecModelComp.phiPools;
    if ~isfield(P, 'modelVersion') || ~strcmp(P.modelVersion, version) || ~isfield(P, 'calibration')
        error('loadCompModel: %s does not hold the ''%s'' version (re-run Step 2 / Step 3).', f, version);
    end
    iPool = find(strcmp(ecModelComp.rxns, 'prot_pool_exchange'), 1);
    fprintf('Model ''%s'' (%s), strategy ''%s'', P_tot = %g mg gDW^-1\n', ...
        tag, f, P.strategy, abs(ecModelComp.lb(iPool)));
    fprintf('  %-5s %10s %14s %18s   %s\n', 'pool', 'phi', 'bound B_p', 'mass allowed B/phi', 'compartments');
    for p = 1:numel(P.names)
        pn = P.names{p};
        B  = Inf;
        if isfield(P, 'poolBound') && isfield(P.poolBound, pn), B = P.poolBound.(pn); end
        fprintf('  %-5s %10.6f %14.4g %18.4g   %s\n', pn, P.phi.(pn), B, B / P.phi.(pn), ...
            strjoin(P.members{p}(:)', ', '));
    end
    r = P.calibration;
    if isfield(r, 'onsetBounded') && isfinite(r.muMaxBounded)
        fprintf(['  overflow onset %.4f h^-1 (ecYeastGEM %.4f), mu_max %.4f ' ...
                 '(ecYeastGEM %.4f)\n'], r.onsetBounded, r.onsetGecko, r.muMaxBounded, r.muMaxGecko);
    end
    if isfield(r, 'ethanolTop') && isfield(r, 'class')
        fprintf('  ethanol at mu_max %.3g mmol gDW^-1 h^-1, class ''%s''\n', r.ethanolTop, r.class);
    end
end
