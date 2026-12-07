function model = setPhiCoefficients(model, phi, poolBound)
% setPhiCoefficients  Write phi into S (manuscript Eq. 4, phi as coefficient).
%
%   model = setPhiCoefficients(model, phi)
%   model = setPhiCoefficients(model, phi, poolBound)
%
% For every pool p in model.phiPools.names:
%
%   w_p = phi_p / sum(phi)                              (normalization)
%   S(prot_pool, synth_comp_prot_pool_p) = -w_p         (E_tot = sum_p w_p E_p)
%   synth bounds = [0, B_p / w_p]                       (pool bound: E_tot_p <= B_p)
%
% E_p (= flux of synth_comp_prot_pool_p) is the enzyme mass of pool p
% [mg gDW^-1] and E_tot_p = w_p E_p its pool, i.e. its part of the budget
% E_tot = sum_p E_tot_p <= P_tot. The bound B_p [mg gDW^-1] is a fixed size
% of that pool; the enzyme mass it allows is B_p / w_p. When phi changes
% (call this function again), B_p stays fixed.
%
% Usage reactions are GECKO's (Eq. 3): S(prot_<X>_c, usage) = -1 and the
% GECKO bounds. They are (re)set to exactly that here, so the function is
% idempotent and phi appears nowhere else.
%
% Inputs
%   model        model built by Step 2 (model.phiPools, formulation 'weightedUsage')
%   phi          struct with one value per pool, all in (0, 1]. Normalized to
%                sum 1 here; with phi from completePhiCoefficients (sum = 1)
%                the normalization leaves the values unchanged.
%   poolBound    bound B_p on the pool E_tot_p [mg gDW^-1]:
%                  omitted / []  keep the bounds stored in the model, per pool
%                                name (Inf for a pool without a stored bound)
%                  scalar        same bound for every pool (Inf = no bound)
%                  struct        one value per pool name; pools not listed get Inf
%                Bounds must be > 0 (Inf allowed). Step 3 (build/step3_calibrate_pool_bounds.m) sets them
%                (calibration or measurements).
%
% Stored: phiPools.phiInput (phi as given), phiPools.phi (w, written into S),
%         phiPools.poolBound (B per pool).
%
% Every LP built from the returned model is linear: w and B are numbers.

    if ~isfield(model, 'phiPools')
        error('setPhiCoefficients: model has no phiPools (run Step 2).');
    end
    P = model.phiPools;
    if ~isfield(P, 'formulation') || ~strcmp(P.formulation, 'weightedUsage')
        error(['setPhiCoefficients: model was built with a different formulation ' ...
               '(phiPools.formulation missing or not ''weightedUsage''). Re-run Step 2.']);
    end
    names = P.names(:);
    nPool = numel(names);

    % --- phi -------------------------------------------------------------
    missing = setdiff(names, fieldnames(phi));
    if ~isempty(missing)
        error('setPhiCoefficients: no phi for pool(s): %s.', strjoin(missing', ', '));
    end
    extra = setdiff(fieldnames(phi), names);
    if ~isempty(extra)
        warning('setPhiCoefficients: ignoring phi for unknown pool(s): %s.', ...
            strjoin(extra', ', '));
    end
    raw = cellfun(@(n) phi.(n), names);
    if any(~isfinite(raw) | raw <= 0 | raw > 1)
        error('setPhiCoefficients: every phi must be in (0, 1].');
    end
    vals = raw / sum(raw);                       % normalization: sum(w) = 1
    if abs(sum(raw) - 1) > 1e-6
        fprintf('setPhiCoefficients: phi sum to %.6f; normalized to 1.\n', sum(raw));
    end

    % --- pool bounds ---------------------------------------------------------
    if nargin < 3 || isempty(poolBound)
        B = inf(nPool, 1);                       % per pool name; pools without one: Inf
        if isfield(P, 'poolBound') && isstruct(P.poolBound)
            for p = 1:nPool
                if isfield(P.poolBound, names{p}), B(p) = P.poolBound.(names{p}); end
            end
        end
    elseif isnumeric(poolBound) && isscalar(poolBound)
        B = repmat(double(poolBound), nPool, 1);
    elseif isstruct(poolBound)
        extraB = setdiff(fieldnames(poolBound), names);
        if ~isempty(extraB)
            warning('setPhiCoefficients: ignoring bound for unknown pool(s): %s.', ...
                strjoin(extraB', ', '));
        end
        B = inf(nPool, 1);
        for p = 1:nPool
            if isfield(poolBound, names{p}), B(p) = poolBound.(names{p}); end
        end
    else
        error('setPhiCoefficients: poolBound must be [], a scalar or a struct.');
    end
    if any(isnan(B) | B <= 0)
        error('setPhiCoefficients: every pool bound must be > 0 (Inf = no bound).');
    end

    % --- indices ---------------------------------------------------------
    pool_row = find(strcmp(model.mets, 'prot_pool'), 1);

    [tf, synthIdx] = ismember(P.synthRxns, model.rxns);
    if ~all(tf), error('setPhiCoefficients: synthesis reaction(s) missing.'); end
    [tf, uIdx] = ismember(P.usageRxns, model.rxns);
    if ~all(tf), error('setPhiCoefficients: %d usage reaction(s) missing.', nnz(~tf)); end
    [tf, protRow] = ismember(P.usageProtMets, model.mets);
    if ~all(tf), error('setPhiCoefficients: enzyme pseudometabolite(s) missing.'); end

    % --- write -----------------------------------------------------------
    for p = 1:nPool
        model.S(pool_row, synthIdx(p)) = -vals(p);
        model.lb(synthIdx(p)) = 0;
        model.ub(synthIdx(p)) = B(p) / vals(p);   % E_tot_p = w_p E_p <= B_p; Inf stays Inf
    end

    % Usage reactions: GECKO coefficient and bounds (no phi)
    model.S(sub2ind(size(model.S), protRow(:), uIdx(:))) = -1;
    model.lb(uIdx) = P.usageLbAmount(:);
    model.ub(uIdx) = P.usageUbAmount(:);

    % --- store -----------------------------------------------------------
    phiStore = struct(); phiIn = struct(); bStore = struct();
    for p = 1:nPool
        phiStore.(names{p}) = vals(p);
        phiIn.(names{p})    = raw(p);
        bStore.(names{p})   = B(p);
    end
    model.phiPools.phi       = phiStore;
    model.phiPools.phiInput  = phiIn;
    model.phiPools.poolBound = bStore;
    if isfield(model.phiPools, 'poolDensity')        % field of the superseded density cap
        model.phiPools = rmfield(model.phiPools, 'poolDensity');
    end
end
