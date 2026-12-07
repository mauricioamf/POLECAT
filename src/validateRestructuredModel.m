function validateRestructuredModel(model, tol)
% validateRestructuredModel  Check that a model has the Step 2 structure of
% the manuscript formulation (Eq. 4: E_tot = sum_c phi_c E_c, E_c = GECKO
% usage; phi as a stoichiometric coefficient). Errors on the first violation.
%
%   validateRestructuredModel(model)
%   validateRestructuredModel(model, tol)     % default tol = 1e-9
%
% Checks
%   1. model.phiPools exists with all fields written by Step 2, and
%      phiPools.formulation = 'weightedUsage'.
%   2. No reactions of the previous structure (phi_<c>, phi_slack_<c>,
%      phi_total, comp_prot_pool_<c>_exchange, per-enzyme prot_<X>_pool).
%   3. phi: one value per pool, all in (0, 1], sum = 1.
%   4. prot_pool is used only by the synthesis reactions and
%      prot_pool_exchange, with S(prot_pool, synth_p) = -phi_p.
%   5. Each synthesis reaction produces exactly its own pool (+1), bounds
%      [0, B_p / phi_p] with B_p = phiPools.poolBound (Inf if not set).
%   6. Each usage reaction: draws +1 from exactly one pool (its own), supplies
%      its enzyme with S = -1 (GECKO, Eq. 3), does not touch prot_pool, and
%      has exactly the stored GECKO bounds.

    if nargin < 2 || isempty(tol), tol = 1e-9; end

    % 1. structure ---------------------------------------------------------
    need = {'names','members','synthRxns','poolMets','usageRxns','usageProtMets', ...
            'usageComp','usagePool','usageLbAmount','usageUbAmount','phi'};
    if ~isfield(model, 'phiPools')
        error(['validateRestructuredModel: no model.phiPools. This is not the ' ...
               'phi-as-coefficient Step 2 model (re-run Step 2).']);
    end
    P = model.phiPools;
    miss = need(~isfield(P, need));
    if ~isempty(miss)
        error('validateRestructuredModel: phiPools is missing field(s): %s.', strjoin(miss, ', '));
    end
    if ~isfield(P, 'formulation') || ~strcmp(P.formulation, 'weightedUsage')
        error(['validateRestructuredModel: phiPools.formulation is not ''weightedUsage'' ' ...
               '(model built with an earlier Step 2). Re-run Step 2.']);
    end

    % 2. legacy reactions --------------------------------------------------
    legacy = startsWith(model.rxns, {'phi_'}) | ...
             (startsWith(model.rxns, 'comp_prot_pool_') & endsWith(model.rxns, '_exchange')) | ...
             ~cellfun(@isempty, regexp(model.rxns, '^prot_.+_pool$', 'once'));
    if any(legacy)
        error('validateRestructuredModel: %d reaction(s) from the previous structure, e.g. %s.', ...
            nnz(legacy), model.rxns{find(legacy, 1)});
    end

    % 3. phi -----------------------------------------------------------------
    names = P.names(:);
    nPool = numel(names);
    if ~all(isfield(P.phi, names))
        error('validateRestructuredModel: phi missing for some pools.');
    end
    phiV = cellfun(@(n) P.phi.(n), names);
    if any(~(phiV > 0) | phiV > 1), error('validateRestructuredModel: phi must be in (0, 1].'); end
    if abs(sum(phiV) - 1) > 1e-6
        error('validateRestructuredModel: phi sums to %.8f, not 1.', sum(phiV));
    end

    % indices
    pool_row = find(strcmp(model.mets, 'prot_pool'), 1);
    exch_col = find(strcmp(model.rxns, 'prot_pool_exchange'), 1);
    if isempty(pool_row) || isempty(exch_col)
        error('validateRestructuredModel: prot_pool / prot_pool_exchange missing.');
    end
    [tf, synthIdx] = ismember(P.synthRxns, model.rxns);
    if ~all(tf), error('validateRestructuredModel: synthesis reaction(s) missing.'); end
    [tf, poolRow] = ismember(P.poolMets, model.mets);
    if ~all(tf), error('validateRestructuredModel: pool metabolite(s) missing.'); end
    [tf, uIdx] = ismember(P.usageRxns, model.rxns);
    if ~all(tf), error('validateRestructuredModel: %d usage reaction(s) missing.', nnz(~tf)); end
    [tf, protRow] = ismember(P.usageProtMets, model.mets);
    if ~all(tf), error('validateRestructuredModel: enzyme pseudometabolite(s) missing.'); end

    allUsage = find(startsWith(model.rxns, 'usage_prot_'));
    if numel(allUsage) ~= numel(uIdx) || ~isempty(setdiff(allUsage, uIdx))
        error('validateRestructuredModel: %d usage_prot_* reaction(s) not registered in phiPools.', ...
            numel(setdiff(allUsage, uIdx)));
    end

    % 4. prot_pool ------------------------------------------------------------
    touch = find(model.S(pool_row, :));
    if ~isequal(sort(touch(:)), sort([synthIdx(:); exch_col]))
        extra = setdiff(touch(:), [synthIdx(:); exch_col]);
        error('validateRestructuredModel: prot_pool used by %d other reaction(s), e.g. %s.', ...
            numel(extra), model.rxns{extra(1)});
    end
    if any(abs(full(model.S(pool_row, synthIdx))' + phiV) > tol)
        error('validateRestructuredModel: S(prot_pool, synth) does not equal -phi.');
    end

    % 5. synthesis reactions ---------------------------------------------------
    Bv = inf(nPool, 1);                          % pool bounds per pool name
    if isfield(P, 'poolBound') && isstruct(P.poolBound)
        for p = 1:nPool
            if isfield(P.poolBound, names{p}), Bv(p) = P.poolBound.(names{p}); end
        end
    end
    for p = 1:nPool
        col = model.S(:, synthIdx(p));
        nz  = find(col);
        if ~isequal(sort(nz), sort([pool_row; poolRow(p)])) || abs(col(poolRow(p)) - 1) > tol
            error('validateRestructuredModel: %s must have only -phi on prot_pool and +1 on its pool.', ...
                P.synthRxns{p});
        end
        ubWant = Bv(p) / phiV(p);
        ubOk = (isinf(ubWant) && isinf(model.ub(synthIdx(p)))) || ...
               (~isinf(ubWant) && abs(model.ub(synthIdx(p)) - ubWant) <= tol * max(1, ubWant));
        if model.lb(synthIdx(p)) ~= 0 || ~ubOk
            error('validateRestructuredModel: %s bounds must be [0, %g] (pool bound / phi).', ...
                P.synthRxns{p}, ubWant);
        end
    end

    % 6. usage reactions -------------------------------------------------------
    Su = model.S(:, uIdx);
    if any(full(Su(pool_row, :)))
        error('validateRestructuredModel: usage reactions still touch prot_pool (double counting).');
    end
    Spool = Su(poolRow, :);                         % nPool x nUsage
    if any(sum(Spool ~= 0, 1) ~= 1)
        error('validateRestructuredModel: every usage reaction must draw from exactly one pool.');
    end
    [rowHit, colHit] = find(Spool);                 % one entry per column, column order
    if ~isequal(colHit(:), (1:numel(uIdx))') || ~isequal(rowHit(:), P.usagePool(:)) || ...
            any(abs(full(Spool(Spool ~= 0)) - 1) > tol)
        error('validateRestructuredModel: usage reactions are not wired to their stored pool with +1.');
    end
    sProt = full(model.S(sub2ind(size(model.S), protRow(:), uIdx(:))));
    if any(abs(sProt + 1) > tol)
        error('validateRestructuredModel: S(prot_X, usage) is not -1 (GECKO, Eq. 3).');
    end
    if ~isequal(model.lb(uIdx), P.usageLbAmount(:)) || ~isequal(model.ub(uIdx), P.usageUbAmount(:))
        error('validateRestructuredModel: usage bounds differ from the stored GECKO bounds.');
    end

    fprintf(['Step 2 model validation passed (E_tot = sum phi_c E_c): %d usage reactions ' ...
             'in %d pools (%s), sum(phi) = %.6f, Ptot = %.4g, bounded pools: %d\n'], ...
             numel(uIdx), nPool, strjoin(names', ', '), sum(phiV), ...
             abs(model.lb(exch_col)), nnz(isfinite(Bv)));
end
