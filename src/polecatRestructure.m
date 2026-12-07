function ecModelComp = polecatRestructure(ecModel, cfg)
% polecatRestructure  POLECAT step 1: restructure a GECKO 3 ecModel into
% compartment enzyme pools, as a blank slate (every pool weighted 1, no bounds).
%
%   ecModelComp = polecatRestructure(ecModel)        yeast settings (as the paper)
%   ecModelComp = polecatRestructure(ecModel, cfg)
%
% Each enzyme now draws from the pool of the compartment where it acts. In the
% blank slate every pool enters the protein budget with weight 1 and has no
% bound, so E_tot = sum_p E_p, as in GECKO: the model makes the same predictions
% as the ecModel. The next steps change that:
%   polecatSetVolumeFractions  weights phi_p (compartment volume fractions)
%                              -> 'uncalibrated' model
%   polecatCalibrate           pool bounds B_p -> 'calibrated' model
%
% ecModel  full GECKO 3 ecModel in RAVEN format (fields comps, compNames,
%          metComps, grRules), with prot_pool, prot_pool_exchange and one
%          usage_prot_<X> reaction per enzyme. ecModel "light" versions have no
%          usage reactions and cannot be restructured.
%
% cfg (every field optional; defaults = the ecaYeast-GEM settings of the paper,
% build/step2_build_ecayeastgem.m):
%   cytosolComp         compartment whose reactions keep the original enzyme
%                       pseudometabolites (no copy is made)              ['c']
%   membraneComp        compartment the reactions in membraneRxnIds are
%                       assigned to, whatever their metabolites          ['mm']
%   membraneRxnIds      reaction IDs (prefix match, so arm and isozyme copies
%                       r_0226_EXP_1 ... are included); {} = none
%                       [yeast respiratory chain, see below]
%   unmeasuredStrategy  how pools are formed (and later how their phi is set):
%                       'group'           compartments merged into pools as in
%                                         cfg.groups                       [default]
%                       'base', 'sample'  one pool per compartment
%   groups              struct, compartment -> pool it is merged into. Also used
%                       later to say which compartments a measured phi covers.
%   verbose             print a line for every reaction that spans
%                       compartments                                     [true]
%
% Formulation (manuscript Eqs. 1-6; the weights are stoichiometric coefficients,
% so every problem stays a linear program):
%   usage_prot_<X>_<c>:        comp_prot_pool_<p>  ->  prot_<X>_<c>   (GECKO bounds)
%   synth_comp_prot_pool_<p>:  w_p prot_pool       ->  comp_prot_pool_<p>   [0, Inf]
%   prot_pool_exchange:        -> prot_pool, |flux| = E_tot <= P_tot
% with w_p = 1 here and w_p = phi_p after polecatSetVolumeFractions.
%
% The code is that of Step 2 sections 1-6 (build/step2_build_ecayeastgem.m), with
% the yeast-specific values moved into cfg and the phi values moved to
% polecatSetVolumeFractions. One change: the cytosol is recognised by its
% compartment ID (cfg.cytosolComp) instead of the compartment name 'cytoplasm';
% for yeast-GEM both select compartment 'c'.
%
% Requires: RAVEN (addMets, addRxns, removeReactions), addColumn

    if nargin < 2 || isempty(cfg), cfg = struct(); end
    cfg = fillDefaults(cfg);

    %% 1. Compartment-specific enzyme pseudometabolites
    % Each metabolic reaction outside the cytosol gets its own copy of every
    % enzyme pseudometabolite it consumes, prot_<id>_<comp>, in the majority
    % compartment of its metabolites, plus a matching usage reaction.
    % Reactions in cfg.membraneRxnIds are assigned to cfg.membraneComp.
    disp('POLECAT: compartmentalization of enzymes...');
    ecModelComp = ecModel;

    if ~any(strcmp(ecModelComp.rxns, 'prot_pool_exchange')) || ~any(strcmp(ecModelComp.mets, 'prot_pool'))
        error('polecatRestructure: no prot_pool / prot_pool_exchange: not a GECKO 3 ecModel.');
    end
    if ~any(startsWith(ecModelComp.rxns, 'usage_prot_'))
        error(['polecatRestructure: no usage_prot_ reactions. A full GECKO 3 ecModel is ' ...
               'needed (not an ecModel light).']);
    end

    is_memb = false(numel(ecModelComp.rxns), 1);
    if ~isempty(cfg.membraneRxnIds)
        if ~any(strcmp(ecModelComp.comps, cfg.membraneComp))
            error('polecatRestructure: compartment ''%s'' (cfg.membraneComp) not found in model.comps.', ...
                cfg.membraneComp);
        end
        for e = 1:numel(cfg.membraneRxnIds)
            is_memb = is_memb | ~cellfun(@isempty, ...
                regexp(ecModelComp.rxns, ['^' cfg.membraneRxnIds{e} '($|_)'], 'once'));
        end
    end

    metabolic_rxns = find(~startsWith(ecModelComp.rxns, 'prot_') & ...
                          ~startsWith(ecModelComp.rxns, 'usage_'));
    is_prot = startsWith(ecModelComp.mets, 'prot_');
    n_memb_assigned = 0;

    for i = 1:numel(metabolic_rxns)
        r_idx = metabolic_rxns(i);
        inv_mets_idx = find(ecModelComp.S(:, r_idx));
        bio_idx  = inv_mets_idx(~is_prot(inv_mets_idx));
        prot_idx = inv_mets_idx(is_prot(inv_mets_idx) & ...
                                ~strcmp(ecModelComp.mets(inv_mets_idx), 'prot_pool'));
        if isempty(prot_idx) || isempty(bio_idx), continue; end

        if is_memb(r_idx)
            comp_abbr = cfg.membraneComp;
            n_memb_assigned = n_memb_assigned + 1;
        else
            unique_comps = unique(ecModelComp.metComps(bio_idx));
            if numel(unique_comps) > 1 && cfg.verbose
                fprintf('Warning: Reaction %s spans compartments (%s). Assigning to majority.\n', ...
                    ecModelComp.rxns{r_idx}, strjoin(ecModelComp.compNames(unique_comps), ', '));
            end
            c_idx = mode(ecModelComp.metComps(bio_idx));
            if strcmp(ecModelComp.comps{c_idx}, cfg.cytosolComp), continue; end
            comp_abbr = ecModelComp.comps{c_idx};
        end

        for p = 1:numel(prot_idx)
            orig_prot_idx = prot_idx(p);
            orig_prot_id  = ecModelComp.mets{orig_prot_idx};
            new_prot_id   = sprintf('%s_%s', orig_prot_id, comp_abbr);

            if ~ismember(new_prot_id, ecModelComp.mets)
                metsToAdd = struct();
                metsToAdd.mets = {new_prot_id}; metsToAdd.metNames = {orig_prot_id};
                metsToAdd.compartments = {comp_abbr};
                metsToAdd.metNotes = {'Protein-usage pseudometabolite'};
                ecModelComp = addMets(ecModelComp, metsToAdd, false);

                orig_draw_rxn = strrep(orig_prot_id, 'prot_', 'usage_prot_');
                new_draw_rxn  = strrep(new_prot_id,  'prot_', 'usage_prot_');
                orig_draw_idx = find(strcmp(ecModelComp.rxns, orig_draw_rxn));

                if ~isempty(orig_draw_idx)
                    rxnsToAdd = struct();
                    rxnsToAdd.rxns      = {new_draw_rxn};
                    rxnsToAdd.equations = {sprintf('%s <=> prot_pool', new_prot_id)};
                    rxnsToAdd.rxnNames  = {new_draw_rxn};
                    rxnsToAdd.lb        = ecModelComp.lb(orig_draw_idx);
                    rxnsToAdd.ub        = ecModelComp.ub(orig_draw_idx);
                    rxnsToAdd.grRules   = ecModelComp.grRules(orig_draw_idx);
                    ecModelComp = addRxns(ecModelComp, rxnsToAdd);
                end
            end

            new_met_idx = find(strcmp(ecModelComp.mets, new_prot_id));
            coeff = ecModelComp.S(orig_prot_idx, r_idx);
            ecModelComp.S(orig_prot_idx, r_idx) = 0;
            ecModelComp.S(new_met_idx,   r_idx) = coeff;
        end
    end
    if ~isempty(cfg.membraneRxnIds)
        fprintf('Reactions assigned to %s: %d\n', cfg.membraneComp, n_memb_assigned);
    end

    % Orphan cleanup
    metabolic_rxns = ~startsWith(ecModelComp.rxns, 'prot_') & ~startsWith(ecModelComp.rxns, 'usage_');
    is_prot = startsWith(ecModelComp.mets, 'prot_') & ~strcmp(ecModelComp.mets, 'prot_pool');
    usage_in_metabolism = sum(ecModelComp.S(:, metabolic_rxns) ~= 0, 2);
    orphan_idx   = find(is_prot & (usage_in_metabolism == 0));
    orphan_prots = ecModelComp.mets(orphan_idx);
    if ~isempty(orphan_prots)
        orphan_rxns = strrep(orphan_prots, 'prot_', 'usage_prot_');
        fprintf('Removing %d orphaned enzyme pseudometabolites and their usage reactions.\n', ...
            numel(orphan_rxns));
        ecModelComp = removeReactions(ecModelComp, orphan_rxns, true);
    end

    %% 2. Compartment of every usage reaction
    % Read from the compartment of the enzyme pseudometabolite each usage
    % reaction supplies (model.metComps), not parsed from reaction names.
    prot_pool_row = find(strcmp(ecModelComp.mets, 'prot_pool'), 1);
    pool_exch_col = find(strcmp(ecModelComp.rxns, 'prot_pool_exchange'), 1);
    Ptot = abs(ecModelComp.lb(pool_exch_col));
    if ~(Ptot > 0 && isfinite(Ptot))
        error('polecatRestructure: invalid Ptot = %.6g on prot_pool_exchange.', Ptot);
    end

    usage_idx = find(startsWith(ecModelComp.rxns, 'usage_prot_'));
    nUsage    = numel(usage_idx);
    is_prot   = startsWith(ecModelComp.mets, 'prot_') & ~strcmp(ecModelComp.mets, 'prot_pool');

    usage_prot_row = zeros(nUsage, 1);
    usage_comp     = cell(nUsage, 1);
    for i = 1:nUsage
        r = find(ecModelComp.S(:, usage_idx(i)) < 0 & is_prot);
        if numel(r) ~= 1
            error('Usage reaction %s supplies %d enzyme pseudometabolites (expected 1).', ...
                ecModelComp.rxns{usage_idx(i)}, numel(r));
        end
        usage_prot_row(i) = r;
        usage_comp{i}     = ecModelComp.comps{ecModelComp.metComps(r)};
    end
    used_comps = unique(usage_comp);
    fprintf('%d usage reactions in %d compartments: %s\n', nUsage, ...
        numel(used_comps), strjoin(used_comps', ', '));

    %% 3. Pools: compartment -> pool map
    switch lower(cfg.unmeasuredStrategy)
        case 'group'
            poolOf = used_comps;
            for k = 1:numel(used_comps)
                if isfield(cfg.groups, used_comps{k})
                    poolOf{k} = cfg.groups.(used_comps{k});
                end
            end
        case {'base', 'sample'}
            poolOf = used_comps;                 % one pool per compartment
        otherwise
            error('Unknown cfg.unmeasuredStrategy "%s".', cfg.unmeasuredStrategy);
    end
    pool_names = unique(poolOf);
    nPool      = numel(pool_names);
    [~, usage_compIdx] = ismember(usage_comp, used_comps);
    [~, usage_pool]    = ismember(poolOf(usage_compIdx), pool_names);

    pool_members = cell(nPool, 1);
    for p = 1:nPool
        pool_members{p} = used_comps(strcmp(poolOf, pool_names{p}));
    end

    fprintf('\nPools (%s):\n', cfg.unmeasuredStrategy);
    for p = 1:nPool
        fprintf('  %-4s <- %-28s %4d usage reactions\n', pool_names{p}, ...
            strjoin(pool_members{p}', ', '), nnz(usage_pool == p));
    end

    %% 4. Pool metabolites and synthesis reactions
    % synth_comp_prot_pool_<p>: w_p prot_pool -> comp_prot_pool_<p>, w_p = 1 (blank
    % slate); polecatSetVolumeFractions writes w_p = phi_p
    pool_met_row = zeros(nPool, 1);
    synth_ids    = cell(nPool, 1);
    for p = 1:nPool
        met_id = sprintf('comp_prot_pool_%s', pool_names{p});
        if ~ismember(met_id, ecModelComp.mets)
            metsToAdd = struct();
            metsToAdd.mets = {met_id}; metsToAdd.metNames = {met_id};
            metsToAdd.compartments = {pool_names{p}};
            metsToAdd.metNotes = {sprintf('Enzyme pool of compartment(s) %s (enzyme usage, mg gDW^-1)', ...
                strjoin(pool_members{p}', ', '))};
            ecModelComp = addMets(ecModelComp, metsToAdd, false);
        end
        pool_met_row(p) = find(strcmp(ecModelComp.mets, met_id), 1);

        synth_ids{p} = sprintf('synth_comp_prot_pool_%s', pool_names{p});
        if ismember(synth_ids{p}, ecModelComp.rxns)
            error('%s already exists: the input is already a POLECAT model.', synth_ids{p});
        end
        ecModelComp = addColumn(ecModelComp, synth_ids{p}, ...
            [prot_pool_row; pool_met_row(p)], [-1; 1], 0, Inf, ...
            'Compartment protein allocation', ...
            sprintf('phi_%s * prot_pool -> %s; flux = enzyme usage of the pool', pool_names{p}, met_id));
    end

    %% 5. Rewire usage reactions to their pool
    % S(prot_X) and the bounds stay exactly GECKO's (Eq. 3); the usage no longer
    % touches prot_pool. The weights enter only through the synthesis reactions (Eq. 4).
    usage_lbAmount = ecModelComp.lb(usage_idx);
    usage_ubAmount = ecModelComp.ub(usage_idx);
    for i = 1:nUsage
        u = usage_idx(i);
        ecModelComp.S(prot_pool_row, u)                = 0;
        ecModelComp.S(pool_met_row(usage_pool(i)), u)  = 1;
    end

    touch = find(ecModelComp.S(prot_pool_row, :));
    expected = sort([find(ismember(ecModelComp.rxns, synth_ids)); pool_exch_col]);
    if ~isequal(sort(touch(:)), expected)
        extra = setdiff(touch(:), expected);
        error('prot_pool is still used by %d other reaction(s), e.g. %s.', ...
            numel(extra), ecModelComp.rxns{extra(1)});
    end

    %% 6. Store the pool structure (blank slate: weight 1, no bound per pool)
    ecModelComp.phiPools = struct();
    ecModelComp.phiPools.names          = pool_names;
    ecModelComp.phiPools.members        = pool_members;
    ecModelComp.phiPools.synthRxns      = synth_ids;
    ecModelComp.phiPools.poolMets       = ecModelComp.mets(pool_met_row);
    ecModelComp.phiPools.usageRxns      = ecModelComp.rxns(usage_idx);
    ecModelComp.phiPools.usageProtMets  = ecModelComp.mets(usage_prot_row);
    ecModelComp.phiPools.usageComp      = usage_comp;
    ecModelComp.phiPools.usagePool      = usage_pool(:);
    ecModelComp.phiPools.usageLbAmount  = usage_lbAmount;
    ecModelComp.phiPools.usageUbAmount  = usage_ubAmount;
    ecModelComp.phiPools.strategy       = cfg.unmeasuredStrategy;
    ecModelComp.phiPools.formulation    = 'weightedUsage';
    ecModelComp.phiPools.groups         = cfg.groups;
    ecModelComp.phiPools.usedComps      = used_comps;
    ecModelComp.phiPools.poolOfComp     = poolOf;
    ones_ = struct();  infs_ = struct();
    for p = 1:nPool
        ones_.(pool_names{p}) = 1;
        infs_.(pool_names{p}) = Inf;
    end
    ecModelComp.phiPools.phi       = ones_;      % weights as written into S
    ecModelComp.phiPools.poolBound = infs_;

    %% Reaction-level field sizes
    nRxns = numel(ecModelComp.rxns);
    if isfield(ecModelComp, 'rxnMiriams')
        n = numel(ecModelComp.rxnMiriams);
        if     n < nRxns, ecModelComp.rxnMiriams(n+1:nRxns, 1) = {[]};
        elseif n > nRxns, ecModelComp.rxnMiriams = ecModelComp.rxnMiriams(1:nRxns); end
    else, ecModelComp.rxnMiriams = cell(nRxns, 1);
    end
    numFields = {'rxnDeltaG', 'rxnConfidenceScores'};
    for f = 1:numel(numFields)
        fn = numFields{f};
        if isfield(ecModelComp, fn)
            n = numel(ecModelComp.(fn));
            if     n < nRxns, ecModelComp.(fn)(n+1:nRxns, 1) = NaN;
            elseif n > nRxns, ecModelComp.(fn) = ecModelComp.(fn)(1:nRxns); end
        else, ecModelComp.(fn) = NaN(nRxns, 1);
        end
    end

    %% 7. Version record
    ecModelComp.phiPools.modelVersion = 'blank';
    fprintf('\nPOLECAT: blank slate ready (%d pools, weight 1, no bounds).\n', nPool);
end

function cfg = fillDefaults(cfg)
% ecaYeast-GEM settings of the paper (build/step2_build_ecayeastgem.m)
    d.cytosolComp        = 'c';
    d.unmeasuredStrategy = 'group';
    d.groups = struct('mm','m', 'vm','v', 'erm','er', ...
                      'g','c', 'gm','c', 'p','c', 'ce','c', 'e','c');
    d.membraneComp   = 'mm';
    d.membraneRxnIds = {'r_0226', ...              % Complex V (ATP synthase)
                        'r_0439', ...              % Complex III (bc1)
                        'r_0438', ...              % Complex IV (COX)
                        'r_1021', ...              % Complex II (SDH)
                        'r_0770', ...              % alternative NADH dehydrogenase
                        'r_0773'};                 % NADH:ubiquinone oxidoreductase
    d.verbose = true;
    f = fieldnames(d);
    for k = 1:numel(f)
        if ~isfield(cfg, f{k}), cfg.(f{k}) = d.(f{k}); end
    end
end
