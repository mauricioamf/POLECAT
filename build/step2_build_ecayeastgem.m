%% step2_build_ecayeastgem.m
% Step 2: build ecaYeast-GEM, the compartmentalized model, from ecYeast-GEM:
% enzyme usage per compartment, compartment pools with fixed phi (Eqs. 1-6),
% no pool bounds ('uncalibrated' version). Run once per kcat variant.
%
% Inputs:   models/ecYeastGEM_<kcats>.mat (variable ecModel; kcats = 'relaxed' or 'unrelaxed')
% Outputs:  models/ecYeastGEMComp_<kcats>_uncalibrated.mat, and its YAML and Excel
%           exports models/ecYeastGEMComp_<kcats>_uncalibrated.{yml,xlsx}
% Paper:    Methods (POLECAT formulation); every Sim loads the model through loadCompModel
% Requires: setup.m (solver), config, RAVEN, GECKO 3 (saveEcModel), YeastGEMAdapter,
%           addColumn, completePhiCoefficients, setPhiCoefficients,
%           validateRestructuredModel
%
% Each variant is built by the same code path; only the source model and the
% output file names depend on kcats. Every iteration starts from a cleared
% workspace, as a separate run of the script would.

clc;clear
addpath(fileparts(fileparts(mfilename('fullpath'))));   % repository root (config.m)
repo = config();

kcatVariants = {'unrelaxed', 'relaxed'};   % kcat sets to build (see README.md)

for iVariant = 1:numel(kcatVariants)
    clearvars -except repo kcatVariants iVariant
    kcats = kcatVariants{iVariant};
    fprintf('\n===== Step 2: ecaYeast-GEM from ecYeastGEM_%s =====\n', kcats);

    tic

    %% Load metabolic model and other data
    if ~any(strcmp(kcats, {'relaxed', 'unrelaxed'}))
        error('Step 2: unknown kcat variant ''%s''.', kcats);
    end
    src = load(fullfile(repo.models, ['ecYeastGEM_' kcats '.mat']), 'ecModel');
    ecModel = src.ecModel;

    adapterLocation = fullfile(repo.src, 'YeastGEMAdapter.m');

    ModelAdapter = ModelAdapterManager.setDefault(adapterLocation);
    params = ModelAdapter.getParameters();

    %% Formulation (manuscript Eqs. 1-6)
    %
    %   S v = 0                                                    (1)
    %   v_lb <= v <= v_ub                                          (2)
    %   -MW_j / kcat_ij * v_i - E_cj = 0      (GECKO 3, unchanged) (3)
    %   E_tot = sum_c phi_c * E_c,  E_c = sum_j E_cj,  E_tot <= P_tot   (4)
    %   sum_c phi_c = 1                                            (5)
    %   0 <= phi_c <= 1   (phi fixed numbers, > 0)                 (6)
    %
    %   E_cj   usage of enzyme j in compartment c [mg gDW^-1] (GECKO usage)
    %   phi_c  volume fraction of compartment c
    %
    % phi_c enters S as a STOICHIOMETRIC COEFFICIENT (never a variable), so every
    % LP is linear. Each mg of enzyme in compartment c costs phi_c mg of the
    % protein budget.
    %
    % Stoichiometric implementation (one pool per compartment, or per group of
    % compartments, see cfg.unmeasuredStrategy):
    %
    %   usage_prot_<X>_<c>:        comp_prot_pool_<p>  ->  prot_<X>_<c>
    %       GECKO usage reaction (S = -1 on prot_<X>_<c>, GECKO bounds), now
    %       drawn from the compartment pool instead of prot_pool; |flux| = E_cj
    %   synth_comp_prot_pool_<p>:  phi_p prot_pool  ->  comp_prot_pool_<p>
    %       flux s_p = E_p = sum of usage in pool p, bounds [0, Inf] here;
    %       Step 3 (build/step3_calibrate_pool_bounds.m) sets ub = B_p / phi_p
    %   prot_pool_exchange:        -> prot_pool, |flux| = E_tot <= P_tot
    %
    %   Balance on prot_<X>_<c>       : |u| = sum_r n MW / kcat v_r     (Eq. 3)
    %   Balance on comp_prot_pool_<p> : s_p = E_p
    %   Balance on prot_pool          : sum_p phi_p s_p = E_tot          (Eq. 4)
    %   Pool of p                     : E_tot,p = phi_p E_p <= B_p      (Step 3)
    %
    % phi appears only in the synthesis reactions and is written by
    % setPhiCoefficients. To change phi in a simulation, call it again.
    %
    % Read-outs (compartmentProtein):
    %   enzyme usage per compartment  E_c = sum |v(usage)| in c      [mg gDW^-1]
    %   total enzyme mass             sum_c E_c   (can exceed P_tot)
    %   weighted budget               E_tot = sum_p phi_p E_p = |v(prot_pool_exchange)|
    %
    % Model versions; one file each, models/ecYeastGEMComp_<kcats>_<version>.mat,
    % loaded by the simulations with loadCompModel(cfg.modelVersion, [], cfg.kcats):
    %   'uncalibrated'  Eqs. 1-6 only, no pool bounds          (this script, section 7)
    %   'calibrated'    + pool bounds E_tot,p <= B_p, fitted to the overflow onset
    %                   of ecYeastGEM                           (Step 3)

    %% Configuration of the compartment allocation

    % Volume fractions (Perktold et al. 2007, FEMS Yeast Res; cell volume
    % 86 um^3, Chan and Marshall 2014, Biophys J). Whole organelles.
    cfg.phiMeasured    = struct();
    cfg.phiMeasured.er = 0.4/86;    % endoplasmic reticulum
    cfg.phiMeasured.lp = 0.4/86;    % lipid particle
    cfg.phiMeasured.m  = 1.7/86;    % mitochondrion (matrix + inner membrane)
    cfg.phiMeasured.n  = 5.3/86;    % nucleus
    cfg.phiMeasured.v  = 14.1/86;   % vacuole
    cfg.residualPool   = 'c';       % receives 1 - sum(all other phi)

    % Compartments without a measured phi:
    %   'group'  merged into the pool of a measured organelle or of the residual
    %            (cfg.groups). Invents no values.                       [default]
    %   'base'   own pool each, phi = cfg.baseValue each
    %   'sample' own pool each, phi drawn from a Dirichlet over the remaining
    %            budget (cfg.sampleAlpha, cfg.sampleSeed). For repeated draws
    %            call completePhiCoefficients + setPhiCoefficients in the
    %            simulation loop.
    cfg.unmeasuredStrategy = 'group';
    cfg.groups = struct('mm','m', 'vm','v', 'erm','er', ...     % membranes -> organelle
                        'g','c', 'gm','c', 'p','c', 'ce','c', 'e','c');   % -> residual
    cfg.baseValue   = 1e-3;
    cfg.sampleAlpha = struct();     % Dirichlet concentration per pool (default 1)
    cfg.sampleSeed  = 1;

    % Respiratory chain: enzymes of these reactions are assigned to the inner
    % mitochondrial membrane (mm) instead of the matrix annotation in yeast-GEM.
    cfg.etcRxnIds = {'r_0226', ...   % Complex V  (ATP synthase)
                     'r_0439', ...   % Complex III (bc1)
                     'r_0438', ...   % Complex IV (COX)
                     'r_1021', ...   % Complex II (SDH)
                     'r_0770', ...   % alternative NADH dehydrogenase
                     'r_0773'};      % NADH:ubiquinone oxidoreductase

    %% 1. Compartment-specific enzyme pseudometabolites
    % Each metabolic reaction outside the cytosol gets its own copy of every
    % enzyme pseudometabolite it consumes, prot_<id>_<comp>, in the majority
    % compartment of its metabolites, plus a matching usage reaction.
    %
    % ETC reactions are assigned to mm HERE, per reaction. (The previous
    % version moved whole usage reactions to mm afterwards, which also moved
    % every other reaction sharing those enzymes, e.g. cytochrome c peroxidase
    % and the inorganic diphosphatases.)
    disp('Starting compartmentalization of enzymes...');
    ecModelComp = ecModel;

    if ~any(strcmp(ecModelComp.comps, 'mm'))
        error('Compartment ''mm'' not found in model.comps.');
    end

    is_etc = false(numel(ecModelComp.rxns), 1);
    for e = 1:numel(cfg.etcRxnIds)
        is_etc = is_etc | ~cellfun(@isempty, ...
            regexp(ecModelComp.rxns, ['^' cfg.etcRxnIds{e} '($|_)'], 'once'));
    end

    metabolic_rxns = find(~startsWith(ecModelComp.rxns, 'prot_') & ...
                          ~startsWith(ecModelComp.rxns, 'usage_'));
    is_prot = startsWith(ecModelComp.mets, 'prot_');
    n_etc_assigned = 0;

    for i = 1:numel(metabolic_rxns)
        r_idx = metabolic_rxns(i);
        inv_mets_idx = find(ecModelComp.S(:, r_idx));
        bio_idx  = inv_mets_idx(~is_prot(inv_mets_idx));
        prot_idx = inv_mets_idx(is_prot(inv_mets_idx) & ~strcmp(ecModelComp.mets(inv_mets_idx), 'prot_pool'));
        if isempty(prot_idx) || isempty(bio_idx), continue; end

        if is_etc(r_idx)
            comp_abbr = 'mm';
            n_etc_assigned = n_etc_assigned + 1;
        else
            unique_comps = unique(ecModelComp.metComps(bio_idx));
            if numel(unique_comps) > 1
                fprintf('Warning: Reaction %s spans compartments (%s). Assigning to majority.\n', ...
                    ecModelComp.rxns{r_idx}, strjoin(ecModelComp.compNames(unique_comps), ', '));
            end
            c_idx = mode(ecModelComp.metComps(bio_idx));
            if strcmp(ecModelComp.compNames{c_idx}, 'cytoplasm'), continue; end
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
                    rxnsToAdd.rxns     = {new_draw_rxn};
                    rxnsToAdd.equations = {sprintf('%s <=> prot_pool', new_prot_id)};
                    rxnsToAdd.rxnNames = {new_draw_rxn};
                    rxnsToAdd.lb       = ecModelComp.lb(orig_draw_idx);
                    rxnsToAdd.ub       = ecModelComp.ub(orig_draw_idx);
                    rxnsToAdd.grRules  = ecModelComp.grRules(orig_draw_idx);
                    ecModelComp = addRxns(ecModelComp, rxnsToAdd);
                end
            end

            new_met_idx = find(strcmp(ecModelComp.mets, new_prot_id));
            coeff = ecModelComp.S(orig_prot_idx, r_idx);
            ecModelComp.S(orig_prot_idx, r_idx) = 0;
            ecModelComp.S(new_met_idx,   r_idx) = coeff;
        end
    end
    fprintf('ETC reactions assigned to mm: %d\n', n_etc_assigned);

    % Orphan cleanup
    disp('Scanning for orphaned pseudometabolites...');
    metabolic_rxns = ~startsWith(ecModelComp.rxns, 'prot_') & ~startsWith(ecModelComp.rxns, 'usage_');
    is_prot = startsWith(ecModelComp.mets, 'prot_') & ~strcmp(ecModelComp.mets, 'prot_pool');
    usage_in_metabolism = sum(ecModelComp.S(:, metabolic_rxns) ~= 0, 2);
    orphan_idx   = find(is_prot & (usage_in_metabolism == 0));
    orphan_prots = ecModelComp.mets(orphan_idx);
    fprintf('Found %d orphaned pseudometabolites.\n', numel(orphan_prots));

    if ~isempty(orphan_prots)
        orphan_rxns = {};
        for i = 1:numel(orphan_prots)
            orphan_rxns{end+1} = strrep(orphan_prots{i}, 'prot_', 'usage_prot_');
        end
        fprintf('Found %d orphan usage reactions to remove.\n', numel(orphan_rxns));
        ecModelComp = removeReactions(ecModelComp, orphan_rxns, true);
        disp('Orphans removed.');
    else
        disp('No orphans found.');
    end
    disp('Compartmentalization complete!');

    %% 2. Compartment of every usage reaction
    % Read from the compartment of the enzyme pseudometabolite each usage
    % reaction supplies (model.metComps), not parsed from reaction names.
    prot_pool_row = find(strcmp(ecModelComp.mets, 'prot_pool'), 1);
    pool_exch_col = find(strcmp(ecModelComp.rxns, 'prot_pool_exchange'), 1);
    if isempty(prot_pool_row) || isempty(pool_exch_col)
        error('Could not find prot_pool and/or prot_pool_exchange.');
    end
    Ptot = abs(ecModelComp.lb(pool_exch_col));
    if ~(Ptot > 0 && isfinite(Ptot))
        error('Invalid Ptot = %.6g on prot_pool_exchange.', Ptot);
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
    % synth_comp_prot_pool_<p>: phi_p prot_pool -> comp_prot_pool_<p>
    % The coefficient on prot_pool is a placeholder here; setPhiCoefficients
    % writes the actual -phi_p below.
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
            error('%s already exists: run Step 2 on the original ecModel.', synth_ids{p});
        end
        ecModelComp = addColumn(ecModelComp, synth_ids{p}, ...
            [prot_pool_row; pool_met_row(p)], [-1; 1], 0, Inf, ...
            'Compartment protein allocation', ...
            sprintf('phi_%s * prot_pool -> %s; flux = enzyme usage of the pool', pool_names{p}, met_id));
    end

    %% 5. Rewire usage reactions to their pool
    % GECKO: usage_prot_X: prot_X <=> prot_pool  (S = -1 / +1, flux <= 0)
    % Now:   usage_prot_X: prot_X <=> comp_prot_pool_<p>  (S = -1 / +1)
    %        S(prot_X) and the bounds stay exactly GECKO's (Eq. 3 unchanged);
    %        the usage no longer touches prot_pool (that would count it twice).
    %        phi enters only through the synthesis reaction of the pool (Eq. 4).
    % The GECKO bounds are stored (usageLbAmount/usageUbAmount) so the
    % validator can check they were not changed.
    usage_lbAmount = ecModelComp.lb(usage_idx);
    usage_ubAmount = ecModelComp.ub(usage_idx);
    for i = 1:nUsage
        u = usage_idx(i);
        ecModelComp.S(prot_pool_row, u)                = 0;
        ecModelComp.S(pool_met_row(usage_pool(i)), u)  = 1;
    end

    % prot_pool must now be touched only by the synthesis reactions and the
    % exchange
    touch = find(ecModelComp.S(prot_pool_row, :));
    expected = sort([find(ismember(ecModelComp.rxns, synth_ids)); pool_exch_col]);
    if ~isequal(sort(touch(:)), expected)
        extra = setdiff(touch(:), expected);
        error('prot_pool is still used by %d other reaction(s), e.g. %s.', ...
            numel(extra), ecModelComp.rxns{extra(1)});
    end

    %% 6. Store the pool structure and write phi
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
    ecModelComp.phiPools.formulation    = 'weightedUsage';   % Eq. 4: E_tot = sum phi_c E_c, E_c = GECKO usage
    ecModelComp.phiPools.residualPool   = cfg.residualPool;

    % Measured phi and the compartments each value covers (whole organelle:
    % the measured compartment plus the ones cfg.groups maps onto it, e.g.
    % m -> {m, mm}). Stored so that comparisons with morphometry do not depend
    % on the pool strategy: with 'base'/'sample' the unmeasured compartments get
    % phi values that were not measured. Not used to build the model.
    ecModelComp.phiPools.phiMeasured = cfg.phiMeasured;
    measuredComps = struct();
    gFields = fieldnames(cfg.groups);
    mFields = fieldnames(cfg.phiMeasured);
    for k = 1:numel(mFields)
        covered = [mFields(k); gFields(cellfun(@(g) strcmp(cfg.groups.(g), mFields{k}), gFields))];
        measuredComps.(mFields{k}) = intersect(covered, used_comps, 'stable');
    end
    ecModelComp.phiPools.measuredComps = measuredComps;

    phiOpts = struct('baseValue', cfg.baseValue, 'alpha', cfg.sampleAlpha, ...
                     'seed', cfg.sampleSeed);
    phi = completePhiCoefficients(cfg.phiMeasured, pool_names, cfg.residualPool, ...
                                  cfg.unmeasuredStrategy, phiOpts);
    ecModelComp = setPhiCoefficients(ecModelComp, phi);

    % Per-compartment view, kept for scripts that list model compartments
    ecModelComp.phi_compartments = struct();
    for k = 1:numel(used_comps)
        ecModelComp.phi_compartments.(used_comps{k}) = phi.(poolOf{k});
    end

    fprintf('\nphi written into S (sum = %.6f), Ptot = %.4g:\n', ...
        sum(cellfun(@(n) phi.(n), pool_names)), Ptot);
    for p = 1:nPool
        fprintf('  %-4s phi = %.6f\n', pool_names{p}, phi.(pool_names{p}));
    end

    %% Fix reaction-level field sizes before saving
    disp('Checking reaction-level field sizes...');
    nRxns = numel(ecModelComp.rxns);

    if isfield(ecModelComp,'rxnMiriams')
        n = numel(ecModelComp.rxnMiriams);
        if     n < nRxns, ecModelComp.rxnMiriams(n+1:nRxns,1)  = {[]};
        elseif n > nRxns, ecModelComp.rxnMiriams = ecModelComp.rxnMiriams(1:nRxns); end
    else, ecModelComp.rxnMiriams = cell(nRxns,1);
    end

    if isfield(ecModelComp,'rxnDeltaG')
        n = numel(ecModelComp.rxnDeltaG);
        if     n < nRxns, ecModelComp.rxnDeltaG(n+1:nRxns,1)  = NaN;
        elseif n > nRxns, ecModelComp.rxnDeltaG = ecModelComp.rxnDeltaG(1:nRxns); end
    else, ecModelComp.rxnDeltaG = NaN(nRxns,1);
    end

    if isfield(ecModelComp,'rxnConfidenceScores')
        n = numel(ecModelComp.rxnConfidenceScores);
        if     n < nRxns, ecModelComp.rxnConfidenceScores(n+1:nRxns,1)  = NaN;
        elseif n > nRxns, ecModelComp.rxnConfidenceScores = ecModelComp.rxnConfidenceScores(1:nRxns); end
    else, ecModelComp.rxnConfidenceScores = NaN(nRxns,1);
    end

    disp('Field-size check complete.');

    %% 7. Save the uncalibrated version
    % models/ecYeastGEMComp_<kcats>_uncalibrated.mat (variable ecModelComp): Eqs. 1-6,
    % no pool bounds. Step 3 reads it and writes the 'calibrated' version. The
    % YAML/Excel exports below are of this model too.
    ecModelComp.phiPools.modelVersion = 'uncalibrated';
    ecModelComp.phiPools.calibration  = struct('version', 'uncalibrated', ...
        'poolBound', ecModelComp.phiPools.poolBound, 'onsetTarget', NaN, 'onsetGecko', NaN, ...
        'muMaxGecko', NaN, 'onsetBounded', NaN, 'muMaxBounded', NaN, ...
        'date', char(datetime('now')), 'source', 'Step 2');
    validateRestructuredModel(ecModelComp);
    verFile = fullfile(repo.models, sprintf('ecYeastGEMComp_%s_uncalibrated.mat', kcats));
    save(verFile, 'ecModelComp');
    fprintf('Saved %s\n', verFile);

    %% Export
    saveEcModel(ecModelComp, sprintf('ecYeastGEMComp_%s_uncalibrated.yml', kcats));   % written to models/

    % Excel export needs every subSystems entry as a cell array of char
    S = ecModelComp.subSystems(:);   % force column
    for i = 1:numel(S)
        s = S{i};
        if isempty(s)
            S{i} = {''};
        elseif ischar(s)
            S{i} = {s};
        elseif isstring(s)
            S{i} = cellstr(s(:).');
        elseif iscell(s)
            % flatten any nesting, drop non-char elements
            f = {};
            for j = 1:numel(s)
                e = s{j};
                if ischar(e)
                    f{end+1} = e; 
                elseif isstring(e)
                    f = [f, cellstr(e(:).')]; 
                elseif iscell(e)
                    f = [f, e(cellfun(@ischar, e))]; 
                end
            end
            if isempty(f), f = {''}; end
            S{i} = f;
        else
            S{i} = {''};
        end
    end
    ecModelComp_excel = ecModelComp;
    ecModelComp_excel.subSystems = S;

    exportToExcelFormat(ecModelComp_excel, fullfile(repo.models, sprintf('ecYeastGEMComp_%s_uncalibrated.xlsx', kcats)));

    toc
end
