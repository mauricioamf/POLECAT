function model = separatePool(model, comp, phi)
% separatePool  Give one compartment its own enzyme pool.
%
%   model = separatePool(model, comp, phi)
%
% Moves compartment comp (e.g. 'mm') out of the pool it shares with other
% compartments (e.g. 'm' in the 'group' strategy) into a new pool named comp,
% with the same structure Step 2 builds:
%
%   synth_comp_prot_pool_<comp>:  phi_comp prot_pool -> comp_prot_pool_<comp>
%   usage_prot_<X>_<comp>      :  draws +1 from comp_prot_pool_<comp>
%
% phi   full phi struct for the NEW pool set (old pools + comp; > 0, sum 1).
%       It is written by setPhiCoefficients, as everywhere else.
%
% The flux space is unchanged for any phi > 0 (same algebra as Step 2); only
% the local concentrations of the two pools are now separate.

    P = model.phiPools;
    if any(strcmp(P.names, comp))
        error('separatePool: a pool named "%s" already exists.', comp);
    end
    p_old = find(cellfun(@(m) any(strcmp(m, comp)), P.members));
    if isempty(p_old)
        error('separatePool: compartment "%s" is in no pool.', comp);
    end
    if isequal(P.members{p_old}(:), {comp})
        error('separatePool: "%s" already has its own pool (%s).', comp, P.names{p_old});
    end

    sel = find(strcmp(P.usageComp(:), comp));
    if isempty(sel)
        error('separatePool: no usage reactions in compartment "%s".', comp);
    end

    % --- pool metabolite ---------------------------------------------------
    met_id = sprintf('comp_prot_pool_%s', comp);
    if ismember(met_id, model.mets)
        error('separatePool: metabolite %s already exists.', met_id);
    end
    metsToAdd = struct();
    metsToAdd.mets = {met_id}; metsToAdd.metNames = {met_id};
    metsToAdd.compartments = {comp};
    metsToAdd.metNotes = {sprintf('Enzyme pool of compartment %s (local concentration units)', comp)};
    model = addMets(model, metsToAdd, false);
    newRow  = find(strcmp(model.mets, met_id), 1);
    poolRow = find(strcmp(model.mets, 'prot_pool'), 1);
    oldRow  = find(strcmp(model.mets, P.poolMets{p_old}), 1);

    % --- synthesis reaction (coefficient on prot_pool set by setPhiCoefficients)
    synth_id = sprintf('synth_comp_prot_pool_%s', comp);
    n = numel(model.rxns) + 1;
    model.rxns{n,1}        = synth_id;
    model.S(:, n)          = sparse(numel(model.mets), 1);
    model.S([poolRow; newRow], n) = [-1; 1];
    model.lb(n,1)          = 0;
    model.ub(n,1)          = Inf;
    model = fillAuxFields(model, n, synth_id, 'Compartment protein allocation', ...
        sprintf('phi_%s * prot_pool -> %s; flux = local enzyme concentration', comp, met_id));

    % --- rewire the usage reactions of comp ----------------------------------
    [~, uIdx] = ismember(P.usageRxns(sel), model.rxns);
    model.S(oldRow, uIdx) = 0;
    model.S(newRow, uIdx) = 1;

    % --- bookkeeping ------------------------------------------------------------
    pNew = numel(P.names) + 1;
    P.names{pNew,1}     = comp;
    P.members{p_old}    = P.members{p_old}(~strcmp(P.members{p_old}, comp));
    P.members{pNew,1}   = {comp};
    P.synthRxns{pNew,1} = synth_id;
    P.poolMets{pNew,1}  = met_id;
    P.usagePool(sel)    = pNew;
    model.phiPools = P;

    model = setPhiCoefficients(model, phi);

    if isfield(model, 'phi_compartments')
        for k = 1:numel(P.names)
            for q = 1:numel(P.members{k})
                model.phi_compartments.(P.members{k}{q}) = phi.(P.names{k});
            end
        end
    end
end

function model = fillAuxFields(model, n, id, subsys, note)
% Same as the helper in Step 2.
    if isfield(model,'c'),                model.c(n,1)                   = 0;    end
    if isfield(model,'rxnNames'),         model.rxnNames{n,1}            = id;   end
    if isfield(model,'grRules'),          model.grRules{n,1}             = '';   end
    if isfield(model,'rules'),            model.rules{n,1}               = '';   end
    if isfield(model,'rxnGeneMat'),       model.rxnGeneMat(n,:)          = 0;    end
    if isfield(model,'subSystems'),       model.subSystems{n,1}          = subsys;end
    if isfield(model,'eccodes'),          model.eccodes{n,1}             = '';   end
    if isfield(model,'rxnNotes'),         model.rxnNotes{n,1}            = note; end
    if isfield(model,'rxnReferences'),    model.rxnReferences{n,1}       = '';   end
    if isfield(model,'rev'),              model.rev(n,1)                 = 0;    end
    if isfield(model,'rxnComps'),         model.rxnComps(n,1)            = 0;    end
    if isfield(model,'rxnMiriams'),       model.rxnMiriams{n,1}          = [];   end
    if isfield(model,'rxnDeltaG'),        model.rxnDeltaG(n,1)           = NaN;  end
    if isfield(model,'rxnConfidenceScores'),model.rxnConfidenceScores(n,1)= NaN; end
end
