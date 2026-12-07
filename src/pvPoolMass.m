function [Ep, EpAll, Etot] = pvPoolMass(model, x, exclude)
% pvPoolMass  Simulated enzyme mass per compartment pool (Sim 6).
%
%   [Ep, EpAll, Etot] = pvPoolMass(model, x, exclude)
%
% Ep     sum of |v(usage)| of the pool's usage reactions, without the enzymes
%        in exclude (e.g. {'standard'}: prot_standard has no gene, so it has no
%        measured counterpart)                                 [mg gDW^-1]
% EpAll  E_p = v(synth_comp_prot_pool_p), all enzymes           [mg gDW^-1]
% Etot   E_tot = |v(prot_pool_exchange)| = sum_p phi_p E_p      [mg gDW^-1]
% Column vectors in the order of model.phiPools.names.

    P = model.phiPools;
    nP = numel(P.names);
    [~, uIdx] = ismember(P.usageRxns(:), model.rxns);
    [~, sIdx] = ismember(P.synthRxns(:), model.rxns);
    tok  = regexp(P.usageRxns(:), '^usage_prot_([A-Za-z0-9]+)', 'tokens', 'once');
    acc  = repmat({''}, numel(tok), 1);
    has  = ~cellfun(@isempty, tok);
    acc(has) = cellfun(@(t) t{1}, tok(has), 'UniformOutput', false);
    keep = ~ismember(acc, exclude);
    pool = P.usagePool(:);
    Ep    = accumarray(pool(keep), abs(x(uIdx(keep))), [nP 1]);
    EpAll = x(sIdx);
    Etot  = abs(x(strcmp(model.rxns, 'prot_pool_exchange')));
end
