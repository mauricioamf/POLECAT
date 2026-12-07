function out = compartmentProtein(model, v)
% compartmentProtein  Enzyme usage per compartment from a flux vector
% (manuscript formulation: E_tot = sum_c phi_c E_c, E_c = GECKO usage).
%
%   out = compartmentProtein(model, v)
%
%   out.compNames      compartments that carry enzymes
%   out.amount         E_c = sum_{j in c} |v(usage_j)|            [mg gDW^-1]
%   out.share          E_c / sum_c E_c   (share of enzyme mass, sums to 1)
%   out.enzymeTotal    sum_c E_c          (total enzyme mass)
%   out.poolNames      pools
%   out.phi            phi per pool (normalized, as written into S)
%   out.poolUsage      E_p = v(synth_comp_prot_pool_p)            [mg gDW^-1]
%   out.density        E_p / phi_p   implied enzyme density of the pool
%                      [mg gDW^-1 per unit phi]; / P_tot = relative to the
%                      cell average at full budget
%   out.poolBudget     phi_p * E_p        (charge of each pool to the budget)
%   out.budgetShare    phi_p * E_p / E_tot  (share of the budget, sums to 1)
%   out.poolBound      bound B_p on the pool phi_p * E_p (Inf = none; setPhiCoefficients)
%   out.poolAllowance  enzyme mass the bound allows, B_p / phi_p   [mg gDW^-1]
%   out.poolAtBound    true where phi_p * E_p has reached B_p
%   out.Etot           |v(prot_pool_exchange)| = sum_p phi_p E_p  (Eq. 4)
%   out.balanceErr     max of |sum_p phi_p E_p - E_tot| and
%                      |E_p - sum of usage in p|  (should be ~ solver tolerance)
%   out.usageRxns      usage reactions (one per enzyme and compartment)
%   out.usageComp      compartment of each usage reaction
%   out.usageAmount    |v(usage)| per enzyme and compartment      [mg gDW^-1]
%   out.usageLocal     |v(usage)| / phi_p  implied density of that enzyme

    P = model.phiPools;
    if ~isfield(P, 'formulation') || ~strcmp(P.formulation, 'weightedUsage')
        error(['compartmentProtein: model was built with a different formulation ' ...
               '(phiPools.formulation missing or not ''weightedUsage''). Re-run Step 2.']);
    end
    names = P.names(:);
    phiV  = cellfun(@(n) P.phi.(n), names);

    [~, uIdx]     = ismember(P.usageRxns, model.rxns);
    [~, synthIdx] = ismember(P.synthRxns, model.rxns);
    exch          = find(strcmp(model.rxns, 'prot_pool_exchange'), 1);

    usage = abs(v(uIdx(:)));

    comps = unique(P.usageComp);
    E = zeros(numel(comps), 1);
    for k = 1:numel(comps)
        E(k) = sum(usage(strcmp(P.usageComp, comps{k})));
    end

    poolUsage = v(synthIdx(:));
    poolFromUsage = accumarray(P.usagePool(:), usage, [numel(names), 1]);
    Etot = abs(v(exch));

    out = struct();
    out.compNames   = comps;
    out.amount      = E;
    out.share       = E / max(sum(E), eps);
    out.enzymeTotal = sum(E);
    out.poolNames   = names;
    out.phi         = phiV;
    out.poolUsage   = poolUsage;
    out.density     = poolUsage ./ phiV;
    out.poolBudget  = phiV .* poolUsage;
    out.budgetShare = out.poolBudget / max(Etot, eps);
    out.poolBound = inf(numel(names), 1);
    if isfield(P, 'poolBound') && isstruct(P.poolBound)
        for p = 1:numel(names)
            if isfield(P.poolBound, names{p}), out.poolBound(p) = P.poolBound.(names{p}); end
        end
    end
    out.poolAllowance = out.poolBound ./ phiV;
    out.poolAtBound   = isfinite(out.poolBound) & ...
                        out.poolBudget >= out.poolBound .* (1 - 1e-6) - 1e-9;
    out.Etot        = Etot;
    out.balanceErr  = max(abs(sum(out.poolBudget) - Etot), ...
                          max(abs(poolUsage - poolFromUsage)));
    out.usageRxns   = P.usageRxns(:);
    out.usageComp   = P.usageComp(:);
    out.usageAmount = usage;
    out.usageLocal  = usage ./ phiV(P.usagePool(:));
end
