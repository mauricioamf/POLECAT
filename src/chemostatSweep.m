function T = chemostatSweep(model, opts, muMax, label)
% chemostatSweep  Glucose chemostat with the Sim 1 protocol.
%
%   T = chemostatSweep(model, opts, muMax, label)
%
% For opts.nD growth rates D in [0, 0.98 muMax]: fix mu >= D, minimize
% glucose uptake, fix uptake to +-opts.uptakeTol, minimize |prot_pool_exchange|
% (the budget E_tot). The model must already carry the medium
% (glucoseChemostatModel). Works for ecYeastGEM (no phiPools: enzyme mass =
% budget) and the compartment model (compartmentProtein).
%
% T columns: model, D, glucose, oxygen, ethanol, budgetPerPtot, massPerPtot,
%            mitoMassShare (m + mm), poolsAtBound

    isComp = isfield(model, 'phiPools');
    iBio  = find(strcmp(model.rxns, opts.rxnBiomass), 1);
    iGlc  = find(strcmp(model.rxns, opts.rxnGlc), 1);
    iEt   = find(strcmp(model.rxns, opts.rxnEtOH), 1);
    iO2   = find(strcmp(model.rxns, opts.rxnO2), 1);
    iPool = find(strcmp(model.rxns, 'prot_pool_exchange'), 1);
    Ptot  = abs(model.lb(iPool));

    rows = {};
    for D = linspace(0, 0.98 * muMax, opts.nD)
        m = model; m.lb(iBio) = D;
        m.c(:) = 0; m.c(iGlc) = 1;
        s1 = optimizeCbModel(m, 'max');
        if s1.stat ~= 1, continue; end
        g = s1.x(iGlc);
        m.lb(iGlc) = g * (1 + opts.uptakeTol);
        m.ub(iGlc) = g * (1 - opts.uptakeTol);
        m.c(:) = 0; m.c(iPool) = 1;                % max exchange = min |E_tot|
        s2 = optimizeCbModel(m, 'max');
        if s2.stat ~= 1, continue; end
        x = s2.x;
        budget = abs(x(iPool));
        if isComp
            cp    = compartmentProtein(m, x);
            mass  = cp.enzymeTotal;
            mitoS = sum(cp.amount(ismember(cp.compNames, {'m','mm'}))) / max(mass, eps);
            atCap = strjoin(cp.poolNames(cp.poolAtBound)', ',');
        else
            mass = budget; mitoS = NaN; atCap = '';
        end
        rows(end+1, :) = {label, D, abs(x(iGlc)), abs(x(iO2)), x(iEt), ...
                          budget / Ptot, mass / Ptot, mitoS, atCap}; %#ok<AGROW>
    end
    vn = {'model','D','glucose','oxygen','ethanol','budgetPerPtot','massPerPtot', ...
          'mitoMassShare','poolsAtBound'};
    if isempty(rows)
        z = zeros(0, 1);
        T = table(cell(0, 1), z, z, z, z, z, z, z, cell(0, 1), 'VariableNames', vn);
    else
        T = cell2table(rows, 'VariableNames', vn);
    end
end
