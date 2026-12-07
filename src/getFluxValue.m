function v = getFluxValue(sol, model, rxnID)
% Safely retrieve the flux of one reaction from a solution structure.

    v = NaN;

    if isempty(rxnID)
        return;
    end

    if isempty(sol) || ~isfield(sol, 'x') || isempty(sol.x)
        return;
    end

    idx = find(strcmp(model.rxns, rxnID), 1);
    if isempty(idx)
        return;
    end

    v = sol.x(idx);
end
