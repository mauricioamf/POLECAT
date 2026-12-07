function model = addColumn(model, rxn_id, rows, coefs, lb, ub, subsys, note)
% addColumn  Append one reaction (column of S) to a model.
%
%   model = addColumn(model, rxn_id, rows, coefs, lb, ub, subsys, note)
%
% rxn_id   ID of the new reaction
% rows     metabolite indices with a nonzero coefficient, coefs their values
% lb, ub   flux bounds
% subsys   subsystem, note  reaction note
% The other reaction fields are filled with neutral values (fillAuxFields).
% Used by Step 2 (build/step2_build_ecayeastgem.m) to add the pool reactions.

    oldN = numel(model.rxns); newN = oldN + 1; nMets = numel(model.mets);
    model.rxns{newN,1}   = rxn_id;
    model.S(:, newN)     = sparse(nMets, 1);
    model.S(rows, newN)  = coefs;
    model.lb(newN,1)     = lb;
    model.ub(newN,1)     = ub;
    model = fillAuxFields(model, newN, rxn_id, subsys, note);
end