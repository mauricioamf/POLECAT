function model = fillAuxFields(model, n, id, subsys, note)
% fillAuxFields  Neutral values for the optional reaction fields of reaction n.
%
%   model = fillAuxFields(model, n, id, subsys, note)
%
% Every per-reaction field present in the model gets an entry for reaction n:
% objective 0, name = id, empty GPR, subsystem subsys, note note, NaN for
% Delta G and confidence score. Called after a column is added to S
% (addColumn, separatePool).

    if isfield(model,'c'),                   model.c(n,1)                     = 0;      end
    if isfield(model,'rxnNames'),            model.rxnNames{n,1}              = id;     end
    if isfield(model,'grRules'),             model.grRules{n,1}               = '';     end
    if isfield(model,'rules'),               model.rules{n,1}                 = '';     end
    if isfield(model,'rxnGeneMat'),          model.rxnGeneMat(n,:)            = 0;      end
    if isfield(model,'subSystems'),          model.subSystems{n,1}            = subsys; end
    if isfield(model,'eccodes'),             model.eccodes{n,1}               = '';     end
    if isfield(model,'rxnNotes'),            model.rxnNotes{n,1}              = note;   end
    if isfield(model,'rxnReferences'),       model.rxnReferences{n,1}         = '';     end
    if isfield(model,'rev'),                 model.rev(n,1)                   = 0;      end
    if isfield(model,'rxnComps'),            model.rxnComps(n,1)              = 0;      end
    if isfield(model,'rxnMiriams'),          model.rxnMiriams{n,1}            = [];     end
    if isfield(model,'rxnDeltaG'),           model.rxnDeltaG(n,1)             = NaN;    end
    if isfield(model,'rxnConfidenceScores'), model.rxnConfidenceScores(n,1)   = NaN;    end
end