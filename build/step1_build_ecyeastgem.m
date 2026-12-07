%% step1_build_ecyeastgem.m
% Step 1: reconstruct ecYeast-GEM (the GECKO baseline) from yeast-GEM with the
% GECKO 3 protocol (Chen et al. 2024, Nat Protoc), including kcat tuning by
% sensitivityTuning ('relaxed' kcats).
%
% Inputs:   models/yeast-GEM.mat (conventional yeast-GEM 9.0.2, shipped; see models/README.md),
%           data/{uniprot,kegg,DLKcat,smilesDB,customKcats,pseudoRxns}.tsv,
%           data/ComplexPortal.json
% Outputs:  models/ecYeastGEM_relaxed.{yml,mat}, models/ecYeastGEM_relaxed_stage3.yml
% Paper:    Methods (ecYeast-GEM); every Sim loads models/ecYeastGEM_<kcats>.mat
% Requires: setup.m (solver), config, GECKO 3, RAVEN, YeastGEMAdapter
%
% The 'unrelaxed' model (models/ecYeastGEM_unrelaxed.mat, ecYeast-GEM before
% sensitivityTuning) is shipped as a file; this script does not write it.

clc;clear
addpath(fileparts(fileparts(mfilename('fullpath'))));   % repository root (config.m)
repo = config();

tic

%% STAGE 1: Expansion from a starting metabolic model to an ecModel structure
% STEP 8 Set modelAdapter
adapterLocation = fullfile(repo.src, 'YeastGEMAdapter.m');

ModelAdapter = ModelAdapterManager.setDefault(adapterLocation);
params = ModelAdapter.getParameters();

% STEP 9 Load conventional yeast-GEM (models/yeast-GEM.mat, params.convGEM).
% GECKO's loadConventionalGEM reads only .yml/.xml, so the .mat is loaded here:
% the only model struct in the file.
S = load(params.convGEM);
fn = fieldnames(S);
isMod = cellfun(@(f) isstruct(S.(f)) && all(isfield(S.(f), {'rxns','S'})), fn);
if nnz(isMod) ~= 1, error('%s: expected exactly one model struct.', params.convGEM); end
model = S.(fn{isMod});
clear S fn isMod

% STEP 10-11 Prepare ecModel
[ecModel, noUniprot] = makeEcModel(model,false);

% STEP 12-13 Annotate with complex data
complexInfo = getComplexData();
[ecModel, foundComplex, proposedComplex] = applyComplexData(ecModel);

%% STAGE 2: integration of kcat into the ecModel structure

% STEP 16-17 Gather EC numbers, required for BRENDA as kcat source
ecModel         = getECfromGEM(ecModel);
noEC = cellfun(@isempty, ecModel.ec.eccodes);
ecModel         = getECfromDatabase(ecModel,noEC);
ecModel         = getECfromDatabase(ecModel);

% STEP 18-19 Gather kcat values from BRENDA
kcatList_fuzzy  = fuzzyKcatMatching(ecModel);

% STEP 20-22 Gather metabolite SMILES, required for DLKcat as kcat source
[ecModel, noSmiles] = findMetSmiles(ecModel);

% STEP 23-24 (writeDLKcatInput, runDLKcat) are not run: data/DLKcat.tsv holds
% the DLKcat predictions used for the paper.

% STEP 25 Load DLKcat output
kcatList_DLKcat = readDLKcatOutput(ecModel);

% STEP 26 Combine kcat from BRENDA and DLKcat
kcatList_merged = mergeDLKcatAndFuzzyKcats(kcatList_DLKcat, kcatList_fuzzy);

% STEP 27 Take kcatList and populate edModel.ec.kcat
ecModel  = selectKcatValue(ecModel, kcatList_merged);

% STEP 28 Apply custom kcat values
[ecModel, rxnUpdated, notMatch] = applyCustomKcats(ecModel);

% STEP 29 Get kcat values across isozymes
ecModel = getKcatAcrossIsozymes(ecModel);

% STEP 30 Get standard kcat
[ecModel, rxnsMissingGPR, standardMW, standardKcat] = getStandardKcat(ecModel);

% STEP 31 Apply kcat constraints from ecModel.ec.kcat to ecModel.S
ecModel = applyKcatConstraints(ecModel);

% STEP 32 Set upper bound of protein pool
Ptot  = params.Ptot;
f     = params.f;
sigma = params.sigma;

ecModel = setProtPoolSize(ecModel,Ptot,f,sigma);

%% STAGE 3: model tuning

% STEP 33-38 Test maximum growth rate
ecModel = setParam(ecModel,'lb','r_1714',-1000);
ecModel = setParam(ecModel,'obj','r_4041',1);
% Run FBA.
sol = solveLP(ecModel,1);
bioRxnIdx = getIndexes(ecModel,params.bioRxn,'rxns');
fprintf('Growth rate: %f /hour.\n', sol.x(bioRxnIdx))

% STEP 39-42 Relax protein pool constraint
ecModel = setParam(ecModel, 'lb', 'r_4041', 0.41);
ecModel = setParam(ecModel, 'lb', 'prot_pool_exchange', -1000);
ecModel = setParam(ecModel, 'obj', 'prot_pool_exchange', 1);
sol = solveLP(ecModel);

protPoolIdx = strcmp(ecModel.rxns, 'prot_pool_exchange');
fprintf('Protein pool usage is: %.0f mg/gDCW.\n', abs(sol.x(protPoolIdx)))
ecModel = setParam(ecModel,'lb',protPoolIdx,sol.x(protPoolIdx));

% Revert back growth constraint and objective function.
ecModel = setParam(ecModel,'lb','r_4041',0);
ecModel = setParam(ecModel,'obj','r_4041',1);

% STEP 43-44 Sensitivity tuning
ecModel = setProtPoolSize(ecModel);
[ecModel, tunedKcats] = sensitivityTuning(ecModel);

saveEcModel(ecModel,'ecYeastGEM_relaxed_stage3.yml');

% STEP 52 Save the curated ecModel without proteomics integration
saveEcModel(ecModel,'ecYeastGEM_relaxed.yml');
save(fullfile(repo.models, 'ecYeastGEM_relaxed.mat'), 'ecModel');

