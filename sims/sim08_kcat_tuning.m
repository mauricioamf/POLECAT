%% sim08_kcat_tuning.m
% Sim 8: kcats changed by GECKO's sensitivityTuning, for ecYeast-GEM and for
% ecaYeast-GEM tuned after (unrelaxed kcats) or before (relaxed kcats) the
% restructuring, with and without pool bounds.
%
% Inputs:   models/ecYeastGEM_unrelaxed.mat, models/ecYeastGEMComp_<kcats>_<version>.mat
% Outputs:  results/sim08/sim08_kcat_tuning_all_variants.csv (one row per tuned kcat;
%           columns variant, rxn, rxnName, enzymes, oldKcat, newKcat),
%           results/sim08/sim08_kcat_tuning.png
% Paper:    Figure S1 (figures/figureS1_kcat_tuning.R)
% Requires: setup.m (solver), config, GECKO 3 (sensitivityTuning), YeastGEMAdapter,
%           loadCompModel

clc;clear
addpath(fileparts(fileparts(mfilename('fullpath'))));   % repository root (config.m)
repo = config();

tic

%% Load adapter
adapterLocation = fullfile(repo.src, 'YeastGEMAdapter.m');

ModelAdapter = ModelAdapterManager.setDefault(adapterLocation);
params = ModelAdapter.getParameters();

%% Model variants to tune
% One row per variant:
%   label   name in the figure
%   type    'gecko' = ecYeastGEM_<kcats>.mat
%           'comp'  = ecYeastGEMComp_<kcats>_<version>.mat (loadCompModel)
%   kcats   kcats of the starting model ('unrelaxed' = not tuned yet;
%           'relaxed' = compartment model built from the already tuned ecYeastGEM)
%   version compartment-model version: 'uncalibrated' (no pool bounds) or
%           'calibrated' (pool bounds); '' for ecYeastGEM
% sensitivityTuning is run on each starting model; its result is the list of
% kcats that had to be changed for that model to reach the growth rate.
variants = { ...
    'ecYeastGEM',                                          'gecko', 'unrelaxed', '';
    'ecaYeastGEM, tuned after restructuring',              'comp',  'unrelaxed', 'uncalibrated';
    'ecaYeastGEM, tuned after restructuring, pool bounds', 'comp',  'unrelaxed', 'calibrated';
    'ecaYeastGEM, tuned before restructuring (extra)',     'comp',  'relaxed',   'uncalibrated';
    'ecaYeastGEM, tuned before restructuring (extra), pool bounds', 'comp', 'relaxed', 'calibrated'};
nV = size(variants, 1);

%% Run sensitivityTuning on each variant
tuned = cell(nV, 1);                   % tunedKcats struct per variant ([] = skipped)
for v = 1:nV
    [label, type, kcats, version] = variants{v, :};
    fprintf('\n=== %s (%s kcats%s) ===\n', label, kcats, ternary(isempty(version), '', [', ' version]));
    try
        if strcmp(type, 'gecko')
            S = load(fullfile(repo.models, ['ecYeastGEM_' kcats '.mat']), 'ecModel');
            model = S.ecModel;
        else
            model = loadCompModel(version, [], kcats);
        end
    catch err
        warning('Skipping "%s": %s', label, err.message);
        continue
    end
    [~, tuned{v}] = sensitivityTuning(model);
    fprintf('  %d kcats tuned\n', numel(tuned{v}.rxns));
end

%% Export results for Figure S1
% One row per tuned kcat; a variant that needed no tuning gets one row with an
% empty rxn, so it still appears in the figure (with 0). Skipped variants are left out.
out = table();
for v = 1:nV
    t = tuned{v};
    if isempty(t), continue; end
    n = numel(t.rxns);
    if n == 0
        out = [out; table(variants(v, 1), {''}, {''}, {''}, NaN, NaN, ...
            'VariableNames', {'variant', 'rxn', 'rxnName', 'enzymes', 'oldKcat', 'newKcat'})]; %#ok<AGROW>
        continue
    end
    enz = cellfun(@(e) strjoin(cellstr(e), ';'), t.enzymes(:), 'UniformOutput', false);
    out = [out; table(repmat(variants(v, 1), n, 1), t.rxns(:), t.rxnNames(:), enz, ...
        t.oldKcat(:), t.newKcat(:), ...
        'VariableNames', {'variant', 'rxn', 'rxnName', 'enzymes', 'oldKcat', 'newKcat'})]; %#ok<AGROW>
end
cfg.outDir = fullfile(repo.results, 'sim08');
if ~exist(cfg.outDir, 'dir'), mkdir(cfg.outDir); end
writetable(out, fullfile(cfg.outDir, 'sim08_kcat_tuning_all_variants.csv'));

%% Plot: kcat tuning of all variants (dumbbell, log kcat)
ok  = find(~cellfun(@isempty, tuned));
T   = tuned(ok);
lab = variants(ok, 1);
nT  = numel(T);
rx  = {};
for k = 1:nT, rx = [rx; T{k}.rxns(:)]; end %#ok<AGROW>
rx  = unique(rx, 'stable');                               % reactions tuned in any variant
nR  = numel(rx);

if nR > 0
    % row labels: reaction name, ID and enzyme(s)
    rowLab = cell(nR, 1);
    for i = 1:nR
        for k = 1:nT
            j = find(strcmp(T{k}.rxns, rx{i}), 1);
            if isempty(j), continue; end
            e = T{k}.enzymes{j};
            if iscell(e), e = strjoin(e, ', '); end
            rowLab{i} = sprintf('%s (%s) [%s]', T{k}.rxnNames{j}, rx{i}, e);
            break
        end
    end

    fig = figure('Name', 'kcat tuning: all variants');
    tl  = tiledlayout(1, 1, 'Padding', 'compact');
    title(tl, 'k_{cat} changes by sensitivityTuning');
    ax = nexttile;  hold(ax, 'on');
    cl = lines(nT);
    dy = linspace(-0.3, 0.3, nT);  if nT == 1, dy = 0; end  % one offset per variant
    h  = gobjects(1, nT);
    for k = 1:nT
        [tf, loc] = ismember(rx, T{k}.rxns);
        for i = find(tf)'
            j = loc(i);  y = i + dy(k);
            o = T{k}.oldKcat(j);  n = T{k}.newKcat(j);
            plot(ax, [o n], [y y], '-', 'Color', cl(k, :), 'LineWidth', 2, 'HandleVisibility', 'off');
            plot(ax, o, y, 'o', 'Color', cl(k, :), 'MarkerSize', 6, 'LineWidth', 1.5, 'HandleVisibility', 'off');
            h(k) = plot(ax, n, y, 'o', 'Color', cl(k, :), 'MarkerFaceColor', cl(k, :), 'MarkerSize', 6, ...
                'DisplayName', lab{k});
            text(ax, max(o, n) * 1.3, y, sprintf('\\times%.3g', n / o), 'Color', cl(k, :), ...
                'FontSize', 7, 'VerticalAlignment', 'middle');
        end
    end
    set(ax, 'XScale', 'log', 'YTick', 1:nR, 'YTickLabel', rowLab, 'TickLabelInterpreter', 'none', ...
        'YDir', 'reverse');
    ylim(ax, [0.5, nR + 0.5]);
    xl = xlim(ax);  xlim(ax, [xl(1), xl(2) * 5]);         % room for the fold-change labels
    xlabel(ax, 'k_{cat} (s^{-1})');

    h0 = plot(ax, NaN, NaN, 'ko', 'DisplayName', 'original kcat');
    hN = plot(ax, NaN, NaN, 'ko', 'MarkerFaceColor', 'k', 'DisplayName', 'tuned kcat');
    legend(ax, [h(isgraphics(h)), h0, hN], 'Location', 'best', 'Interpreter', 'none');
    grid(ax, 'on');  box(ax, 'on');

    saveas(fig, fullfile(cfg.outDir, 'sim08_kcat_tuning.png'));
end

toc

%% Local function
function out = ternary(c, a, b)
    if c, out = a; else, out = b; end
end