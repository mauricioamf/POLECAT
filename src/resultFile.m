function f = resultFile(cfg, name)
% resultFile  Output file named after the loaded model.
%
%   f = resultFile(cfg, name)   ->   <cfg.outDir>/<cfg.modelTag>_<name>
%
% e.g. resultFile(cfg, 'sim01_summary.csv') with cfg.modelTag = 'relaxed_calibrated'
% gives <cfg.outDir>/relaxed_calibrated_sim01_summary.csv.
% cfg.modelTag is the second output of loadCompModel. cfg.outDir is created
% if it does not exist.

    if ~isfield(cfg, 'modelTag') || isempty(cfg.modelTag)
        error('resultFile: cfg.modelTag is not set (second output of loadCompModel).');
    end
    if ~exist(cfg.outDir, 'dir'), mkdir(cfg.outDir); end
    f = fullfile(cfg.outDir, [cfg.modelTag '_' name]);
end
