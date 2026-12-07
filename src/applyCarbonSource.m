function model_out = applyCarbonSource(model_in, condName, cfg)
% Apply a carbon-source condition to the model while leaving the rest of the
% medium unchanged as much as possible.
%
% Generic strategy:
% - treat all entries in cfg.exchanges except 'o2' and 'co2' as candidate
%   carbon sources
% - close uptake for all candidate carbon sources first
% - open uptake only for the selected carbon source
% - ensure aerobic oxygen uptake if defined
% - allow CO2 secretion if defined
%
% Required cfg fields:
%   cfg.exchanges.<sourceName> = reaction ID for each source
%   cfg.exchanges.o2           = oxygen exchange reaction ID (optional)
%   cfg.exchanges.co2          = CO2 exchange reaction ID (optional)
%   cfg.carbonUptake           = scalar uptake bound, or struct with one
%                                field per carbon source
%   cfg.o2Uptake              = oxygen uptake bound
%   cfg.co2SecretionUB        = CO2 secretion upper bound
%
% Example:
%   cfg.exchanges.glucose  = 'r_1714';
%   cfg.exchanges.glycerol = 'r_1808';
%   cfg.exchanges.ethanol  = 'r_1761';
%   cfg.exchanges.o2       = 'r_1992';
%   cfg.exchanges.co2      = 'r_1672';
%
%   model = applyCarbonSource(model, 'glycerol', cfg);

    model_out = model_in;

    %----------------------------------------------------------------------
    % Basic checks
    %----------------------------------------------------------------------
    if ~isfield(cfg, 'exchanges') || ~isstruct(cfg.exchanges)
        error('cfg.exchanges must be a struct containing exchange reaction IDs.');
    end

    if ~ischar(condName) && ~isstring(condName)
        error('condName must be a character vector or string scalar.');
    end

    condName = char(lower(string(condName)));

    %----------------------------------------------------------------------
    % Get all exchange fields
    %----------------------------------------------------------------------
    exchangeFields = fieldnames(cfg.exchanges);

    % Treat everything except o2 and co2 as selectable carbon sources
    isSpecial = ismember(exchangeFields, {'o2', 'co2'});
    carbonFields = exchangeFields(~isSpecial);

    if isempty(carbonFields)
        error('No candidate carbon sources found in cfg.exchanges.');
    end

    %----------------------------------------------------------------------
    % Check that requested condition exists
    %----------------------------------------------------------------------
    if ~ismember(condName, carbonFields)
        error('Unknown carbon source "%s". Available sources: %s', ...
            condName, strjoin(carbonFields, ', '));
    end

    %----------------------------------------------------------------------
    % Close uptake for all defined candidate carbon sources
    %----------------------------------------------------------------------
    for i = 1:numel(carbonFields)
        src = carbonFields{i};
        rxnID = cfg.exchanges.(src);

        if ~isempty(rxnID)
            model_out = changeRxnBounds(model_out, rxnID, 0, 'l');
        end
    end

    %----------------------------------------------------------------------
    % Determine uptake bound for the selected carbon source
    %----------------------------------------------------------------------
    if ~isfield(cfg, 'carbonUptake')
        error('cfg.carbonUptake is required.');
    end

    if isstruct(cfg.carbonUptake)
        if ~isfield(cfg.carbonUptake, condName)
            error('cfg.carbonUptake is a struct but has no field "%s".', condName);
        end
        uptakeBound = cfg.carbonUptake.(condName);
    else
        uptakeBound = cfg.carbonUptake;
    end

    %----------------------------------------------------------------------
    % Open uptake for the selected carbon source
    %----------------------------------------------------------------------
    selectedRxn = cfg.exchanges.(condName);

    if isempty(selectedRxn)
        error('No exchange reaction defined for carbon source "%s".', condName);
    end

    model_out = changeRxnBounds(model_out, selectedRxn, -uptakeBound, 'l');

    %----------------------------------------------------------------------
    % Aerobic oxygen
    %----------------------------------------------------------------------
    if isfield(cfg.exchanges, 'o2')
        rxn_o2 = cfg.exchanges.o2;
        if ~isempty(rxn_o2)
            model_out = changeRxnBounds(model_out, rxn_o2, -cfg.o2Uptake, 'l');
        end
    end

    %----------------------------------------------------------------------
    % Allow CO2 secretion
    %----------------------------------------------------------------------
    if isfield(cfg.exchanges, 'co2')
        rxn_co2 = cfg.exchanges.co2;
        if ~isempty(rxn_co2)
            model_out = changeRxnBounds(model_out, rxn_co2, cfg.co2SecretionUB, 'u');
        end
    end
end