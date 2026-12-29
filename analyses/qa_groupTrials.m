function [groups, labels, values] = qa_groupTrials(trials, names)
    % qa_groupTrials: number the conditions that were ran, from the trials' own settings.
    %
    % Inputs:
    %   - trials: from qa_loadTrials
    %   - names:  setting(s) that make up a condition, e.g. {'pursuitSpeed','jump'}. A
    %             setting the task doesn't have is ignored
    %
    % Outputs:
    %   - groups: condition number of each trial (1, 2, ...), in ascending order
    %   - labels: name of each condition, only listing the settings that varied
    %   - values: [condition x setting] values
    %
    % 'distance' is saved in pixels, and is converted to degrees of visual angle.
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

    names = cellstr(names);
    names = names(cellfun(@(n) all(arrayfun(@(t) isfield(t.params, n), trials)), names));
    if isempty(names)
        groups = ones(numel(trials), 1); labels = {''}; values = zeros(1, 0);
        return
    end

    all_values = zeros(numel(trials), numel(names));
    for n = 1:numel(names)
        all_values(:,n) = arrayfun(@(t) t.params.(names{n})(1), trials);
        if strcmp(names{n}, 'distance')
            all_values(:,n) = round(arrayfun(@(t) pix2deg(t.params.distance(1), ...
                t.params.screenDistance, t.params.pixPerCM), trials)*10)/10;
        end
    end
    [values, ~, groups] = unique(all_values, 'rows');

    varied = find(arrayfun(@(n) numel(unique(values(:,n))) > 1, 1:numel(names)));
    if isempty(varied), varied = 1; end
    labels = cell(1, size(values,1));
    for g = 1:numel(labels)
        parts = arrayfun(@(n) name_value(names{n}, values(g,n)), varied, 'uni', 0);
        labels{g} = strjoin(parts, ', ');
    end
end

function str = name_value(name, value)
switch name
    case 'distance',                str = sprintf('%.0f deg', value);
    case {'pursuitSpeed', 'speed'}, str = sprintf('%g deg/s', value);
    otherwise,                      str = sprintf('%s %g', name, value);
end
end
