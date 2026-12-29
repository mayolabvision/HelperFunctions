function ia_trialOutcomes(data, varargin)
%IA_TRIALOUTCOMES  One pie chart per task, showing how the trials ended (CORRECT, BROKE_FIX, ...).
%   ia_trialOutcomes('/path/to/tables/session-hash.mat')
%   ia_trialOutcomes(S, 'FIG_PATH', '/path/to/figs/behavior')
%
%   data     : path to a processed table (.mat), or the struct S already loaded from one
%   FIG_PATH : folder to save in. Default: a 'figs' folder next to the .mat, or the
%              current folder when S is given.
%
%   Tasks are found from S: every field with a trial table (S.mdir1, S.a_purs2, ...) gets a
%   pie, labeled with its xml file name. If one recording used several xml files, each xml
%   gets its own pie. Saves session_trialOutcomes.png.

    p = inputParser;
    addRequired(p, 'data', @(x) ischar(x) || isstruct(x));
    addParameter(p, 'FIG_PATH', '', @ischar);
    parse(p, data, varargin{:});
    FIG_PATH = p.Results.FIG_PATH;

    if ischar(data)
        loaded = load(data, 'S');
        S = loaded.S;
        [parent_path, sess_name] = fileparts(data);
        if isempty(FIG_PATH), FIG_PATH = fullfile(parent_path, 'figs'); end
    else
        S = data;
        sess_name = char(S.sess_name);
        if isempty(FIG_PATH), FIG_PATH = pwd; end
    end
    if ~exist(FIG_PATH, 'dir'), mkdir(FIG_PATH); end

    % One entry per task field and xml file
    fields = fieldnames(S);
    results = {}; titles = {};
    for f = 1:numel(fields)
        task = S.(fields{f});
        if ~isstruct(task) || ~isfield(task, 'tbl') || ~istable(task.tbl) || isempty(task.tbl), continue; end

        is_trial = ~strncmp(cellstr(task.tbl.trialName), 'iti', 3); % skip rows between trials
        xml_names = cellstr(task.tbl.xmlName);
        these_xmls = unique(xml_names(is_trial));
        for x = 1:numel(these_xmls)
            results{end+1} = task.tbl.result(is_trial & strcmp(xml_names, these_xmls{x})); %#ok<AGROW>
            titles{end+1} = {fields{f}; these_xmls{x}}; %#ok<AGROW>
        end
    end

    n_pies = numel(results);
    if n_pies == 0
        warning('ia_trialOutcomes:noTasks', 'No task tables found in %s, so no figure was made.', sess_name);
        return;
    end

    n_cols = min(n_pies, 4);
    n_rows = ceil(n_pies / n_cols);
    fig = figure('Visible', 'off', 'Color', 'w', 'Position', [100 100 max(360*n_cols, 500) 430*n_rows + 40]);
    tl = tiledlayout(n_rows, n_cols, 'TileSpacing', 'compact', 'Padding', 'compact');
    for i = 1:n_pies
        nexttile;
        pieChart_trialOutcomes(results{i}, titles{i});
    end
    title(tl, sess_name, 'FontSize', 16, 'Interpreter', 'none');

    fig_file = fullfile(FIG_PATH, 'session_trialOutcomes.png');
    print(fig, fig_file, '-dpng', '-r200');
    close(fig);
    fprintf('Trial outcomes: %d pie chart(s) saved to %s\n', n_pies, fig_file);
end
