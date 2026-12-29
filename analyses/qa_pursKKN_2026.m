function stats = qa_pursKKN_2026(nevpath, varargin)
    % qa_pursKKN_2026: quick look at direction tuning in the pursuit task, straight from
    % the .nev file.
    %
    % One figure per sort code, aligned to pursuit target onset, with a raster + spike
    % density plot for every direction around a polar plot of the tuning. The directions,
    % speeds and jumps that were ran are read from the file. If there is more than one
    % speed and/or jump, each combination has its own color.
    %
    % Inputs:
    %   - nevpath:  (char) full filepath to the Ripple file, with or without .nev
    %   - channel:  (optional, default = 1) electrode channel
    %   - sortcode: (optional, default = []) sort code(s) to plot. [] = every sorted unit
    %               on the channel, or all of the unsorted spikes (0) if nothing is sorted
    %
    % Optional Parameters (name-value pairs, times in ms from pursuit target onset):
    %   - 'XLIM':        window to plot (default = [-100 1600])
    %   - 'FR_WINDOW':   window for direction tuning (default = [110 1100])
    %   - 'COLOR_BY':    task setting(s) to split into colors
    %                    (default = {'pursuitSpeed','jump'}). '' = everything together
    %   - 'SIGMA':       smoothing of the spike density in ms (default = 10)
    %   - 'EXTRA_LINES': times of extra dashed vertical lines (default = none)
    %   - 'SAME_YLIM':   same y-axis for every direction (default = true)
    %   - 'FIG_PATH':    folder to save .png figures in. If empty (default), not saved
    %
    % Output (optional):
    %   - stats: one element per sort code, with the direction tuning
    %
    % Example usage:
    %   qa_pursKKN_2026('/Users/kendranoneman/Data/kendra_scrappy_0184/kendra_scrappy_0184a_purs1.nev')
    %   qa_pursKKN_2026(nevpath, 1, 2, 'XLIM', [-100 500], 'FR_WINDOW', [50 250])
    %
    % Needs nevutils and helperfunctions on the path.
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

    p = inputParser;
    addRequired(p, 'nevpath', @(x) ischar(x) || isstring(x));
    addOptional(p, 'channel', 1, @isnumeric);
    addOptional(p, 'sortcode', [], @isnumeric);
    addParameter(p, 'XLIM', [-100 1600], @isnumeric);
    addParameter(p, 'FR_WINDOW', [110 1100], @isnumeric);
    addParameter(p, 'COLOR_BY', {'pursuitSpeed','jump'}, @(x) ischar(x) || iscell(x));
    addParameter(p, 'SIGMA', 10, @isnumeric);
    addParameter(p, 'EXTRA_LINES', [], @isnumeric);
    addParameter(p, 'SAME_YLIM', true, @islogical);
    addParameter(p, 'FIG_PATH', '', @(x) ischar(x) || isstring(x));
    parse(p, nevpath, varargin{:});
    opts = p.Results;
    FIG_PATH = char(opts.FIG_PATH);

    PURSUIT_TARG_ON = [31791 166]; % event code, and the one used in older recordings

    [trials, spks, sortcodes, session] = qa_loadTrials(nevpath, opts.channel, opts.sortcode);

    % Correct trials where the pursuit target came on
    good = arrayfun(@(t) t.correct && any(ismember(t.codes(:,1), PURSUIT_TARG_ON)), trials);
    trials = trials(good);
    if isempty(trials) || ~isfield(trials(1).params, 'angle')
        error('No correct pursuit trials found in %s', session);
    end
    targ_on = arrayfun(@(t) t.codes(find(ismember(t.codes(:,1), PURSUIT_TARG_ON), 1), 2), trials);
    angles = mod(arrayfun(@(t) t.params.angle(1), trials), 360);
    [groups, labels] = qa_groupTrials(trials, opts.COLOR_BY);
    fprintf('\n---- %s: %d correct trials, directions %s, %s ----\n', ...
        session, numel(trials), mat2str(unique(angles)), strjoin(labels, ' | '));

    if ~isempty(FIG_PATH) && ~exist(FIG_PATH, 'dir'), mkdir(FIG_PATH); end

    stats = struct('sortcode', {}, 'targ', {});
    for scode = sortcodes
        k = numel(stats) + 1;
        stats(k).sortcode = scode;
        stats(k).targ = qa_plotDirections(spks(spks(:,1) == scode, 2), targ_on, angles, groups, labels, ...
            'XLIM', opts.XLIM, 'FR_WINDOW', opts.FR_WINDOW, 'SIGMA', opts.SIGMA, ...
            'EXTRA_LINES', opts.EXTRA_LINES, 'SAME_YLIM', opts.SAME_YLIM, ...
            'XLABEL', 'Time from target onset (ms)', ...
            'TITLE', {sprintf('%s --- channel %d --- sort code %d', session, opts.channel, scode); 'Aligned to pursuit target onset'});
        if ~isempty(FIG_PATH)
            savebigPNG(gcf, fullfile(FIG_PATH, sprintf('%s_targOn_chan%03d_sort%d.png', session, opts.channel, scode)));
        end
    end
    if nargout == 0, clear stats; end
end
