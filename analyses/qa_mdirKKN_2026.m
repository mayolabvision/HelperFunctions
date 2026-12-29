function stats = qa_mdirKKN_2026(nevpath, varargin)
    % qa_mdirKKN_2026: quick look at direction tuning in the memory-guided saccade task
    % (dirmem), straight from the .nev file.
    %
    % Two figures per sort code, aligned to target onset and to the saccade. Each has a
    % raster + spike density plot for every direction, around a polar plot of the tuning.
    % The directions and distances that were ran are read from the file. If there is more
    % than one distance, each one has its own color.
    %
    % Inputs:
    %   - nevpath:  (char) full filepath to the Ripple file, with or without .nev
    %   - channel:  (optional, default = 1) electrode channel
    %   - sortcode: (optional, default = []) sort code(s) to plot. [] = every sorted unit
    %               on the channel, or all of the unsorted spikes (0) if nothing is sorted
    %
    % Optional Parameters (name-value pairs, times in ms):
    %   - 'TARG_XLIM':   window to plot around target onset (default = [-300 500])
    %   - 'SACC_XLIM':   window to plot around the saccade (default = [-300 500])
    %   - 'TARG_WINDOW': window for visual tuning, from target onset (default = [50 150])
    %   - 'SACC_WINDOW': window for saccade tuning, from the saccade (default = [-50 50])
    %   - 'COLOR_BY':    task setting(s) to split into colors (default = 'distance').
    %                    '' = everything together
    %   - 'SIGMA':       smoothing of the spike density in ms (default = 10)
    %   - 'EXTRA_LINES': times of extra dashed vertical lines (default = none)
    %   - 'SAME_YLIM':   same y-axis for every direction (default = true)
    %   - 'FIG_PATH':    folder to save .png figures in. If empty (default), not saved
    %
    % Output (optional):
    %   - stats: one element per sort code: tuning for each alignment (.targ and .sacc),
    %            visuomotor index (.vmi, 1 = visual, -1 = motor), sustained-transient
    %            index (.sti, positive = transient) and baseline rate (.base_fr, Hz)
    %
    % Example usage:
    %   qa_mdirKKN_2026('/Users/kendranoneman/Data/kendra_scrappy_0184/kendra_scrappy_0184c_mdir1.nev')
    %   qa_mdirKKN_2026(nevpath, 1, 2, 'SACC_XLIM', [-200 300], 'SACC_WINDOW', [-100 0])
    %
    % Needs nevutils and helperfunctions on the path.
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

    p = inputParser;
    addRequired(p, 'nevpath', @(x) ischar(x) || isstring(x));
    addOptional(p, 'channel', 1, @isnumeric);
    addOptional(p, 'sortcode', [], @isnumeric);
    addParameter(p, 'TARG_XLIM', [-300 500], @isnumeric);
    addParameter(p, 'SACC_XLIM', [-300 500], @isnumeric);
    addParameter(p, 'TARG_WINDOW', [50 150], @isnumeric);
    addParameter(p, 'SACC_WINDOW', [-50 50], @isnumeric);
    addParameter(p, 'COLOR_BY', 'distance', @(x) ischar(x) || iscell(x));
    addParameter(p, 'SIGMA', 10, @isnumeric);
    addParameter(p, 'EXTRA_LINES', [], @isnumeric);
    addParameter(p, 'SAME_YLIM', true, @islogical);
    addParameter(p, 'FIG_PATH', '', @(x) ischar(x) || isstring(x));
    parse(p, nevpath, varargin{:});
    opts = p.Results;
    FIG_PATH = char(opts.FIG_PATH);

    TARG_ON = 70; SACCADE = 141; % event codes

    [trials, spks, sortcodes, session] = qa_loadTrials(nevpath, opts.channel, opts.sortcode);

    % Correct trials that have both events
    first_time = @(t, code) t.codes(find(t.codes(:,1) == code, 1), 2);
    good = arrayfun(@(t) t.correct && any(t.codes(:,1) == TARG_ON) && any(t.codes(:,1) == SACCADE), trials);
    trials = trials(good);
    if isempty(trials) || ~isfield(trials(1).params, 'angle')
        error('No correct dirmem trials found in %s', session);
    end
    targ_on = arrayfun(@(t) first_time(t, TARG_ON), trials);
    saccade = arrayfun(@(t) first_time(t, SACCADE), trials);
    angles = mod(arrayfun(@(t) t.params.angle(1), trials), 360);
    [groups, labels] = qa_groupTrials(trials, opts.COLOR_BY);
    fprintf('\n---- %s: %d correct trials, directions %s, %s ----\n', ...
        session, numel(trials), mat2str(unique(angles)), strjoin(labels, ' | '));

    if ~isempty(FIG_PATH) && ~exist(FIG_PATH, 'dir'), mkdir(FIG_PATH); end
    shared = {'SIGMA', opts.SIGMA, 'EXTRA_LINES', opts.EXTRA_LINES, 'SAME_YLIM', opts.SAME_YLIM};

    stats = struct('sortcode', {}, 'targ', {}, 'sacc', {}, 'vmi', {}, 'sti', {}, 'base_fr', {});
    for scode = sortcodes
        spk_times = spks(spks(:,1) == scode, 2);
        unit_name = sprintf('%s --- channel %d --- sort code %d', session, opts.channel, scode);

        % Rates over all trials
        visual = mean(count_spikes(spk_times, targ_on, opts.TARG_WINDOW))/diff(opts.TARG_WINDOW)*1000;
        motor = mean(count_spikes(spk_times, saccade, opts.SACC_WINDOW))/diff(opts.SACC_WINDOW)*1000;
        k = numel(stats) + 1;
        stats(k).sortcode = scode;
        stats(k).vmi = (visual - motor)/(visual + motor);
        stats(k).sti = sustained_transient_index(spk_times, targ_on, opts.SIGMA);
        stats(k).base_fr = mean(count_spikes(spk_times, targ_on, [-100 0]))*10;

        stats(k).targ = qa_plotDirections(spk_times, targ_on, angles, groups, labels, shared{:}, ...
            'XLIM', opts.TARG_XLIM, 'FR_WINDOW', opts.TARG_WINDOW, 'XLABEL', 'Time from target onset (ms)', ...
            'TITLE', {unit_name; sprintf('Aligned to target onset   (VMI: %.2f, STI: %.2f)', stats(k).vmi, stats(k).sti)});
        save_figure(FIG_PATH, sprintf('%s_targOn_chan%03d_sort%d.png', session, opts.channel, scode));

        stats(k).sacc = qa_plotDirections(spk_times, saccade, angles, groups, labels, shared{:}, ...
            'XLIM', opts.SACC_XLIM, 'FR_WINDOW', opts.SACC_WINDOW, 'XLABEL', 'Time from saccade (ms)', ...
            'TITLE', {unit_name; sprintf('Aligned to saccade   (VMI: %.2f, STI: %.2f)', stats(k).vmi, stats(k).sti)});
        save_figure(FIG_PATH, sprintf('%s_saccade_chan%03d_sort%d.png', session, opts.channel, scode));
    end
    if nargout == 0, clear stats; end
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function n = count_spikes(spk_times, align_times, window)
% Spikes in the window (ms) of each trial
n = arrayfun(@(t) sum(spk_times >= t + window(1)/1000 & spk_times < t + window(2)/1000), align_times);
end

function sti = sustained_transient_index(spk_times, targ_on, sigma)
% White & Munoz 2009: spikes 0-50 ms (transient) vs. 50-100 ms (sustained) after the visual
% response is halfway from baseline (100 ms before target onset) to its peak, which is
% looked for 50-150 ms after target onset. NaN if there is no visual response.
t_ms = -200:300;
rate = zeros(size(t_ms));
for t = 1:numel(targ_on)
    rate = rate + histc_ms(spk_times, targ_on(t), t_ms);
end
kernel = exp(-0.5*((-4*sigma:4*sigma)/sigma).^2);
rate = conv(rate, kernel, 'same');

in_peak = find(t_ms >= 50 & t_ms <= 150);
[peak, i] = max(rate(in_peak));
i = in_peak(i);
halfway = (peak + mean(rate(t_ms >= -100 & t_ms < 0)))/2;
half = t_ms(find(t_ms >= 0 & t_ms <= t_ms(i) & rate < halfway, 1, 'last'));
if isempty(half) || peak <= halfway, sti = NaN; return; end
transient = sum(count_spikes(spk_times, targ_on, half + [0 50]));
sustained = sum(count_spikes(spk_times, targ_on, half + [50 100]));
sti = (transient - sustained)/(transient + sustained);
end

function n = histc_ms(spk_times, t0, t_ms)
idx = round((spk_times - t0)*1000) - t_ms(1) + 1;
idx = idx(idx >= 1 & idx <= numel(t_ms));
n = accumarray(idx(:), 1, [numel(t_ms) 1])';
end

function save_figure(folder, name)
if ~isempty(folder), savebigPNG(gcf, fullfile(folder, name)); end
end
