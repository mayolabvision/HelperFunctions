function qa_rfMapKKN_2026(nevpath, varargin)
    % qa_rfMapKKN_2026: quick RF map over time, straight from the Ripple files.
    %
    % Makes the same figure as ia_rfMaps (one heatmap per time window after flash
    % onset), but from a raw .nev file instead of the processed table, so it can be
    % ran on the data computer right after a recording. One figure per sort code.
    %
    % Works for both RF mapping tasks:
    %   - rfMapping_movie : flash order comes from the movie parameters, flash times from
    %                       the photodiode in the .ns5 (if there is no .ns5, from the
    %                       movie start code and the frame rate)
    %   - rfMapping_dots  : flash times from STIM_ON, positions from the trial text
    %
    % Inputs:
    %   - nevpath:  (char) full filepath to the Ripple files, with or without .nev
    %   - channel:  (optional, default = 1) electrode channel
    %   - sortcode: (optional, default = []) sort code(s) to plot. [] = every sorted unit
    %               on the channel, or all of the unsorted spikes (0) if nothing is sorted
    %
    % Optional Parameters (name-value pairs):
    %   - 'FIRST_BIN', 'BIN_WIDTH', 'BIN_STEP', 'N_BINS': time windows in ms after flash
    %               onset (default = 0, 50, 10, 24, same as ia_rfMaps)
    %   - 'FIG_PATH':   folder to save .png figures in. If empty (default), not saved
    %   - 'DIODE_CHAN': label of the photodiode channel in the .ns5 (default = '10243')
    %
    % Example usage:
    %   qa_rfMapKKN_2026('/Users/kendranoneman/Data/kendra_scrappy_0184/kendra_scrappy_0184c_rfmp1.nev')
    %   qa_rfMapKKN_2026(nevpath, 1, 2)                        % only sort code 2
    %   qa_rfMapKKN_2026(nevpath, 1, [], 'FIG_PATH', figpath)  % save every unit
    %
    % Needs nevutils and helperfunctions (plotting, utils) on the path.
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

    p = inputParser;
    addRequired(p, 'nevpath', @(x) ischar(x) || isstring(x));
    addOptional(p, 'channel', 1, @isnumeric);
    addOptional(p, 'sortcode', [], @isnumeric);
    addParameter(p, 'FIRST_BIN', 0, @isnumeric);
    addParameter(p, 'BIN_WIDTH', 50, @isnumeric);
    addParameter(p, 'BIN_STEP', 10, @isnumeric);
    addParameter(p, 'N_BINS', 24, @isnumeric);
    addParameter(p, 'FIG_PATH', '', @(x) ischar(x) || isstring(x));
    addParameter(p, 'DIODE_CHAN', '10243', @ischar);
    parse(p, nevpath, varargin{:});
    channel = p.Results.channel;
    sortcodes = p.Results.sortcode;
    FIG_PATH = char(p.Results.FIG_PATH);

    [folder, session] = fileparts(char(nevpath));
    nevfile = fullfile(folder, [session '.nev']);
    ns5file = fullfile(folder, [session '.ns5']);
    if ~exist(nevfile, 'file'), error('File not found: %s', nevfile); end

    bin_starts = p.Results.FIRST_BIN + (0:p.Results.N_BINS-1)*p.Results.BIN_STEP;
    bin_edges = arrayfun(@(b) [b, b + p.Results.BIN_WIDTH], bin_starts, 'uni', 0);

    %%%%%%%%%%%%%%%% Read the spikes and codes
    if exist('readNEV', 'file') == 3 % compiled version, much faster
        nev = readNEV(nevfile);
    else
        nev = read_nev(nevfile);
    end

    spks = nev(nev(:,1) == channel, 2:3); % [sort code, time (s)]
    if isempty(spks)
        found = unique(nev(nev(:,1) > 0 & nev(:,1) <= 512, 1));
        error('No spikes on channel %d. Channels with spikes: %s', channel, mat2str(found'));
    end
    codes_found = unique(spks(:,1))';
    if isempty(sortcodes)
        sortcodes = codes_found(codes_found > 0 & codes_found < 255); % 255 = noise
        if isempty(sortcodes), sortcodes = 0; end
    end

    %%%%%%%%%%%%%%%% Find every flash
    dat = split_trials(nev(nev(:,1) == 0, 1:3));
    if any(arrayfun(@(d) contains(d.text, 'rfFramesShown='), dat))
        flashes = find_movie_flashes(dat, ns5file, p.Results.DIODE_CHAN);
    else
        flashes = find_dot_flashes(dat);
    end
    if isempty(flashes)
        error('No RF mapping flashes found in %s', nevfile);
    end

    [xvals, ~, xi] = unique(flashes(:,2)); xvals = xvals';
    [yvals, ~, yi] = unique(flashes(:,3)); yvals = yvals';
    n_repeats = accumarray([yi xi], 1);
    fprintf('\n---- %s: %d flashes, %d x %d positions, %d-%d repeats each ----\n', ...
        session, size(flashes,1), numel(xvals), numel(yvals), min(n_repeats(:)), max(n_repeats(:)));

    block = dat(1).params.block;
    display_hz = 120;
    if isfield(block, 'displayHz'), display_hz = block.displayHz; end
    flash_dur = block.frameCount*(1000/display_hz);
    bg_text = '';
    if isequal(block.bgColor, [0 0 0])
        bg_text = 'black bg';
    elseif isequal(block.bgColor, [255 255 255])
        bg_text = 'white bg';
    end

    %%%%%%%%%%%%%%%% One figure per sort code
    if ~isempty(FIG_PATH) && ~exist(FIG_PATH, 'dir'), mkdir(FIG_PATH); end

    for scode = sortcodes(:)'
        spk_times = spks(spks(:,1) == scode, 2);
        if isempty(spk_times)
            fprintf('No spikes with sort code %d on channel %d. Sort codes found: %s\n', scode, channel, mat2str(codes_found));
            continue
        end

        frs = zeros(numel(yvals), numel(xvals), numel(bin_edges));
        for b = 1:numel(bin_edges)
            hz = count_spikes(spk_times, flashes(:,1), bin_edges{b}/1000)*(1000/p.Results.BIN_WIDTH);
            frs(:,:,b) = accumarray([yi xi], hz, [numel(yvals) numel(xvals)], @mean, NaN);
        end

        fig = figure;
        fig.Position = [100 100 1800 900];
        tl = heatMap_rfOverTime(frs, 'BIN_EDGES', bin_edges, 'X_VALS', xvals, 'Y_VALS', yvals, 'PROBE_DUR', flash_dur);

        title(tl, {sprintf('%s --- channel %d --- sort code %d', session, channel, scode); ''}, ...
            'fontsize', 16, 'interpreter', 'none')

        annotation('textbox', [0.77 0.89 0.2 0.1], ... % [x y w h] in normalized figure units
                   'String', sprintf('N = %d repeats\n%s', min(n_repeats(:)), bg_text), ...
                   'FontSize', 14, 'EdgeColor', 'none', 'HorizontalAlignment', 'right');
        drawnow

        if ~isempty(FIG_PATH)
            savebigPNG(fig, fullfile(FIG_PATH, sprintf('%s_rfMap_chan%03d_sort%d.png', session, channel, scode)));
        end
        fprintf('---- channel %d, sort code %d: %d spikes ----\n', channel, scode, numel(spk_times));
    end
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function n = count_spikes(spk_times, onsets, win)
% Number of spikes in (onset+win(1), onset+win(2)] for each onset (all in s)
edges = [-Inf; unique(spk_times); Inf];
n = discretize(onsets + win(2), edges) - discretize(onsets + win(1), edges);
end

function dat = split_trials(dig)
% One element per trial (START_TRIAL = 1 to END_TRIAL = 255), with the same fields as
% format_datTrials that rfMovieFlashesFromDat needs. Task parameters are sent as text
% before the first trial, and again between trials if the task is restarted.
get_text = @(d) char(d(d(:,2) >= 256 & d(:,2) < 512, 2) - 256)';

starts = find(dig(:,2) == 1);
if isempty(starts), error('No trials found in this file'); end
dat = struct('text',{},'trialcodes',{},'time',{},'result',{},'params',{},'diode',{});
params = []; last_stop = 0;
for s = 1:numel(starts)
    next_start = size(dig,1) + 1;
    if s < numel(starts), next_start = starts(s+1); end
    stop = starts(s) - 1 + find(dig(starts(s):next_start-1, 2) == 255, 1);

    sent = struct('text', get_text(dig(last_stop+1:starts(s)-1, :)));
    if contains(sent.text, 'frameCount=')
        sent = getDatParams(sent);
        params = sent.params.trial;
    end
    if isempty(stop), last_stop = next_start - 1; continue; end % trial never ended
    last_stop = stop;
    if isempty(params)
        error('No RF mapping settings found before the first trial. Is this an RF mapping file, and was the recording started before the task?');
    end

    trl = dig(starts(s):stop, :);
    t = numel(dat) + 1;
    dat(t).text = get_text(trl);
    dat(t).trialcodes = trl(trl(:,2) < 256, :);
    dat(t).time = [trl(1,3) trl(end,3)];
    dat(t).result = trl(find(trl(:,2) >= 150 & trl(:,2) <= 158, 1), 2);
    dat(t).params.block = params;
end
if isempty(dat), error('No complete trials found in this file'); end
end

function flashes = find_movie_flashes(dat, ns5file, diode_label)
% [onset (s), x (deg), y (deg)] of every complete flash in the rfMapping_movie task
if exist(ns5file, 'file')
    dat = add_diode(dat, ns5file, diode_label);
else
    fprintf('No .ns5 found, so flash times are from the movie start code and frame rate\n');
end
[F, info] = rfMovieFlashesFromDat(dat, 'DIODE_FS', 30000);
if height(F) == 0, flashes = []; return; end

timing = {info.timing};
timing = timing(~strcmp(timing, 'none'));
fprintf('%d of %d movies timed with the photodiode\n', sum(strncmp(timing, 'diode', 5)), numel(timing));
% Movies cut short by a fixation break always run a frame past rfFramesShown, so only
% report timing problems on completed trials
completed = arrayfun(@(d) isequal(d.result, 150), dat);
notes = {info(completed).note};
notes = notes(~cellfun(@isempty, notes));
if ~isempty(notes), fprintf('%d completed movies have a timing problem, first one: %s\n', numel(notes), notes{1}); end

trial_starts = arrayfun(@(d) d.time(1), dat);
trial_starts = trial_starts(:);
flashes = [trial_starts(F.trial) + F.onset/1000, F.xDeg, F.yDeg];
flashes = flashes(F.complete, :);
end

function flashes = find_dot_flashes(dat)
% [onset (s), x (deg), y (deg)] of every complete flash in the rfMapping_dots task
flashes = [];
for t = 1:numel(dat)
    codes = dat(t).trialcodes;
    onsets = codes(codes(:,2) == 10, 3); % STIM_ON
    if ~any(codes(:,2) == 150), onsets = onsets(1:end-1); end % not CORRECT: last flash was cut short

    xpos = cellfun(@(q) str2double(q{1}), regexp(dat(t).text, 'xpos=([-0-9.]+)', 'tokens'))';
    ypos = cellfun(@(q) str2double(q{1}), regexp(dat(t).text, 'ypos=([-0-9.]+)', 'tokens'))';
    n = min([numel(onsets) numel(xpos) numel(ypos)]);
    if n == 0, continue; end

    block = dat(t).params.block;
    flashes = [flashes; onsets(1:n), pix2deg([xpos(1:n) ypos(1:n)], block.screenDistance, block.pixPerCM)]; %#ok<AGROW>
end
end

function dat = add_diode(dat, ns5file, diode_label)
% Photodiode trace (30 kHz) of each trial. Only reads the trials, not the whole file.
hdr = read_nsx(ns5file, 'readdata', false);
hdr = hdr.hdr;
row = find(strcmp(hdr.label, diode_label));
if isempty(row)
    fprintf('No photodiode channel %s in the .ns5, so flash times are from the movie start code and frame rate\n', diode_label);
    return
end
n_chans = double(hdr.nChans);
blocks = double(hdr.timeStamps); % start and end sample; more than one column if paused
n_samps = diff(blocks, 1, 1);

fh = fopen(ns5file, 'rb');
closer = onCleanup(@() fclose(fh));
fseek(fh, 10, -1);
header_bytes = double(fread(fh, 1, 'uint32'));
for t = 1:numel(dat)
    first = round(dat(t).time(1)*30000);
    n = round(diff(dat(t).time)*30000) + 1;
    b = find(first >= blocks(1,:) & first < blocks(2,:), 1, 'last');
    if isempty(b), continue; end
    n = min(n, blocks(2,b) - first);
    data_start = header_bytes + 9*b + 2*n_chans*sum(n_samps(1:b-1)); % 9-byte header per block
    fseek(fh, data_start + 2*n_chans*(first - blocks(1,b)), -1);
    x = fread(fh, [n_chans n], '*int16');
    dat(t).diode = double(x(row,:));
end
end
