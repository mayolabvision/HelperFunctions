function ia_rfMaps(data, varargin)
%IA_RFMAPS  RF map over time for every cluster and every set of stimulus settings.
%   ia_rfMaps('/path/to/tables/session-hash.mat', 'PROBE_INDEX', 1, 'FIG_PATH', '/path/to/figs')
%   ia_rfMaps(S, 'CLUSTER', 12)          % one cluster, shown on screen
%
%   Works for rfMapping_dots and rfMapping_movie, for Neuropixel, Plexon and FHC. The RF
%   mapping trials are found by their xml file name (tbl.xmlName), in any field of S.
%
%   SETTINGS: flashes are split by the settings in PARAMS below (dot color, size, duration,
%   grid, ...), as logged with each trial. So settings interleaved in one recording are
%   separated, and recordings with the same settings are combined. Each set of settings gets
%   its own folder, named after them:
%     FIG_PATH/<port>_<probe>/rfmp_heatmaps/<settings>/<probe>_clust0012_chan034.png
%   If any other task setting changed during the session, it is printed but not split on.
%
%   Each panel is the mean firing rate in one time window after flash onset. Windows that run
%   past the end of a trial are left out of the mean, since the table has no spikes there.
%
%   Options:
%     FIG_PATH     folder to save in. Empty (default) = show on screen
%     PROBE_INDEX  which probe (default 1)
%     CLUSTER      only this cluster_id
%     N_WORKERS    draw this many clusters at once (default 0 = one at a time)
%     JOB_ID, N_CHUNKS   only do chunk JOB_ID (from 0) of N_CHUNKS, for job arrays
%     NET_THRESH   only keep spikes with at least this NASNet value (default 0 = all)
%     SAVE_PDF     save .pdf instead of .png
%     IS_FHC       not needed anymore (found from the table)

    % Settings that make a different RF map. Names from the rfMapping xml files.
    PARAMS = {'rfColor','colorR','colorG','colorB','bgColor','rfDotRad','dotrad','frameCount', ...
        'isiFrames','interStimInterval','nStimPerFix','rfXpos','rfYpos','fixX','fixY'};

    p = inputParser;
    addRequired(p, 'data',  @(x) ischar(x) || isstruct(x));
    addParameter(p, 'FIG_PATH', [], @(x) ischar(x) || isempty(x));
    addParameter(p, 'PROBE_INDEX', 1, @isnumeric);
    addParameter(p, 'NET_THRESH', 0, @isnumeric);
    addParameter(p, 'JOB_ID', NaN, @isnumeric);
    addParameter(p, 'N_CHUNKS', NaN, @isnumeric);
    addParameter(p, 'CLUSTER', [], @isnumeric);
    addParameter(p, 'N_WORKERS', 0, @isnumeric);
    addParameter(p, 'IS_FHC', false, @islogical);
    addParameter(p, 'SAVE_PDF', false, @islogical);
    parse(p, data, varargin{:});
    opt = p.Results;

    if ischar(data)
        loaded = load(data, 'S');
        S = loaded.S;
        clear loaded
    else
        S = data;
    end

    %%%%%%%%%%%%%%%% Which clusters
    clusters = S.sorting([S.sorting.probe_index] == opt.PROBE_INDEX).clusters;
    n_all = numel(clusters.cluster_id);
    if ~isempty(opt.CLUSTER)
        ids = find(clusters.cluster_id == opt.CLUSTER);
        if isempty(ids), error('ia_rfMaps:noCluster', 'Probe %d has no cluster %d.', opt.PROBE_INDEX, opt.CLUSTER); end
    elseif ~isnan(opt.JOB_ID)
        ids = floor(opt.JOB_ID*n_all/opt.N_CHUNKS)+1 : floor((opt.JOB_ID+1)*n_all/opt.N_CHUNKS);
    else
        ids = 1:n_all;
    end
    ids = ids(:)';
    if isempty(ids), fprintf('No clusters to plot.\n'); return; end

    labels = cellstr(clusters.probe_label); probe_label = labels{1};
    ports = cellstr(clusters.hardware_config); port = ports{1};
    chans = nan(n_all,1);
    if ismember('best_channel', clusters.Properties.VariableNames), chans = clusters.best_channel; end

    %%%%%%%%%%%%%%%% Every flash, and every cluster's spikes
    [flashes, configs, trial_unit, spikes] = collect_flashes(S, clusters, ids, opt, PARAMS);
    if isempty(configs)
        fprintf('No RF mapping flashes found for probe %d.\n', opt.PROBE_INDEX);
        return;
    end
    fprintf('Probe %d: %d cluster(s), %d set(s) of RF mapping settings\n', opt.PROBE_INDEX, numel(ids), numel(configs));
    for c = 1:numel(configs)
        fprintf('   %s: %d flashes (%s)\n', configs(c).name, sum(flashes(:,5) == c), configs(c).text);
    end

    %%%%%%%%%%%%%%%% One figure per cluster and set of settings
    sess_name = char(S.sess_name);
    clear S data p
    opt.data = []; % so the table isn't copied to every worker

    jobs = cell(1, numel(ids));
    for k = 1:numel(ids)
        job = struct('clust', clusters.cluster_id(ids(k)), 'chan', chans(ids(k)), 'unit', NaN, 'spikes', spikes{k});
        if ismember('unit_id', clusters.Properties.VariableNames), job.unit = clusters.unit_id(ids(k)); end
        jobs{k} = job;
    end
    clear spikes

    for c = 1:numel(configs)
        configs(c).folder = '';
        if ~isempty(opt.FIG_PATH)
            configs(c).folder = fullfile(opt.FIG_PATH, [port '_' probe_label], 'rfmp_heatmaps', configs(c).name);
            if ~exist(configs(c).folder, 'dir'), mkdir(configs(c).folder); end
        end
    end

    n_workers = opt.N_WORKERS;
    if isempty(opt.FIG_PATH), n_workers = 0; end % figures on screen can't come from a worker
    failed = cell(1, numel(jobs));
    parfor (k = 1:numel(jobs), n_workers)
        try
            plot_cluster(jobs{k}, flashes, configs, trial_unit, sess_name, probe_label, opt);
        catch err
            failed{k} = sprintf('cluster %d: %s', jobs{k}.clust, err.message);
        end
    end

    failed = failed(~cellfun(@isempty, failed));
    if ~isempty(failed)
        error('ia_rfMaps:failed', '%d of %d clusters failed, first one: %s', numel(failed), numel(jobs), failed{1});
    end
    fprintf('Probe %d: RF maps done\n', opt.PROBE_INDEX);
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function [flashes, configs, trial_unit, spikes] = collect_flashes(S, clusters, ids, opt, PARAMS)
% flashes    : one row per complete flash, [trial, onset (ms), x (deg), y (deg), config, trial end (ms)]
% configs    : one per set of settings, with fields name, text and flash_ms
% trial_unit : unit_id of each trial (FHC), or NaN
% spikes     : {cluster} [trial, time (ms)] of every spike in those trials
prb_name = sprintf('spiketimes_%d', opt.PROBE_INDEX);
net_name = sprintf('netlabels_%d', opt.PROBE_INDEX);

flashes = {}; trial_unit = []; keys = {}; values = {}; rows = cell(0, numel(ids));
n_unsorted = 0; changed = {};
fields = fieldnames(S);
for f = 1:numel(fields)
    task = S.(fields{f});
    if ~isstruct(task) || ~isfield(task, 'tbl') || isempty(task.tbl), continue; end
    tbl = task.tbl;
    cols = tbl.Properties.VariableNames;
    if ~any(strcmp('xmlName', cols)), continue; end
    xml_names = cellstr(tbl.xmlName);
    is_rf = strncmp(xml_names, 'rfMapping', 9) & ~strncmp(cellstr(tbl.trialName), 'iti', 3);
    if ~any(is_rf), continue; end
    if ~all(ismember({'conditions','STIM_ON',prb_name}, cols))
        warning('ia_rfMaps:skipped', 'Skipping S.%s: its table has no flash positions, flash times or %s.', fields{f}, prb_name);
        continue;
    end

    unit = NaN;
    if isfield(task, 'unit_id'), unit = task.unit_id; end
    use_nets = opt.NET_THRESH > 0 && any(strcmp(net_name, cols));
    columns = spike_columns(clusters, ids, unit);

    first_block = []; field_keys = {}; field_start = numel(flashes);
    for r = find(is_rf(:))'
        [onsets, xy] = trial_flashes(tbl, r);
        if isempty(onsets), continue; end

        spks = trial_spikes(tbl.(prb_name), r);
        % Sorted recordings can be trimmed: a trial without a single spike on the whole probe
        % wasn't sorted. (An FHC unit really can be silent for a trial.)
        if isnan(unit) && all(cellfun(@isempty, spks)), n_unsorted = n_unsorted + 1; continue; end

        t = numel(trial_unit) + 1;
        trial_unit(t,1) = unit; %#ok<AGROW>
        for k = 1:numel(ids)
            if columns(k) == 0 || columns(k) > numel(spks), continue; end
            sp = double(spks{columns(k)}(:));
            if use_nets
                nets = trial_spikes(tbl.(net_name), r);
                sp = sp(nets{columns(k)}(:) >= opt.NET_THRESH);
            end
            rows{t,k} = [repmat(t, numel(sp), 1), sp];
        end

        block = tbl.params(r).block;
        if ~isstruct(block), block = struct(); end
        if isempty(first_block), first_block = block; end
        changed = [changed; changed_settings(first_block, block, PARAMS)]; %#ok<AGROW>

        [these_keys, these_values] = flash_settings(tbl.text{r}, block, PARAMS, size(xy,1));
        config = zeros(numel(onsets), 1);
        for u = unique(these_keys(:))'
            full_key = [xml_names{r} '|' u{1}];
            i = find(strcmp(full_key, field_keys), 1);
            if isempty(i)
                field_keys{end+1} = full_key; %#ok<AGROW>
                i = numel(field_keys);
                v = these_values{find(strcmp(u{1}, these_keys), 1)};
                v.xml = xml_names{r};
                field_values{i} = v; %#ok<AGROW>
            end
            config(strcmp(u{1}, these_keys)) = i;
        end
        flashes{end+1} = [repmat(t, numel(onsets), 1), onsets, xy, config, repmat(trial_end(tbl, r), numel(onsets), 1)]; %#ok<AGROW>
    end
    if isempty(field_keys), continue; end

    % Match this field's settings to the ones already found. rfMapping_dots only logs the grid
    % through the positions shown, so the grid is compared too.
    these = vertcat(flashes{field_start+1:end});
    new_config = zeros(numel(field_keys), 1);
    for i = 1:numel(field_keys)
        xy = these(these(:,5) == i, 3:4);
        field_values{i}.xvals = unique(xy(:,1))';
        field_values{i}.yvals = unique(xy(:,2))';
        full_key = field_keys{i};
        if isempty(field_values{i}.rfXpos)
            full_key = [full_key '|' mat2str(field_values{i}.xvals) mat2str(field_values{i}.yvals)]; %#ok<AGROW>
        end
        c = find(strcmp(full_key, keys), 1);
        if isempty(c)
            keys{end+1} = full_key; %#ok<AGROW>
            c = numel(keys);
            v = field_values{i};
            v.deg_params = tbl_block(tbl, find(is_rf, 1));
            v.rate = field_rate(tbl, find(is_rf(:))');
            values{c} = v; %#ok<AGROW>
        end
        new_config(i) = c;
    end
    these(:,5) = new_config(these(:,5));
    flashes = [flashes(1:field_start), {these}];
    clear field_values
end

flashes = vertcat(flashes{:});
if isempty(flashes), flashes = zeros(0,6); end
if n_unsorted > 0
    fprintf('Left out %d RF mapping trial(s) with no spikes on the whole probe (not sorted)\n', n_unsorted);
end
changed = unique(changed);
if ~isempty(changed)
    fprintf('Other settings that changed between RF mapping trials (not split on): %s\n', strjoin(changed(:)', ', '));
end

spikes = cell(1, numel(ids));
for k = 1:numel(ids)
    spikes{k} = zeros(0,2);
    if ~isempty(rows), spikes{k} = vertcat(spikes{k}, rows{:,k}); end
end

configs = struct('name', {}, 'text', {}, 'flash_ms', {});
for c = 1:numel(values)
    configs(c) = describe_config(values{c});
end
% Two sets can have the same short name (say, same size grid in another place)
names = {configs.name};
for c = 1:numel(configs)
    same = find(strcmp(names, names{c}));
    if numel(same) > 1, configs(c).name = sprintf('%s_set%d', names{c}, find(same == c)); end
end
end

function columns = spike_columns(clusters, ids, unit)
% Where each cluster's spikes are in a trial. 0 = this cluster wasn't recorded here
if isnan(unit)
    columns = clusters.cluster_id(ids) + 1;
else % FHC: one unit per file, with a column for each sort code
    columns = clusters.sort_code(ids) + 1;
    columns(clusters.unit_id(ids) ~= unit) = 0;
end
end

function spks = trial_spikes(col, r)
% One trial's spike times, one cell per cluster
spks = col(r,:);
if numel(spks) == 1 && iscell(spks{1}), spks = spks{1}; end
end

function t_end = trial_end(tbl, r)
t_end = Inf;
if ismember('END_TRIAL', tbl.Properties.VariableNames)
    x = tbl.END_TRIAL(r);
    if iscell(x), x = x{1}; end
    if ~isempty(x) && ~isnan(x(1)), t_end = x(1); end
end
end

function [onsets, xy] = trial_flashes(tbl, r)
% Onset (ms) and position (deg) of one trial's flashes. The table only has complete flashes.
onsets = []; xy = [];
pos = tbl.conditions{r};
on = tbl.STIM_ON(r,:);
if iscell(on), on = on{1}; end
if ~iscell(pos) || isempty(pos) || isempty(on), return; end
xy = cell2mat(pos(:));
on = double(on(:));
n = min(numel(on), size(xy,1));
onsets = on(1:n);
xy = round(xy(1:n,:), 4);
keep = ~isnan(onsets) & all(~isnan(xy), 2);
onsets = onsets(keep); xy = xy(keep,:);
end

function [keys, values] = flash_settings(text, block, PARAMS, n)
% Settings of each of a trial's n flashes, from the text the task sent during the trial (so
% interleaved settings are right), or else from the block's settings. rfMapping_dots sends its
% settings once per dot, so they can differ within a trial; a movie has one set.
n_dots = numel(regexp(text, '(?:^|;)\s*xpos=', 'start'));
found = cell(1, numel(PARAMS)); per_flash = false;
for i = 1:numel(PARAMS)
    tok = regexp(text, ['(?:^|;)\s*' PARAMS{i} '=([^;]*)'], 'tokens');
    tok = cellfun(@(q) to_number(q{1}), tok, 'uni', 0);
    if isempty(tok)
        tok = {[]};
        if isfield(block, PARAMS{i}), tok = {to_number(block.(PARAMS{i}))}; end
    elseif numel(tok) == n_dots && n_dots >= n && ~all(cellfun(@(q) isequal(q, tok{1}), tok))
        per_flash = true;
    else
        tok = tok(end);
    end
    found{i} = tok;
end
n_sets = 1;
if per_flash, n_sets = n; end
keys = cell(1, n_sets); values = cell(1, n_sets);
for j = 1:n_sets
    v = struct();
    for i = 1:numel(PARAMS)
        v.(PARAMS{i}) = found{i}{min(j, numel(found{i}))};
    end
    values{j} = v;
    keys{j} = strjoin(cellfun(@(q) sprintf('%g ', v.(q)), PARAMS, 'uni', 0), '|');
end
if ~per_flash, keys = repmat(keys, 1, n); values = repmat(values, 1, n); end
end

function x = to_number(x)
if ischar(x), x = sscanf(regexprep(x, '[\[\],;]', ' '), '%f'); end
x = double(x(:)');
end

function names = changed_settings(a, b, PARAMS)
names = {};
if isequal(a, b), return; end
shared = setdiff(intersect(fieldnames(a), fieldnames(b)), PARAMS);
names = shared(~cellfun(@(q) isequal(a.(q), b.(q)), shared));
names = names(:);
end

function block = tbl_block(tbl, r)
block = tbl.params(r).block;
if ~isstruct(block), block = struct(); end
end

function rate = field_rate(tbl, trials)
% Screen refresh rate: measured by the task (movies), or from the settings
rate = 120;
block = tbl_block(tbl, trials(1));
if isfield(block, 'displayHz') && ~isempty(block.displayHz), rate = block.displayHz(1); end
for r = trials
    tok = regexp(tbl.text{r}, 'rfFrameRate=([\d.]+)', 'tokens', 'once');
    if ~isempty(tok), rate = str2double(tok{1}); return; end
end
end

function config = describe_config(v)
% Short name (for the folder) and description (for the figure title) of a set of settings
first = @(x) x(1:min(1,end));
dot = v.rfColor; rad = first(v.rfDotRad);
if isempty(dot), dot = [first(v.colorR) first(v.colorG) first(v.colorB)]; end
if isempty(rad), rad = first(v.dotrad); end
bg = v.bgColor;
if isempty(bg), bg = [0 0 0]; end

parts = {v.xml, sprintf('%dx%dgrid', numel(v.xvals), numel(v.yvals)), sprintf('%s-on-%s', color_name(dot), color_name(bg))};
text = {sprintf('%d x %d grid', numel(v.xvals), numel(v.yvals)), sprintf('%s on %s', color_name(dot), color_name(bg))};
if ~isempty(rad)
    parts{end+1} = sprintf('rad%g', rad);
    if isfield(v.deg_params, 'screenDistance') && isfield(v.deg_params, 'pixPerCM')
        text{end+1} = sprintf('radius %.1f deg', pix2deg(rad, v.deg_params.screenDistance, v.deg_params.pixPerCM));
    else
        text{end+1} = sprintf('radius %g pix', rad);
    end
end
flash_ms = [];
if ~isempty(v.frameCount)
    flash_ms = v.frameCount(1)*1000/v.rate;
    parts{end+1} = sprintf('%gfr', v.frameCount(1));
    text{end+1} = sprintf('%.1f ms flashes', flash_ms);
end
if ~isempty(v.isiFrames) && v.isiFrames(1) > 0
    parts{end+1} = sprintf('%gfrGap', v.isiFrames(1));
    text{end+1} = sprintf('%.1f ms gap', v.isiFrames(1)*1000/v.rate);
elseif ~isempty(v.interStimInterval) && v.interStimInterval(1) > 0
    parts{end+1} = sprintf('%gmsGap', v.interStimInterval(1));
    text{end+1} = sprintf('%g ms gap', v.interStimInterval(1));
end
fix = [first(v.fixX) first(v.fixY)];
if any(fix ~= 0)
    parts{end+1} = ['fix' strjoin(arrayfun(@(q) sprintf('%g', q), fix, 'uni', 0), 'x')];
    text{end+1} = sprintf('fixation at %s pix', mat2str(fix));
end
config = struct('name', strjoin(parts, '_'), 'text', strjoin(text, ', '), 'flash_ms', flash_ms);
end

function name = color_name(c)
c = c(:)';
if isempty(c), name = 'dot';
elseif all(c == 0), name = 'black';
elseif all(c == 255), name = 'white';
elseif all(c == c(1)), name = sprintf('gray%g', c(1));
else, name = ['rgb' strjoin(arrayfun(@(q) sprintf('%g', q), c, 'uni', 0), '-')];
end
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function plot_cluster(job, flashes, configs, trial_unit, sess_name, probe_label, opt)
bin_edges = arrayfun(@(b) [b, b+50], (0:23)*10, 'uni', 0); % ms after flash onset
mine = true(size(flashes,1), 1);
if ~isnan(job.unit) && ~all(isnan(trial_unit)), mine = trial_unit(flashes(:,1)) == job.unit; end

for c = 1:numel(configs)
    these = flashes(mine & flashes(:,5) == c, :);
    if isempty(these), continue; end % this FHC unit wasn't recorded with these settings
    [frs, xvals, yvals, n_repeats] = rf_rates(these, job.spikes, bin_edges);
    if numel(xvals) < 2 || numel(yvals) < 2
        fprintf('%s: needs at least 2 x and 2 y positions for a map, skipped\n', configs(c).name);
        continue;
    end

    saving = ~isempty(configs(c).folder);
    if saving, fig = figure('Visible', 'off'); else, fig = figure; end
    set(fig, 'Position', [100 100 1800 900]);
    tl = heatMap_rfOverTime(frs, 'BIN_EDGES', bin_edges, 'X_VALS', xvals, 'Y_VALS', yvals, 'PROBE_DUR', configs(c).flash_ms);
    title(tl, {sprintf('%s --- %s --- cluster %d (channel %d)', sess_name, probe_label, job.clust, job.chan); configs(c).text}, ...
        'fontsize', 16, 'interpreter', 'none')
    annotation('textbox', [0.77 0.89 0.2 0.1], 'String', sprintf('N = %d repeats', n_repeats), ...
        'FontSize', 14, 'EdgeColor', 'none', 'HorizontalAlignment', 'right');

    if saving
        file = fullfile(configs(c).folder, sprintf('%s_clust%04d_chan%03d', probe_label, job.clust, job.chan));
        if opt.SAVE_PDF
            savebigPDF(fig, [file '.pdf']);
        else
            print(fig, [file '.png'], '-dpng', '-r200');
        end
        if isgraphics(fig), close(fig); end
    end
end
end

function [frs, xvals, yvals, n_repeats] = rf_rates(flashes, spikes, bin_edges)
% Mean firing rate (Hz) at each position [y, x, time window]
TRIAL_MS = 1e7; % put all trials on one clock, far enough apart that they can't overlap
onsets = flashes(:,1)*TRIAL_MS + flashes(:,2);
trial_ends = flashes(:,1)*TRIAL_MS + flashes(:,6);

[xvals, ~, xi] = unique(flashes(:,3)); xvals = xvals';
[yvals, ~, yi] = unique(flashes(:,4)); yvals = yvals';
sz = [numel(yvals) numel(xvals)];
n_repeats = accumarray([yi xi], 1, sz);
n_repeats = min(n_repeats(:));

% Number of spikes at or before any time
[times, ~, j] = unique(spikes(:,1)*TRIAL_MS + spikes(:,2));
total = 0;
if ~isempty(times), total = [0; cumsum(accumarray(j(:), 1))]; end
spikes_until = @(t) total(discretize(t, [-Inf; times(:); Inf]));

frs = nan([sz numel(bin_edges)]);
for b = 1:numel(bin_edges)
    w = bin_edges{b};
    ok = onsets + w(2) <= trial_ends;
    if ~any(ok), continue; end
    n = spikes_until(onsets(ok) + w(2)) - spikes_until(onsets(ok) + w(1)); % (start, end]
    frs(:,:,b) = accumarray([yi(ok) xi(ok)], n(:)*1000/(w(2)-w(1)), sz, @mean, NaN);
end
end
