function ia_taskPlots(data, varargin)
%IA_TASKPLOTS  Make each task's plots, for every cluster on every probe.
%   ia_taskPlots('/path/to/tables/session-hash.mat', 'FIG_PATH', '/path/to/figs', 'N_WORKERS', 32)
%   ia_taskPlots(S, 'FIG_PATH', '/path/to/figs')
%
%   Looks at the xml file names in S to see which tasks were run, and makes the plots listed
%   for them in TASKS below. The table is loaded once, and the clusters are shared over
%   N_WORKERS cores (default: all of the Slurm job's cores, or 1 outside of Slurm).
%
%   TO ADD A TASK: add its xml name(s) and plotting function to TASKS. The function has to
%   take (S, 'PROBE_INDEX', p, 'FIG_PATH', f, 'JOB_ID', j, 'N_CHUNKS', n), like the ia_
%   raster functions. It gets an S with only that task's trials.

    TASKS = { ...
      % xml file names                                    function         its options
        {'rfMapping_dots','rfMapping_movie'},             @ia_rfMaps,      {}; ...
        {'dirmem_withhelp','dirmem_withhelp_varDelays'},  @ia_mdirRasters, {'ALIGN','stim'}; ...
        {'dirmem_withhelp','dirmem_withhelp_varDelays'},  @ia_mdirRasters, {'ALIGN','sacc'}; ...
        {'pursuit_task'},                                 @ia_pursRasters, {'ALIGN','targ'}; ...
        {'pursuit_task'},                                 @ia_pursRasters, {'ALIGN','purs'}; ...
        {'pursuit_task'},                                 @ia_pursRasters, {'ALIGN','targ','PURE_ONLY',true}; ...
        {'pursuit_task'},                                 @ia_pursRasters, {'ALIGN','purs','PURE_ONLY',true}; ...
    };

    p = inputParser;
    addRequired(p, 'data', @(x) ischar(x) || isstruct(x));
    addParameter(p, 'FIG_PATH', fullfile(pwd, 'figs'), @ischar);
    addParameter(p, 'N_WORKERS', NaN, @isnumeric);
    parse(p, data, varargin{:});
    FIG_PATH = p.Results.FIG_PATH;
    n_workers = p.Results.N_WORKERS;
    if isnan(n_workers), n_workers = str2double(getenv('SLURM_CPUS_PER_TASK')); end
    if isnan(n_workers), n_workers = 1; end

    if ischar(data)
        loaded = load(data, 'S');
        S = loaded.S;
        clear loaded
    else
        S = data;
    end
    clear data p
    S = keep_needed(S);

    %%%%%%%%%%%%%%%% Which tasks were run
    fields = task_fields(S);
    ran = {};
    for f = 1:numel(fields)
        xml_names = unique(cellstr(S.(fields{f}).tbl.xmlName));
        fprintf('S.%s: %s\n', fields{f}, strjoin(xml_names(:)', ', '));
        ran = union(ran, xml_names);
    end
    no_plots = setdiff(ran, [TASKS{:,1}]);
    if ~isempty(no_plots), fprintf('No plots set up yet for: %s\n', strjoin(no_plots(:)', ', ')); end
    TASKS = TASKS(cellfun(@(q) any(ismember(q, ran)), TASKS(:,1)), :);
    if isempty(TASKS), fprintf('Nothing to plot.\n'); return; end
    if ~isfield(S, 'sorting') || ~isfield(S.sorting, 'clusters')
        fprintf('This table has no sorted clusters, so there is nothing to plot.\n'); return;
    end

    n_workers = open_workers(n_workers);

    %%%%%%%%%%%%%%%% Plots
    failed = {};
    for probe = [S.sorting.probe_index]
        for t = 1:size(TASKS,1)
            name = strtrim(sprintf('%s %s', func2str(TASKS{t,2}), strjoin(cellfun(@char_of, TASKS{t,3}, 'uni', 0), ' ')));
            fprintf('\n======== Probe %d: %s ========\n', probe, name);
            tic
            try
                S_task = only_xmls(S, TASKS{t,1});
                options = [{'PROBE_INDEX', probe, 'FIG_PATH', FIG_PATH}, TASKS{t,3}];
                if isequal(TASKS{t,2}, @ia_rfMaps)
                    ia_rfMaps(S_task, options{:}, 'N_WORKERS', n_workers);
                else
                    share_clusters(TASKS{t,2}, S_task, probe, options, n_workers);
                end
            catch err
                failed{end+1} = sprintf('probe %d, %s: %s', probe, name, err.message); %#ok<AGROW>
                fprintf('FAILED: %s\n', getReport(err, 'extended', 'hyperlinks', 'off'));
            end
            fprintf('\n%.1f minutes\n', toc/60);
        end
    end

    % An error at the end (not the first time one happens), so the other plots still get made
    if ~isempty(failed)
        error('ia_taskPlots:failed', '%d set(s) of plots had errors:\n%s', numel(failed), strjoin(failed, newline));
    end
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function share_clusters(plot_fun, S, probe, options, n_workers)
% Split the clusters into chunks and run plot_fun on several at once
clusters = S.sorting([S.sorting.probe_index] == probe).clusters;
n = numel(clusters.cluster_id);
is_fhc = ismember('unit_id', clusters.Properties.VariableNames);

if is_fhc % each unit has its own files, so its own S
    n_jobs = n;
else
    n_jobs = min(n, max(1, 2*n_workers));
end
failed = cell(1, n_jobs);
parfor (j = 1:n_jobs, n_workers)
    try
        if is_fhc
            S_unit = fhc_unit(S, probe, j);
            if ~isempty(task_fields(S_unit))
                feval(plot_fun, S_unit, options{:}, 'CLUSTER', clusters.cluster_id(j)); %#ok<PFBNS>
            end
        else
            feval(plot_fun, S, options{:}, 'JOB_ID', j-1, 'N_CHUNKS', n_jobs);
        end
    catch err
        failed{j} = sprintf('%s (line %d)', err.message, err.stack(1).line);
    end
end
failed = failed(~cellfun(@isempty, failed));
if ~isempty(failed)
    error('ia_taskPlots:chunks', '%d of %d groups of clusters failed, first one: %s', numel(failed), n_jobs, failed{1});
end
end

function S = fhc_unit(S, probe, k)
% Only the files of FHC cluster k's unit, with its spikes where the raster functions look for
% them on a Neuropixel: {cluster_id + 1} in each trial.
clusters = S.sorting([S.sorting.probe_index] == probe).clusters;
prb_name = sprintf('spiketimes_%d', probe);
fields = task_fields(S);
for f = 1:numel(fields)
    if S.(fields{f}).unit_id ~= clusters.unit_id(k)
        S = rmfield(S, fields{f});
        continue;
    end
    old = S.(fields{f}).tbl.(prb_name);
    n = numel(clusters.cluster_id);
    new = cell(size(old,1), 1);
    for r = 1:size(old,1)
        % The NaN keeps a trial where this unit was silent: the raster functions drop trials
        % where every cluster is empty.
        spks = [cell(n,1); {NaN}];
        spks{clusters.cluster_id(k) + 1} = old{r, clusters.sort_code(k) + 1}(:);
        new{r} = spks;
    end
    S.(fields{f}).tbl.(prb_name) = new;
end
end

function fields = task_fields(S)
% Fields of S with a trial table
fields = fieldnames(S);
fields = fields(cellfun(@(q) isstruct(S.(q)) && isfield(S.(q), 'tbl') && ~isempty(S.(q).tbl), fields));
end

function S = keep_needed(S)
% Drop what no plot uses (raw trials, continuous traces), so less is sent to every worker
fields = task_fields(S);
for f = 1:numel(fields)
    task = S.(fields{f});
    keep = struct('tbl', []);
    keep.tbl = task.tbl;
    if isfield(task, 'unit_id'), keep.unit_id = task.unit_id; end
    unused = intersect({'diode','pupil','rfFlashes'}, keep.tbl.Properties.VariableNames);
    if ~isempty(unused), keep.tbl = removevars(keep.tbl, unused); end
    S.(fields{f}) = keep;
end
if isfield(S, 'sorting') && isfield(S.sorting, 'clusters')
    sorting = struct('probe_index', {S.sorting.probe_index}, 'clusters', {S.sorting.clusters});
    S.sorting = sorting;
end
end

function S = only_xmls(S, xmls)
% Only the trials run with these xml files
fields = fieldnames(S);
no_table = cellfun(@(q) isstruct(S.(q)) && isfield(S.(q), 'tbl') && isempty(S.(q).tbl), fields);
S = rmfield(S, fields(no_table));
fields = task_fields(S);
for f = 1:numel(fields)
    rows = ismember(cellstr(S.(fields{f}).tbl.xmlName), xmls);
    if any(rows)
        S.(fields{f}).tbl = S.(fields{f}).tbl(rows, :);
    else
        S = rmfield(S, fields{f});
    end
end
end

function n_workers = open_workers(n_workers)
% Start MATLAB's parallel workers. If that doesn't work, plot one cluster at a time instead.
if n_workers <= 1, n_workers = 0; return; end
try
    delete(gcp('nocreate'));
    c = parcluster('local');
    c.NumWorkers = n_workers;
    c.JobStorageLocation = tempname; % own folder, so jobs running at the same time don't clash
    mkdir(c.JobStorageLocation);
    pool = parpool(c, n_workers, 'IdleTimeout', Inf);
    n_workers = pool.NumWorkers;
catch err
    fprintf('Could not start parallel workers, so this will be slow: %s\n', err.message);
    n_workers = 0;
end
end

function x = char_of(x)
if ~ischar(x), x = mat2str(x); end
end
