function [trials, spks, sortcodes, session] = qa_loadTrials(nevpath, channel, sortcodes)
    % qa_loadTrials: read a Ripple .nev into trials, for the quick (qa_) analyses.
    %
    % Inputs:
    %   - nevpath:   full filepath to the .nev, with or without .nev
    %   - channel:   electrode channel
    %   - sortcodes: sort code(s) wanted. [] = every sorted unit on the channel, or the
    %                unsorted spikes (0) if nothing is sorted
    %
    % Outputs:
    %   - trials:    struct array, one element per completed trial
    %                  codes   [code, time (s)] event codes (START_TRIAL to END_TRIAL)
    %                  correct true/false
    %                  params  every task setting for that trial. Settings that change from
    %                          trial to trial (e.g. angle) replace the ones sent at the start
    %   - spks:      [sort code, time (s)] of every spike on the channel
    %   - sortcodes: sort codes to analyze, only those that have spikes
    %   - session:   file name without .nev
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

    [folder, session] = fileparts(char(nevpath));
    nevfile = fullfile(folder, [session '.nev']);
    if ~exist(nevfile, 'file'), error('File not found: %s', nevfile); end

    if exist('readNEV', 'file') == 3 % compiled version, much faster
        nev = readNEV(nevfile);
    else
        nev = read_nev(nevfile);
    end

    %%%%%%%%%%%%%%%% Spikes
    spks = nev(nev(:,1) == channel, 2:3);
    if isempty(spks)
        found = unique(nev(nev(:,1) > 0 & nev(:,1) <= 512, 1));
        error('No spikes on channel %d. Channels with spikes: %s', channel, mat2str(found'));
    end
    codes_found = unique(spks(:,1))';
    if isempty(sortcodes)
        sortcodes = codes_found(codes_found > 0 & codes_found < 255); % 255 = noise
        if isempty(sortcodes), sortcodes = 0; end
    end
    if ~all(ismember(sortcodes, codes_found))
        fprintf('No spikes with sort code %s on channel %d. Sort codes found: %s\n', ...
            mat2str(setdiff(sortcodes, codes_found)), channel, mat2str(codes_found));
        sortcodes = sortcodes(ismember(sortcodes, codes_found));
    end
    sortcodes = sortcodes(:)';

    %%%%%%%%%%%%%%%% Trials
    dig = nev(nev(:,1) == 0, 2:3);
    get_text = @(d) char(d(d(:,1) >= 256 & d(:,1) < 512, 1) - 256)';

    trials = struct('codes', {}, 'correct', {}, 'params', {});
    starts = find(dig(:,1) == 1);
    block = struct(); last_stop = 0;
    for s = 1:numel(starts)
        next_start = size(dig,1) + 1;
        if s < numel(starts), next_start = starts(s+1); end
        stop = starts(s) - 1 + find(dig(starts(s):next_start-1, 1) == 255, 1);

        % Settings are sent before the first trial, and again if the task is restarted
        block = add_params(block, get_text(dig(last_stop+1:starts(s)-1, :)));
        if isempty(stop), last_stop = next_start - 1; continue; end % trial never ended
        last_stop = stop;

        trl = dig(starts(s):stop, :);
        t = numel(trials) + 1;
        trials(t).codes = trl(trl(:,1) < 256 | trl(:,1) >= 512, :);
        trials(t).correct = any(trl(:,1) == 150);
        trials(t).params = add_params(block, get_text(trl));
    end
    if isempty(trials), error('No complete trials found in %s', nevfile); end
end

function params = add_params(params, txt)
% Adds each 'name=value;' in the text to params. Values that aren't numbers stay as text.
pairs = regexp(txt, '([a-zA-Z]\w*)=([^;]*);', 'tokens');
for k = 1:numel(pairs)
    value = sscanf(pairs{k}{2}, '%f')';
    if isempty(value), value = pairs{k}{2}; end
    params.(pairs{k}{1}) = value;
end
end
