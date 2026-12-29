function pieChart_trialOutcomes(trialOutcomes, taskname, ~)
%PIECHART_TRIALOUTCOMES  Pie chart of how one task's trials ended, in the current axes.
%   pieChart_trialOutcomes(trialOutcomes, taskname)
%
%   trialOutcomes : result of each trial (tbl.result: categorical, string or cellstr)
%   taskname      : text for the title (can be a cell array, one entry per line)
%
%   Each result always gets the same color, in every task and session. The legend lists
%   the percent and number of trials. Trials with no result code ('NaN') are left out of
%   the percentages and counted in the title.
%   (Older scripts pass a 3rd input, all_results. It is not needed anymore.)

    % Result, color. Slices are drawn in this order, starting at the top.
    known = { ...
        'CORRECT',       [  0 138  23]; ... % green
        'BROKE_FIX',     [238 127 172]; ... % pink
        'BROKE_TARG',    [ 37 125 224]; ... % blue
        'NO_CHOICE',     [242 166   0]; ... % yellow
        'WRONG_TARG',    [106  76 226]; ... % purple
        'FALSE_START',   [244 114  48]; ... % orange
        'BROKE_PURSUIT', [  0 184 148]; ... % teal
        'LATE_CHOICE',   [236  70  71]; ... % red
        'IGNORED',       [190 190 190]; ... % light gray
    };
    other_color = [90 90 90]; % dark gray, for any result not listed above

    results = cellstr(trialOutcomes);
    results = results(:);
    no_result = ismember(results, {'NaN', '<undefined>', ''});
    n_none = sum(no_result);
    results = results(~no_result);

    % Results that happened, in the order above. Unlisted ones go right before IGNORED.
    others = setdiff(unique(results), known(:,1));
    names = [known(1:end-1,1); others(:); known(end,1)];
    colors = [vertcat(known{1:end-1,2}); repmat(other_color, numel(others), 1); known{end,2}] / 255;
    counts = cellfun(@(q) sum(strcmp(results, q)), names);
    names = names(counts > 0); colors = colors(counts > 0, :); counts = counts(counts > 0);

    n = numel(results);
    if n > 0
        h = pie(counts);
        slices = h(1:2:end); % pie returns slice, text, slice, text, ...
        delete(h(2:2:end));  % the legend has the percents, and small slices' labels overlap
        for i = 1:numel(slices)
            set(slices(i), 'FaceColor', colors(i,:), 'EdgeColor', 'w', 'LineWidth', 1.5);
        end
        labels = arrayfun(@(i) sprintf('%s  %.1f%% (%d)', names{i}, 100*counts(i)/n, counts(i)), ...
            1:numel(names), 'UniformOutput', false);
        legend(slices, labels, 'Location', 'southoutside', 'Interpreter', 'none', 'FontSize', 10, 'Box', 'off');
    else
        axis off
    end

    subtitle_text = sprintf('%d correct / %d trials', sum(strcmp(results, 'CORRECT')), n);
    if n_none > 0
        subtitle_text = sprintf('%s (+%d with no result)', subtitle_text, n_none);
    end
    title([reshape(cellstr(taskname), [], 1); {subtitle_text}], 'FontSize', 12, 'Interpreter', 'none');
end
