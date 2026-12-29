function stats = qa_plotDirections(spk_times, align_times, angles, groups, labels, varargin)
    % qa_plotDirections: rasters + spike density for each direction, laid out around a
    % polar plot of direction tuning. Used by qa_mdirKKN_2026 and qa_pursKKN_2026.
    %
    % Each group (e.g. target distance) has its own color: raster ticks, line and tuning
    % curve. With only one group it is a black line over gray ticks.
    %
    % Inputs:
    %   - spk_times:   spike times (s)
    %   - align_times: time that is 0 in the plot, one per trial (s)
    %   - angles:      direction of each trial (deg)
    %   - groups:      group number of each trial (1, 2, ...)
    %   - labels:      name of each group
    %
    % Optional Parameters (name-value pairs):
    %   - 'XLIM':        [start end] of the plots in ms (default = [-300 500])
    %   - 'FR_WINDOW':   [start end] in ms of the spikes counted for tuning (default = [50 150])
    %   - 'SIGMA':       width of the gaussian smoothing in ms (default = 10)
    %   - 'EXTRA_LINES': times (ms) of extra dashed vertical lines (default = none)
    %   - 'SAME_YLIM':   same y-axis for every direction (default = true)
    %   - 'N_SHUFFLES':  shuffles of direction for the dashed 95% range (default = 1000)
    %   - 'XLABEL', 'TITLE'
    %
    % Output:
    %   - stats: struct with angles, rates (group x angle, Hz), pref_dir, selectivity
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

    p = inputParser;
    addParameter(p, 'XLIM', [-300 500], @isnumeric);
    addParameter(p, 'FR_WINDOW', [50 150], @isnumeric);
    addParameter(p, 'SIGMA', 10, @isnumeric);
    addParameter(p, 'EXTRA_LINES', [], @isnumeric);
    addParameter(p, 'SAME_YLIM', true, @islogical);
    addParameter(p, 'N_SHUFFLES', 1000, @isnumeric);
    addParameter(p, 'XLABEL', 'Time (ms)', @ischar);
    addParameter(p, 'TITLE', '', @(x) ischar(x) || iscell(x));
    parse(p, varargin{:});
    XLIM = p.Results.XLIM;
    FR_WINDOW = p.Results.FR_WINDOW;

    angles = angles(:); groups = groups(:);
    n_groups = numel(labels);
    [line_colors, tick_colors] = get_colors(n_groups);

    % Spikes of each trial (ms), with some extra on each side for the smoothing
    pad = 4*p.Results.SIGMA;
    range_ms = [min(XLIM(1) - pad, FR_WINDOW(1)), max(XLIM(2) + pad, FR_WINDOW(2))];
    spikes = cell(numel(align_times), 1);
    for t = 1:numel(align_times)
        rel = (spk_times - align_times(t))*1000;
        spikes{t} = rel(rel >= range_ms(1) & rel <= range_ms(2));
    end

    % Subplot around the edge of a 3 x 3 grid that is closest to each direction
    positions = [6 3 2 1 4 7 8 9]; % 0, 45, ... 315 deg
    panels = reshape(positions(mod(round(angles/45), 8) + 1), [], 1);

    figure('Position', [100 50 1300 900], 'Color', 'w');

    %%%%%%%%%%%%%%%% Spike density of each direction and group
    used = unique(panels)';
    sdfs = cell(numel(used), n_groups);
    tops = ones(1, numel(used));
    for k = 1:numel(used)
        for g = 1:n_groups
            these = spikes(panels == used(k) & groups == g);
            if isempty(these), continue; end
            [sdfs{k,g}, t_ms] = spike_density_ms(these, XLIM, p.Results.SIGMA);
        end
        tops(k) = 1.05*max([sdfs{k,:}, 1]);
    end
    if p.Results.SAME_YLIM, tops(:) = max(tops); end

    %%%%%%%%%%%%%%%% One plot per direction: rasters first, so the lines are on top
    group_lines = gobjects(1, n_groups);
    [~, by_group] = sort(groups);
    for k = 1:numel(used)
        subplot(3, 3, used(k)); hold on;
        rows = by_group(panels(by_group) == used(k));
        for g = 1:n_groups
            [x, y] = raster_xy(spikes, rows, groups, g, XLIM, tops(k)/numel(rows));
            plot(x, y, 'Color', tick_colors(g,:), 'LineWidth', 0.5);
        end
        plot([0 0], [0 tops(k)], 'r-', 'LineWidth', 1.5);
        for x = p.Results.EXTRA_LINES(:)'
            plot([x x], [0 tops(k)], '--', 'Color', [0.4 0.4 0.4], 'LineWidth', 1);
        end
        for g = 1:n_groups
            if isempty(sdfs{k,g}), continue; end
            group_lines(g) = plot(t_ms, sdfs{k,g}, 'Color', line_colors(g,:), 'LineWidth', 2);
        end

        set(gca, 'XLim', XLIM, 'YLim', [0 tops(k)], 'TickDir', 'out', 'FontSize', 12, 'LineWidth', 1);
        panel_angles = unique(angles(panels == used(k)))';
        title(strjoin(arrayfun(@(a) sprintf('%g deg', a), panel_angles, 'uni', 0), ', '));
        if any(used(k) == [1 4 7]), ylabel('Firing Rate (Hz)'); end
        if any(used(k) == [7 8 9]), xlabel(p.Results.XLABEL); end
    end
    if n_groups > 1
        lgd = legend(group_lines, labels);
        set(lgd, 'NumColumns', ceil(n_groups/3), 'Box', 'off', 'FontSize', 12);
        pos = get(lgd, 'Position');
        set(lgd, 'Position', [0.99-pos(3), 0.99-pos(4), pos(3:4)]); % top right of the figure
    end

    %%%%%%%%%%%%%%%% Direction tuning in the middle
    rate = cellfun(@(q) sum(q >= FR_WINDOW(1) & q < FR_WINDOW(2)), spikes)*(1000/diff(FR_WINDOW));
    stats.angles = unique(angles)';
    stats.rates = nan(n_groups, numel(stats.angles));
    [stats.pref_dir, stats.selectivity] = deal(nan(n_groups, 1));

    subplot(3, 3, 5);
    theta = deg2rad(stats.angles([1:end 1]));
    polar_title = cell(1, n_groups);
    for g = 1:n_groups
        in_group = groups == g;
        r = mean_by_angle(rate(in_group), angles(in_group), stats.angles);
        stats.rates(g,:) = r;
        ran = ~isnan(r);
        [stats.selectivity(g), stats.pref_dir(g)] = tuningbias(stats.angles(ran), r(ran));

        polarplot(theta, r([1:end 1]), 'o-', 'Color', line_colors(g,:), 'MarkerFaceColor', line_colors(g,:), 'LineWidth', 3);
        hold on;

        % Range expected if direction didn't matter
        shuffled = zeros(p.Results.N_SHUFFLES, numel(r));
        group_angles = angles(in_group);
        for s = 1:p.Results.N_SHUFFLES
            shuffled(s,:) = mean_by_angle(rate(in_group), group_angles(randperm(numel(group_angles))), stats.angles);
        end
        shuffled = sort(shuffled, 1);
        range_color = line_colors(g,:);
        if n_groups == 1, range_color = [0 0.8 0]; end
        for row = max(1, round([0.025 0.975]*p.Results.N_SHUFFLES))
            polarplot(theta, shuffled(row, [1:end 1]), '--', 'Color', range_color, 'LineWidth', 1.5);
        end

        polarplot(deg2rad(stats.pref_dir(g)), max(r), '^', 'Color', line_colors(g,:), 'MarkerFaceColor', line_colors(g,:), 'MarkerSize', 10);
        polar_title{g} = sprintf('Dir: %.0f, Sel: %.2f', stats.pref_dir(g), stats.selectivity(g));
        if n_groups > 1, polar_title{g} = sprintf('%s   %s', labels{g}, polar_title{g}); end
    end
    hold off;
    title(polar_title, 'FontSize', 11);

    sgtitle(p.Results.TITLE, 'Interpreter', 'none', 'FontSize', 16);
    drawnow
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function r = mean_by_angle(rate, angles, all_angles)
[~, idx] = ismember(angles(:), all_angles);
r = accumarray(idx, rate(:), [numel(all_angles) 1], @mean, NaN)';
end

function [sdf, t_ms] = spike_density_ms(spikes, xlimits, sigma)
% Mean firing rate (Hz) over trials in 1 ms steps, smoothed with a gaussian
pad = 4*sigma;
t_all = xlimits(1)-pad : xlimits(2)+pad;
all_spikes = round(vertcat(spikes{:})) - t_all(1) + 1;
all_spikes = all_spikes(all_spikes >= 1 & all_spikes <= numel(t_all));
counts = accumarray(all_spikes, 1, [numel(t_all) 1])';

kernel = exp(-0.5*((-pad:pad)/sigma).^2);
smoothed = conv(counts, kernel/sum(kernel), 'same')*1000/numel(spikes);
keep = t_all >= xlimits(1) & t_all <= xlimits(2);
sdf = smoothed(keep); t_ms = t_all(keep);
end

function [x, y] = raster_xy(spikes, rows, groups, g, xlimits, row_height)
% One line object per group: each tick is a bottom point, a top point and a gap (NaN)
[x, y] = deal([]);
for r = 1:numel(rows)
    if groups(rows(r)) ~= g, continue; end
    s = spikes{rows(r)};
    s = s(s >= xlimits(1) & s <= xlimits(2))';
    x = [x, [s; s; nan(size(s))]]; %#ok<AGROW>
    y = [y, repmat([r-1; r; NaN]*row_height, 1, numel(s))]; %#ok<AGROW>
end
x = x(:); y = y(:);
end

function [line_colors, tick_colors] = get_colors(n)
if n == 1
    line_colors = [0 0 0];
    tick_colors = [0.7 0.7 0.7];
    return
end
line_colors = [0 114 178; 213 94 0; 0 158 115; 204 121 167; 230 159 0; 86 180 233]/255;
if n > size(line_colors,1), line_colors = hsv(n)*0.8; end
line_colors = line_colors(1:n,:);
tick_colors = 1 - 0.45*(1 - line_colors); % lighter version of the line
end
