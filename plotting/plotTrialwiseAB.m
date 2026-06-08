%% plotTrialwiseAB.m
% =========================================================================
% Simplified trialwise split plot. Trials are split by one tag's phase
% similarity (split_tag_idx), and the plotted value is the difference
% between two other tags (value_tag_a - value_tag_b), averaged over the
% top channels and the split time window.
%
% Default: split on Inner (tag 1), plot Outer (tag 3) - Middle (tag 2).
%
% Layout: one row of subplots, one per non-overall cue condition.
%
% REQUIREMENTS:
%   - trialwise_data.mat files produced by trialwise.m in each
%     participant's analysis/ subfolder.
%
% PARAMETERS (edit Settings section below):
%   dir_data          - path to participant data folders
%   participants      - string array of IDs, or ["all"] to auto-detect
%   data_filename     - filename stem of saved trialwise output (no .mat)
%   tagged_freqs      - must match the values used in trialwise.m
%   split_time_window - [start, end] in seconds for channel selection and
%                       per-trial scalar computation
%   n_top_channels    - number of channels to select
%   split_tag_idx     - index into tagged_freqs: tag used for median split
%   value_tag_a       - index into tagged_freqs: minuend of plotted value
%   value_tag_b       - index into tagged_freqs: subtrahend of plotted value
%   cue_values_plot   - subset of cue_values to plot (excludes overall)
% =========================================================================

%% Settings
clear all; close all; clc

participants = ["AA", "CC", "DD", "EE", "FF", "GG", "HH", "II", "JJ", "KK", "LL", ...
                "NN", "OO", "PP", "QQ", "SS", "TT", "UU", "VV", "XX", "YY"];
dir_data     = "<path_to_data>/";

data_filename     = 'trialwise_data_all';
tagged_freqs      = [65.45, 62.6, 60]; % Hz — must match trialwise.m
split_time_window = [0, 1.5];        % seconds
n_top_channels    = 6;
cue_values        = [0, 1, 2, 3];      % must match trialwise.m; 0 = overall
cue_labels        = ["Overall", "Inner cued", "Outer cued", "Both cued"];

% Which tag to split on, and which two tags to subtract for the y-axis.
% Indices refer to positions in tagged_freqs.
%   1 = Inner (65.45 Hz), 2 = Middle (62.6 Hz), 3 = Outer (60 Hz)
split_tag_idx = 1;   % split trials by this tag's phase similarity
value_tag_a   = 3;   % y-axis = phase_similarity(value_tag_a) ...
value_tag_b   = 2;   %        - phase_similarity(value_tag_b)

% Cue conditions to include (skip 0 = overall)
cue_values_plot = [1, 2, 3];

% --- Style settings ---
font_name = 'Nexa-Bold';


%% Derived labels

n_tags     = length(tagged_freqs);
tag_labels = ["Inner tag", "Middle tag", "Outer tag"];

split_label   = tag_labels(split_tag_idx);
value_label_a = tag_labels(value_tag_a);
value_label_b = tag_labels(value_tag_b);
y_label       = "(" + value_label_a + " - " + value_label_b + ") Phase Similarity";
x_label       = "(" + split_label + " - " + value_label_b + ") Split";

% Map cue_values_plot to indices in cue_values
cue_plot_idx = find(ismember(cue_values, cue_values_plot));
if isempty(cue_plot_idx)
    error("cue_values_plot contains values not found in cue_values.");
end
n_plots = length(cue_plot_idx);


%% Resolve participants

if isscalar(participants) && participants == "all" %#ok<BDSCI>
    all_dirs = dir(char(dir_data));
    participants_list = string.empty;
    for d = 1:length(all_dirs)
        if all_dirs(d).isdir && ~startsWith(all_dirs(d).name, '.') && ~startsWith(all_dirs(d).name, '_')
            data_file = fullfile(dir_data, all_dirs(d).name, 'analysis', [data_filename '.mat']);
            if isfile(data_file)
                participants_list(end+1) = string(all_dirs(d).name); %#ok<SAGROW>
            end
        end
    end
    participants_list = sort(participants_list);
    disp("Auto-detected " + num2str(length(participants_list)) + " participants: " + strjoin(participants_list, ", "));
else
    participants_list = participants;
end

n_participants = length(participants_list);
if n_participants == 0
    error("No participants found with trialwise data. Check dir_data and data_filename.");
end


%% Compute per-participant plot scalars
% plot_data(plot_cue, participant, group): group 1=high, group 2=low

plot_data = NaN(n_plots, n_participants, 2);

for p = 1:n_participants

    data_path = fullfile(dir_data, participants_list(p), 'analysis', [data_filename '.mat']);
    disp("Loading " + participants_list(p) + " ...");
    load(char(data_path), 'phase_similarity_data', 't_array', 'cue_trial_indices');
    % phase_similarity_data: (n_trials x n_tags x n_channels x n_timepoints)

    tw_samples = dsearchn(t_array', split_time_window(1)) : dsearchn(t_array', split_time_window(2));

    % --- Channel selection: all trials, all tags, averaged over time window ---
    ps_tw  = phase_similarity_data(:, :, :, tw_samples);
    ch_avg = squeeze(mean(mean(mean(ps_tw, 1), 2), 4));
    [~, ch_sort] = sort(ch_avg, 'descend');
    top_ch = ch_sort(1:n_top_channels);

    for k = 1:n_plots
        ci        = cue_plot_idx(k);
        trial_idx = cue_trial_indices{ci};

        % Per-trial difference value: tag_a - tag_b
        ps_a = phase_similarity_data(trial_idx, value_tag_a, top_ch, tw_samples);
        ps_b = phase_similarity_data(trial_idx, value_tag_b, top_ch, tw_samples);
        val_a = squeeze(mean(mean(ps_a, 3), 4));
        val_b = squeeze(mean(mean(ps_b, 3), 4));
        diff_val = val_a(:) - val_b(:);

        % Split scalar: split_tag - tag_b (same subtraction applied to split)
        ps_split     = phase_similarity_data(trial_idx, split_tag_idx, top_ch, tw_samples);
        split_scalar = squeeze(mean(mean(ps_split, 3), 4));
        split_scalar = split_scalar(:) - val_b;

        % Median split
        med_val  = median(split_scalar, 'omitnan');
        high_idx = split_scalar > med_val;
        low_idx  = ~high_idx;

        plot_data(k, p, 1) = mean(diff_val(high_idx), 'omitnan');
        plot_data(k, p, 2) = mean(diff_val(low_idx),  'omitnan');
    end

end


%% Plot

idx    = mod((0:n_participants-1) * round(n_participants / 1.618), n_participants)';
hues   = idx / n_participants;
colors = hsv2rgb([hues, repmat([0.72, 0.88], n_participants, 1)]);

fprintf('\n%-10s  %s\n', 'Cue', 'Paired t-test');
fprintf('%s\n', repmat('-', 1, 50));

figure('Name', 'Trialwise — ' + split_label + ' split, ' + value_label_a, ...
       'Units', 'normalized', 'Position', [0.05, 0.2, 0.9, 0.5]);

for k = 1:n_plots

    ci     = cue_plot_idx(k);
    y_high = squeeze(plot_data(k, :, 1));
    y_low  = squeeze(plot_data(k, :, 2));

    ax = subplot(1, n_plots, k);
    set(ax, 'FontName', font_name);
    hold(ax, 'on');

    for p = 1:n_participants
        plot(ax, [1, 2], [y_high(p), y_low(p)], '-', ...
             'Color', [colors(p,:), 0.4], 'LineWidth', 1);
        scatter(ax, 1, y_high(p), 40, colors(p,:), 'filled');
        scatter(ax, 2, y_low(p),  40, colors(p,:), 'filled');
    end

    % Zero reference line
    plot(ax, [0.5, 2.5], [0, 0], '--', 'Color', [0.6 0.6 0.6], 'LineWidth', 0.8);

    xlim(ax, [0.5, 2.5]);
    yl = ylim(ax);
    pad = 0.08 * diff(yl);
    ylim(ax, [yl(1) - pad, yl(2) + pad]);
    set(ax, 'XTick', [1, 2], 'XTickLabel', {'High', 'Low'});
    ylabel(ax, y_label);
    xlabel(ax, x_label);
    title(ax, cue_labels(ci), 'FontSize', 10, 'FontName', font_name);

    % --- Paired t-test ---
    [~, p_val, ~, stats] = ttest(y_high, y_low);

    if p_val < 0.001,     sig_str = '***';
    elseif p_val < 0.01,  sig_str = '**';
    elseif p_val < 0.05,  sig_str = '*';
    else,                 sig_str = '';
    end

    if isempty(sig_str), print_sig = 'n.s.'; else, print_sig = sig_str; end
    fprintf('%-10s  t(%d) = %+.3f,  p = %.4f  %s\n', ...
        cue_labels(ci), stats.df, stats.tstat, p_val, print_sig);

    if ~isempty(sig_str)
        yl_curr = ylim(ax);
        rng_y   = diff(yl_curr);
        bar_y   = max([y_high(:); y_low(:)]) + 0.04 * rng_y;
        tick_h  = 0.03 * rng_y;
        plot(ax, [1, 1, 2, 2], [bar_y, bar_y+tick_h, bar_y+tick_h, bar_y], ...
             'k-', 'LineWidth', 1.2);
        ht = text(ax, 1.5, bar_y+tick_h, sig_str, ...
             'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', ...
             'FontSize', 13, 'FontName', font_name);
        ht.Clipping = 'off';
        ylim(ax, [yl_curr(1), bar_y + tick_h + 0.15*rng_y]);
    end

    hold(ax, 'off');

end

title = sprintf("%s split  —  %s\n(%s phase similarity subtracted from both)", ...
    split_label, value_label_a, value_label_b);
sgtitle(title, 'FontName', font_name);

disp("Done.");
