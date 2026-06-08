%% plotDiffs.m
% =========================================================================
% Plotting script for grand average coherence traces and pairwise
% cue-condition difference traces with bootstrapped confidence intervals.
%
% Produces two types of figures:
%   1. Overview figure — 3 columns (one per tagged frequency), with the
%      grand average coherence traces on top (2x height) and difference
%      traces below (one subplot per difference pair).
%   2. Per-tag figures — one figure per tagged frequency, with the grand
%      average on the left (full height) and difference traces stacked
%      on the right.
%
% REQUIREMENTS:
%   - Difference data must have been computed and saved by
%     coherenceDifferences.m (output .mat file).
%   - Raw coherence data must exist for each participant
%     (<participant>/analysis/coherence_data_all.mat, saved by
%     coherenceAll.m).
%   - Signal parameters below must match those used in coherenceAll.m.
%
% PARAMETERS:
%   dir_data         - path to participant data folders
%   diff_file        - path to the .mat file saved by coherenceDifferences.m
%   participants     - string array of participant IDs, or ["all"] to
%                      auto-detect from dir_data
%   cues_to_plot     - cue VALUES for the grand average top row (e.g. [1,2,3])
%   cue_labels       - legend labels for grand average traces (one per
%                      cues_to_plot entry)
%   diffs_to_plot    - Nx2 matrix of cue VALUES for difference subplots
%   diff_plot_labels - optional custom labels for difference subplots;
%                      auto-generated from cue_labels_map if empty
%   tag_labels       - subplot/figure titles (one per tagged_freqs entry)
%   cue_labels_map   - containers.Map for auto-generating diff labels
%   channel_mode     - "per_cue" or "overall"; controls channel selection
%                      for the grand average traces (independent from
%                      coherenceDifferences.m)
%   n_boot           - number of bootstrap resamples (default 5000)
%   alpha            - CI level (default 0.05 = 95% CI)
%   plot_overview    - 1 = draw the overview figure, 0 = skip
%   plot_per_tag     - 1 = draw per-tag figures, 0 = skip
%   run_cluster_test - 1 = run two-sided cluster permutation test on
%                      difference traces (using OneDimClusterPermutation),
%                      0 = skip. Significant clusters are shown as green
%                      dots along the bottom of difference subplots.
%   n_perm           - number of permutations for cluster test (default 2000)
%   cluster_alpha    - alpha per tail (default 0.025 = two-sided 0.05)
%   t_alpha          - alpha for t-tests for permutation tests
%   min_cluster_size - minimum cluster size in samples (default 0.01/2048)
%
% =========================================================================

%% Settings
clear all; close all; clc
addpath('../helpers/');

% --- User parameters (change these) ---

% Data path (where participant folders with saved coherence data live)
dir_data = "<path_to_data>/";

% Path to the .mat file saved by coherenceDifferences.m
diff_file = "<path_to_output>/";

% Participants to load raw coherence data for.
% Use ["all"] to auto-detect participants with coherence_data_all.mat.
participants = ["AA", "CC", "DD", "EE", "FF", "GG", "HH", "II", "JJ", "KK", "LL", ...
                "NN", "OO", "PP", "QQ", "SS", "TT", "UU", "VV", "XX", "YY"];

% Cue conditions for the grand average (top row). Excludes overall (0).
cues_to_plot = [1, 2, 3];

% Legend labels for grand average traces (one per cues_to_plot entry)
cue_labels = ["Inner", "Outer", "Both"];

% Difference pairs to plot (Nx2 matrix of cue VALUES, row-wise: A - B).
% These must be a subset of diff_pairs saved by coherenceDifferences.m.
diffs_to_plot = [1, 2;  ...  % Inner - Outer
                 1, 3;  ...  % Inner - Both
                 2, 3];      % Outer - Both

% Custom labels for difference subplots (one per row of diffs_to_plot).
% Leave empty [] to auto-generate from cue_labels_map.
diff_plot_labels = [];

% Column / figure titles (one per tagged frequency)
tag_labels = ["Inner Circle", "Middle Circle", "Outer Circle"];

% Mapping from cue values to display names (for auto-generating labels)
cue_labels_map = containers.Map( ...
    {0, 1, 2, 3}, ...
    {"Overall", "Inner", "Outer", "Both"});

% Channel selection mode for grand average traces (independent from
% coherenceDifferences.m):
%   "per_cue"  - top 6 channels selected per cue condition
%   "overall"  - top 6 channels from cue 0 (overall) used for all
%   "per_tag"  - trial-balanced: uses coherence_data_per_tag from
%                coherenceAll.m. Same channels for all cue conditions
%                within a tagged frequency.
channel_mode = "per_tag";

% Bootstrap parameters
n_boot = 5000;    % number of bootstrap resamples
alpha  = 0.10;    % CI level (0.05 = 95% CI)

% Which figures to draw
plot_overview = 1;  % 1 = draw overview figure, 0 = skip
plot_per_tag  = 1;  % 1 = draw per-tag figures, 0 = skip

% Cluster permutation test parameters (applied to difference subplots only)
% Two-sided test: runs OneDimClusterPermutation on both the original
% and sign-flipped data, each at cluster_alpha per tail.
run_cluster_test = 1;            % 1 = run two-sided cluster permutation, 0 = skip
n_perm = 2000;                   % number of permutations
cluster_alpha = 0.025;           % alpha per tail (0.025 = two-sided 0.05)
t_alpha = 0.10;                  % alpha for t-tests for permutation tests
min_cluster_size = 0.01/2048;    % minimum cluster size (intentionally near-zero; 0.01/f_s)

% --- Style settings ---
font_name = 'Nexa-Bold';
cue_colors = lines(max(cues_to_plot));  % distinct color per cue condition
diff_color = [0.2, 0.2, 0.2];          % color for difference traces

% --- Inherited parameters (must match coherenceAll.m) ---

trial_window = [-1.5, 1.5];
f_s = 2048; % Hz
downsample_factor = 8;
dt = 1/f_s; t_f = sum(abs(trial_window)); % sec
freq = (60-1.35*3):1.35:(60+1.35*9); % Hz
tagged_freqs = [65.45, 62.6, 60];

% Cue conditions (must match coherenceAll.m)
cue_values = [0, 1, 2, 3];
n_cues = length(cue_values);

% Derived time arrays
time = (0:dt:t_f-dt)';
time_low = downsample(time, downsample_factor);
t_array = linspace(trial_window(1), trial_window(2), length(time_low));

freq_idxs = dsearchn(freq', tagged_freqs');
n_diffs_to_plot = size(diffs_to_plot, 1);
n_tags = length(tagged_freqs);


%% Resolve participants

if isscalar(participants) && participants == "all" %#ok<BDSCI>
    all_dirs = dir(char(dir_data));
    participants_list = string.empty;
    for d = 1:length(all_dirs)
        if all_dirs(d).isdir && ~startsWith(all_dirs(d).name, '.') && ~startsWith(all_dirs(d).name, '_')
            coh_file = fullfile(dir_data, all_dirs(d).name, "analysis", "coherence_data_all.mat");
            if isfile(coh_file)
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
    error("No participants found. Check dir_data and participant folders.");
end


%% Resolve labels

if ~exist('diff_plot_labels', 'var') || isempty(diff_plot_labels) || length(diff_plot_labels) < n_diffs_to_plot
    diff_plot_labels = strings(1, n_diffs_to_plot);
    for d = 1:n_diffs_to_plot
        label_a = cue_labels_map(diffs_to_plot(d, 1));
        label_b = cue_labels_map(diffs_to_plot(d, 2));
        diff_plot_labels(d) = label_a + " - " + label_b;
    end
end

% Fall back to default tag labels if not specified or incomplete
if ~exist('tag_labels', 'var') || isempty(tag_labels) || length(tag_labels) < n_tags
    tag_labels = strings(1, n_tags);
    for t = 1:n_tags
        tag_labels(t) = num2str(tagged_freqs(t)) + " Hz";
    end
end


%% Load data

% --- Load difference data ---
disp("Loading difference data from " + diff_file);
diff_loaded = load(char(diff_file));

% Match diffs_to_plot rows against diff_pairs in the loaded file
diff_idxs = zeros(1, n_diffs_to_plot);
for d = 1:n_diffs_to_plot
    found = false;
    for dd = 1:size(diff_loaded.diff_pairs, 1)
        if all(diffs_to_plot(d, :) == diff_loaded.diff_pairs(dd, :))
            diff_idxs(d) = dd;
            found = true;
            break;
        end
    end
    if ~found
        error("Difference pair [" + num2str(diffs_to_plot(d,1)) + ", " + ...
              num2str(diffs_to_plot(d,2)) + "] not found in " + diff_file);
    end
end

% Match participants between this script and the loaded diff file
diff_p_idxs = zeros(1, n_participants);
for p = 1:n_participants
    idx = find(diff_loaded.participants_list == participants_list(p));
    if isempty(idx)
        error("Participant " + participants_list(p) + " not found in " + diff_file);
    end
    diff_p_idxs(p) = idx;
end

% Extract the relevant slice: (participants x timepoints x tagged_freqs x n_diffs_to_plot)
diff_data_plot = diff_loaded.diff_data(diff_p_idxs, :, :, diff_idxs);

% --- Load raw coherence data for grand average traces ---
disp("Loading raw coherence data for grand average traces...");

% Map cue values to indices in coherence_data dim 1
cue_val_to_idx = containers.Map(num2cell(cue_values), num2cell(1:n_cues));

% Map cues_to_plot values to sequential indices for storage
[~, cue_plot_idxs] = ismember(cues_to_plot, cue_values);

% coh_traces: (participants x n_cues_to_plot x tagged_freqs x timepoints)
n_cues_to_plot = length(cues_to_plot);
coh_traces = NaN(n_participants, n_cues_to_plot, n_tags, length(time_low));

for p = 1:n_participants

    load([char(dir_data + "/" + participants_list(p) + "/analysis/coherence_data_all")]);

    if channel_mode == "overall"
        % Use top 6 channels from cue 0 (overall) for all conditions
        overall_cue_idx = cue_val_to_idx(0);

        for i = 1:n_tags
            chan_wise_coh = squeeze(mean( ...
                coherence_data(overall_cue_idx, i, freq_idxs(i), 1:64, dsearchn(t_array', -0.4):dsearchn(t_array', 1)), ...
                [5], "omitnan"));
            [~, sorted_chans] = sort(chan_wise_coh, 'descend');
            top_chans = sorted_chans(1:6);

            for c = 1:n_cues_to_plot
                ci = cue_val_to_idx(cues_to_plot(c));
                coh_traces(p, c, i, :) = squeeze(mean( ...
                    coherence_data(ci, i, freq_idxs(i), top_chans, :), ...
                    [4], "omitnan"))';
            end
        end

    elseif channel_mode == "per_cue"
        % Select top 6 channels independently for each cue condition
        for i = 1:n_tags
            for c = 1:n_cues_to_plot
                ci = cue_val_to_idx(cues_to_plot(c));

                chan_wise_coh = squeeze(mean( ...
                    coherence_data(ci, i, freq_idxs(i), 1:64, dsearchn(t_array', -0.4):dsearchn(t_array', 1)), ...
                    [5], "omitnan"));
                [~, sorted_chans] = sort(chan_wise_coh, 'descend');
                top_chans = sorted_chans(1:6);

                coh_traces(p, c, i, :) = squeeze(mean( ...
                    coherence_data(ci, i, freq_idxs(i), top_chans, :), ...
                    [4], "omitnan"))';
            end
        end

    elseif channel_mode == "per_tag"
        if ~exist('coherence_data_per_tag', 'var')
            error("coherence_data_per_tag not found for %s. Re-run coherenceAll.m.", participants_list(p));
        end
        tag_win_start = dsearchn(t_array', -0.4);
        tag_win_end   = dsearchn(t_array', 1);

        for i = 1:n_tags
            chan_wise_coh = squeeze(mean( ...
                coherence_data_per_tag(i, freq_idxs(i), 1:64, tag_win_start:tag_win_end), ...
                [4], "omitnan"));
            [~, sorted_chans] = sort(chan_wise_coh, 'descend');
            top_chans = sorted_chans(1:6);

            for c = 1:n_cues_to_plot
                ci = cue_val_to_idx(cues_to_plot(c));
                coh_traces(p, c, i, :) = squeeze(mean( ...
                    coherence_data(ci, i, freq_idxs(i), top_chans, :), ...
                    [4], "omitnan"))';
            end
        end

    else
        error("Unknown channel_mode: " + channel_mode + ". Use ""per_cue"", ""overall"", or ""per_tag"".");
    end

    disp("Loaded " + participants_list(p));
end


%% Compute bootstrapped CIs

disp("Computing bootstrapped confidence intervals (" + num2str(n_boot) + " resamples)...");

% --- Grand average CIs ---
% coh_ci_lo/hi: (n_cues_to_plot x n_tags x timepoints)
coh_mean  = NaN(n_cues_to_plot, n_tags, length(time_low));
coh_ci_lo = NaN(n_cues_to_plot, n_tags, length(time_low));
coh_ci_hi = NaN(n_cues_to_plot, n_tags, length(time_low));

for c = 1:n_cues_to_plot
    for i = 1:n_tags
        traces = squeeze(coh_traces(:, c, i, :));  % (participants x timepoints)
        coh_mean(c, i, :) = mean(traces, 1, "omitnan");
        ci = bootci(n_boot, {@mean, traces}, 'Alpha', alpha);  % (2 x timepoints)
        coh_ci_lo(c, i, :) = ci(1, :);
        coh_ci_hi(c, i, :) = ci(2, :);
        disp("  Grand avg CI done: " + cue_labels(c) + " / " + tag_labels(i));
    end
end

% --- Difference CIs ---
% diff_ci_lo/hi: (n_diffs_to_plot x n_tags x timepoints)
diff_mean  = NaN(n_diffs_to_plot, n_tags, length(time_low));
diff_ci_lo = NaN(n_diffs_to_plot, n_tags, length(time_low));
diff_ci_hi = NaN(n_diffs_to_plot, n_tags, length(time_low));

for d = 1:n_diffs_to_plot
    for i = 1:n_tags
        traces = squeeze(diff_data_plot(:, :, i, d));  % (participants x timepoints)
        diff_mean(d, i, :) = mean(traces, 1, "omitnan");
        ci = bootci(n_boot, {@mean, traces}, 'Alpha', alpha);  % (2 x timepoints)
        diff_ci_lo(d, i, :) = ci(1, :);
        diff_ci_hi(d, i, :) = ci(2, :);
        disp("  Diff CI done: " + diff_plot_labels(d) + " / " + tag_labels(i));
    end
end

disp("Bootstrapping complete.");

% Compute shared y-axis range for all difference subplots, so that:
% (a) all difference subplots are directly comparable
% (b) significance dots appear at the same visual position
diff_y_min = min(diff_ci_lo(:));
diff_y_max = max(diff_ci_hi(:));
diff_y_pad = 0.1 * (diff_y_max - diff_y_min);  % 10% padding
diff_ylim = [diff_y_min - diff_y_pad, diff_y_max + diff_y_pad];
sig_y = diff_ylim(1) + 0.06 * diff(diff_ylim);  % fixed y-position for significance dots


%% Cluster permutation tests

% sig_masks: (n_diffs_to_plot x n_tags x timepoints)
% Each entry is 1 where a significant cluster was found (two-sided).
% cluster_info: cell(n_diffs_to_plot, n_tags) — struct arrays with fields
%   t_start, t_end, p_val, direction ('+' or '-') per significant cluster.
sig_masks    = zeros(n_diffs_to_plot, n_tags, length(time_low));
cluster_info = cell(n_diffs_to_plot, n_tags);

if run_cluster_test
    disp("Running two-sided cluster permutation tests (" + num2str(n_perm) + " permutations)...");

    for d = 1:n_diffs_to_plot
        for i = 1:n_tags
            traces   = squeeze(diff_data_plot(:, :, i, d));  % (participants x timepoints)
            clusters = struct('t_start', {}, 't_end', {}, 'p_val', {}, 'direction', {});

            % Positive clusters
            [sig_p, si_p, cs_p, Tmass_true_p, sig_mask_pos, ~, Tmass_perm_p, ~] = ...
                OneDimClusterPermutation(traces, min_cluster_size, n_perm, cluster_alpha, t_alpha);

            % Negative clusters (flip sign)
            [sig_n, si_n, cs_n, Tmass_true_n, sig_mask_neg, ~, Tmass_perm_n, ~] = ...
                OneDimClusterPermutation(-traces, min_cluster_size, n_perm, cluster_alpha, t_alpha);

            % Combined two-sided mask
            sig_masks(d, i, :) = sig_mask_pos | sig_mask_neg;

            % p-values for significant positive clusters (two-sided: min(1, 2*p_one_sided))
            for c = 1:length(sig_p)
                if sig_p(c)
                    p_val = min(1, 2 * sum(Tmass_perm_p >= Tmass_true_p(c)) / n_perm);
                    clusters(end+1) = struct( ...
                        't_start',   t_array(si_p(c)), ...
                        't_end',     t_array(si_p(c) + cs_p(c) - 1), ...
                        'p_val',     p_val, ...
                        'direction', '+'); %#ok<AGROW>
                end
            end

            % p-values for significant negative clusters (two-sided: min(1, 2*p_one_sided))
            for c = 1:length(sig_n)
                if sig_n(c)
                    p_val = min(1, 2 * sum(Tmass_perm_n >= Tmass_true_n(c)) / n_perm);
                    clusters(end+1) = struct( ...
                        't_start',   t_array(si_n(c)), ...
                        't_end',     t_array(si_n(c) + cs_n(c) - 1), ...
                        'p_val',     p_val, ...
                        'direction', '-'); %#ok<AGROW>
                end
            end

            cluster_info{d, i} = clusters;

            disp("  Cluster test done: " + diff_plot_labels(d) + " / " + tag_labels(i));
            for c = 1:length(clusters)
                p = clusters(c).p_val;
                if p == 0, p_str = sprintf("p < %.4f", 2/n_perm); else, p_str = sprintf("p = %.4f", p); end
                fprintf("    Cluster %d (%s): t = [%.3f, %.3f] s,  %s\n", ...
                    c, clusters(c).direction, clusters(c).t_start, clusters(c).t_end, p_str);
            end
        end
    end

    disp("Cluster permutation tests complete.");
end


%% Figure 1 — Overview

if plot_overview
    figure('Name', 'Overview');

    % Layout: 5-row x 3-col grid.
    % Row 1-2: grand average (2x height), Rows 3-5: difference traces.
    n_grid_rows = 2 + n_diffs_to_plot;  % 2 for grand avg + 1 per diff
    n_grid_cols = n_tags;

    for i = 1:n_tags

        % --- Grand average subplot (spans rows 1-2) ---
        subplot(n_grid_rows, n_grid_cols, [i, i + n_grid_cols]); hold on;
        ax = gca; set(ax, 'FontName', font_name);

        for c = 1:n_cues_to_plot
            % CI shading
            lo = squeeze(coh_ci_lo(c, i, :))';
            hi = squeeze(coh_ci_hi(c, i, :))';
            fill([t_array, fliplr(t_array)], [hi, fliplr(lo)], ...
                 cue_colors(cues_to_plot(c), :), ...
                 'FaceAlpha', 0.2, 'EdgeColor', 'none', ...
                 'HandleVisibility', 'off');

            % Mean trace
            plot(t_array, squeeze(coh_mean(c, i, :)), ...
                 'Color', cue_colors(cues_to_plot(c), :), ...
                 'LineWidth', 1.5, 'DisplayName', cue_labels(c));
        end

        xline(-0.5, 'k--', 'HandleVisibility', 'off');
        xline(0, 'k--', 'HandleVisibility', 'off');
        xregion(0.8, 1.5, FaceAlpha=0.2, HandleVisibility="off");
        xlabel("Time (s)"); ylabel("Coherence");
        title(tag_labels(i));
        legend('Location', 'northwest');
        hold off;

        % --- Difference subplots (one per diff pair) ---
        for d = 1:n_diffs_to_plot
            row = 2 + d;  % grid rows 3, 4, 5, ...
            subplot(n_grid_rows, n_grid_cols, (row - 1) * n_grid_cols + i); hold on;
            ax = gca; set(ax, 'FontName', font_name);

            % CI shading
            lo = squeeze(diff_ci_lo(d, i, :))';
            hi = squeeze(diff_ci_hi(d, i, :))';
            fill([t_array, fliplr(t_array)], [hi, fliplr(lo)], ...
                 diff_color, ...
                 'FaceAlpha', 0.2, 'EdgeColor', 'none', ...
                 'HandleVisibility', 'off');

            % Mean trace
            plot(t_array, squeeze(diff_mean(d, i, :)), ...
                 'Color', diff_color, 'LineWidth', 1.5);

            xline(-0.5, 'k--', 'HandleVisibility', 'off');
            xline(0, 'k--', 'HandleVisibility', 'off');
            yline(0, 'k-', 'HandleVisibility', 'off');
            xregion(0.8, 1.5, FaceAlpha=0.2, HandleVisibility="off");
            xlabel("Time (s)"); ylabel("\Delta Coherence");
            title(sprintf('\n%s', diff_plot_labels(d)));
            ylim(diff_ylim);

            % Significance bar (cluster permutation) with p-value labels
            if run_cluster_test
                mask = squeeze(sig_masks(d, i, :))';
                if any(mask)
                    sig_times = t_array(logical(mask));
                    plot(sig_times, repmat(sig_y, size(sig_times)), ...
                         '.', 'Color', [0 0.7 0], 'MarkerSize', 8, ...
                         'HandleVisibility', 'off');
                end
            end

            hold off;
        end
    end

    sgtitle("Grand Average Coherence & Difference Traces");
end


%% Figures 2-4 — Per-tag

if plot_per_tag
    for i = 1:n_tags

        figure('Name', tag_labels(i));

        % Layout: n_diffs_to_plot rows x 2 cols.
        % Left column: grand average spanning all rows.
        % Right column: one difference subplot per row.
        n_rows = n_diffs_to_plot;

        % --- Grand average (left, spanning all rows) ---
        subplot(n_rows, 2, 1:2:n_rows*2); hold on;
        ax = gca; set(ax, 'FontName', font_name);

        for c = 1:n_cues_to_plot
            % CI shading
            lo = squeeze(coh_ci_lo(c, i, :))';
            hi = squeeze(coh_ci_hi(c, i, :))';
            fill([t_array, fliplr(t_array)], [hi, fliplr(lo)], ...
                 cue_colors(cues_to_plot(c), :), ...
                 'FaceAlpha', 0.2, 'EdgeColor', 'none', ...
                 'HandleVisibility', 'off');

            % Mean trace
            plot(t_array, squeeze(coh_mean(c, i, :)), ...
                 'Color', cue_colors(cues_to_plot(c), :), ...
                 'LineWidth', 1.5, 'DisplayName', cue_labels(c));
        end

        xline(-0.5, 'k--', 'HandleVisibility', 'off');
        xline(0, 'k--', 'HandleVisibility', 'off');
        xregion(0.8, 1.5, FaceAlpha=0.2, HandleVisibility="off");
        xlabel("Time (s)"); ylabel("Coherence");
        title("Grand Average");
        legend('Location', 'northwest');
        hold off;

        % --- Difference subplots (right column, stacked) ---
        for d = 1:n_diffs_to_plot
            subplot(n_rows, 2, d * 2); hold on;
            ax = gca; set(ax, 'FontName', font_name);

            % CI shading
            lo = squeeze(diff_ci_lo(d, i, :))';
            hi = squeeze(diff_ci_hi(d, i, :))';
            fill([t_array, fliplr(t_array)], [hi, fliplr(lo)], ...
                 diff_color, ...
                 'FaceAlpha', 0.2, 'EdgeColor', 'none', ...
                 'HandleVisibility', 'off');

            % Mean trace
            plot(t_array, squeeze(diff_mean(d, i, :)), ...
                 'Color', diff_color, 'LineWidth', 1.5);

            xline(-0.5, 'k--', 'HandleVisibility', 'off');
            xline(0, 'k--', 'HandleVisibility', 'off');
            yline(0, 'k-', 'HandleVisibility', 'off');
            xregion(0.8, 1.5, FaceAlpha=0.2, HandleVisibility="off");
            xlabel("Time (s)"); ylabel("\Delta Coherence");
            title(diff_plot_labels(d));
            ylim(diff_ylim);

            % Significance bar (cluster permutation) with p-value labels
            if run_cluster_test
                mask = squeeze(sig_masks(d, i, :))';
                if any(mask)
                    sig_times = t_array(logical(mask));
                    plot(sig_times, repmat(sig_y, size(sig_times)), ...
                         '.', 'Color', [0 0.7 0], 'MarkerSize', 8, ...
                         'HandleVisibility', 'off');
                end
            end

            hold off;
        end

        sgtitle(tag_labels(i) + " (" + num2str(tagged_freqs(i)) + " Hz)");
    end
end
