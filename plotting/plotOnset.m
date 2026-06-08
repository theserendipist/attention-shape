%% plotOnset.m
% =========================================================================
% Plotting script for early vs late onset coherence traces and pairwise
% cue-condition difference traces with bootstrapped confidence intervals.
%
% Produces the same figure types as plotDiffs.m, once for early onset and
% once for late onset:
%   1. Overview figure — 3 columns (one per tagged frequency), grand
%      average coherence traces on top (2x height) and difference traces
%      below (one subplot per difference pair).
%   2. Per-tag figures — one figure per tagged frequency, grand average
%      on the left (full height) and difference traces stacked on the right.
%
% Data source: coherence_data_onset saved by coherenceOnset.m.
%   Shape: (n_noncue0 x n_onset x n_tags x n_channels x n_timepoints)
%   onset dim: 1 = early (<= median delay), 2 = late (> median delay)
%
% Channel selection: for each participant and tagged frequency, the top 6
% channels are identified from the mean coherence averaged over ALL cue
% conditions AND both onset halves within the tagging window. The same 6
% channels are then used for every (cue, onset) combination within that
% tagged frequency, keeping all comparisons on a common basis.
%
% REQUIREMENTS:
%   - coherence_data_onset.mat must exist for each participant
%     (<participant>/analysis/coherence_data_onset.mat, saved by
%     coherenceOnset.m).
%   - Signal parameters below must match those used in coherenceOnset.m.
%   - OneDimClusterPermutation must be on the MATLAB path if
%     run_cluster_test = 1.
%
% PARAMETERS:
%   dir_data         - path to participant data folders
%   participants     - string array of participant IDs, or ["all"]
%   cues_to_plot     - cue VALUES for the grand average (e.g. [1,2,3])
%   cue_labels       - legend labels (one per cues_to_plot entry)
%   diffs_to_plot    - Nx2 matrix of cue VALUES (row-wise: A - B)
%   diff_plot_labels - optional custom labels; auto-generated if empty
%   tag_labels       - column/figure titles (one per tagged_freqs entry)
%   onset_labels     - display names for the two onset halves
%   channel_window   - [start, end] in seconds for channel selection
%   n_boot           - number of bootstrap resamples (default 5000)
%   alpha            - CI level (default 0.05 = 95% CI)
%   plot_overview    - 1 = draw overview figures, 0 = skip
%   plot_per_tag     - 1 = draw per-tag figures, 0 = skip
%   run_cluster_test - 1 = run two-sided cluster permutation test, 0 = skip
%   n_perm           - number of permutations (default 2000)
%   cluster_alpha    - alpha per tail (default 0.025 = two-sided 0.05)
%   t_alpha          - alpha for t-tests in permutation tests
%   min_cluster_size - minimum cluster size in samples
%
% =========================================================================

%% Settings
clear all; close all; clc
addpath('../helpers/');

% Data path
dir_data = "<path_to_data>/";

% Participants
participants = ["AA", "CC", "DD", "EE", "FF", "GG", "HH", "II", "JJ", "KK", "LL", ...
                "NN", "OO", "PP", "QQ", "SS", "TT", "UU", "VV", "XX", "YY"];

% Cue conditions to include in grand average traces
cues_to_plot = [1, 2, 3];
cue_labels   = ["Inner", "Outer", "Both"];

% Difference pairs (Nx2 matrix of cue VALUES, row-wise: A - B)
diffs_to_plot = [1, 2;  ...  % Inner - Outer
                 1, 3;  ...  % Inner - Both
                 2, 3];      % Outer - Both

% Custom difference subplot labels (leave [] to auto-generate)
diff_plot_labels = [];

% Column / figure titles (one per tagged frequency)
tag_labels = ["Inner Circle", "Middle Circle", "Outer Circle"];

% Onset half labels (must be length 2: early first, late second)
onset_labels = ["Early Onset", "Late Onset"];

% Mapping from cue values to display names (for auto-generating labels)
cue_labels_map = containers.Map( ...
    {1, 2, 3}, ...
    {"Inner", "Outer", "Both"});

% Time window used to rank channels (seconds)
channel_window = [-0.4, 1];

% Bootstrap parameters
n_boot = 5000;
alpha  = 0.05;

% Which figures to draw
plot_overview = 1;
plot_per_tag  = 1;

% Cluster permutation test parameters
run_cluster_test = 1;
n_perm           = 2000;
cluster_alpha    = 0.025;
t_alpha          = 0.10;
min_cluster_size = 0.01/2048;

% Style
font_name  = 'Nexa-Bold';
cue_colors = lines(max(cues_to_plot));
diff_color = [0.2, 0.2, 0.2];

% --- Inherited parameters (must match coherenceOnset.m) ---
trial_window      = [-1.5, 1.5];
f_s               = 2048;
downsample_factor = 8;
dt                = 1/f_s; t_f = sum(abs(trial_window));
tagged_freqs      = [65.45, 62.6, 60];

time     = (0:dt:t_f-dt)';
time_low = time(1:downsample_factor:end);
t_array  = linspace(trial_window(1), trial_window(2), length(time_low));

n_onset          = 2;
n_tags           = length(tagged_freqs);
n_cues_to_plot   = length(cues_to_plot);
n_diffs_to_plot  = size(diffs_to_plot, 1);

chan_win_start = dsearchn(t_array', channel_window(1));
chan_win_end   = dsearchn(t_array', channel_window(2));


%% Resolve participants

if isscalar(participants) && participants == "all" %#ok<BDSCI>
    all_dirs = dir(char(dir_data));
    participants_list = string.empty;
    for d = 1:length(all_dirs)
        if all_dirs(d).isdir && ~startsWith(all_dirs(d).name, '.') && ~startsWith(all_dirs(d).name, '_')
            coh_file = fullfile(dir_data, all_dirs(d).name, "analysis", "coherence_data_onset.mat");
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

if isempty(diff_plot_labels) || length(diff_plot_labels) < n_diffs_to_plot
    diff_plot_labels = strings(1, n_diffs_to_plot);
    for d = 1:n_diffs_to_plot
        diff_plot_labels(d) = cue_labels_map(diffs_to_plot(d,1)) + " - " + cue_labels_map(diffs_to_plot(d,2));
    end
end

if isempty(tag_labels) || length(tag_labels) < n_tags
    tag_labels = strings(1, n_tags);
    for t = 1:n_tags
        tag_labels(t) = num2str(tagged_freqs(t)) + " Hz";
    end
end


%% Load data and extract traces

% coh_traces:  (n_participants x n_onset x n_cues_to_plot x n_tags x n_timepoints)
% diff_traces: (n_participants x n_onset x n_diffs_to_plot x n_tags x n_timepoints)
coh_traces  = NaN(n_participants, n_onset, n_cues_to_plot, n_tags, length(time_low));
diff_traces = NaN(n_participants, n_onset, n_diffs_to_plot, n_tags, length(time_low));

disp("Loading coherence data...");

for p = 1:n_participants

    loaded = load(char(dir_data + "/" + participants_list(p) + "/analysis/coherence_data_onset"));
    onset_cue_values = loaded.onset_cue_values; % (1 x n_noncue0) cue values for dim 1

    % Verify that all requested cues are present in the saved file
    for c = 1:n_cues_to_plot
        if ~any(onset_cue_values == cues_to_plot(c))
            error("Cue %d not found in coherence_data_onset for participant %s.", ...
                cues_to_plot(c), participants_list(p));
        end
    end

    for i = 1:n_tags

        % Channel selection: average over all cues (dim 1) and both onsets
        % (dim 2) within the tagging window → (n_channels x n_timepoints)
        % Shape of coherence_data_onset: (n_noncue0 x n_onset x n_tags x n_ch x n_tp)
        avg_coh = squeeze(mean(loaded.coherence_data_onset(:, :, i, :, :), [1, 2], "omitnan"));
        % avg_coh: (n_channels x n_timepoints)

        chan_wise = mean(avg_coh(1:64, chan_win_start:chan_win_end), 2, "omitnan");
        [~, sorted_chans] = sort(chan_wise, 'descend');
        top_chans = sorted_chans(1:6);

        % Extract per-onset, per-cue traces averaged over top 6 channels
        for ons = 1:n_onset
            for c = 1:n_cues_to_plot
                ci = find(onset_cue_values == cues_to_plot(c), 1);
                coh_traces(p, ons, c, i, :) = squeeze(mean( ...
                    loaded.coherence_data_onset(ci, ons, i, top_chans, :), ...
                    4, "omitnan"))';
            end
        end

    end % tag loop

    disp("  Loaded " + participants_list(p));
end

% Compute difference traces: A - B per participant, onset, tag
for p = 1:n_participants
    for ons = 1:n_onset
        for d = 1:n_diffs_to_plot
            ca = find(cues_to_plot == diffs_to_plot(d, 1), 1);
            cb = find(cues_to_plot == diffs_to_plot(d, 2), 1);
            diff_traces(p, ons, d, :, :) = ...
                squeeze(coh_traces(p, ons, ca, :, :)) - squeeze(coh_traces(p, ons, cb, :, :));
        end
    end
end


%% Bootstrap CIs and cluster permutation tests — per onset

% Storage: indexed by onset
%   coh_mean/ci:  (n_onset x n_cues_to_plot x n_tags x n_timepoints)
%   diff_mean/ci: (n_onset x n_diffs_to_plot x n_tags x n_timepoints)
%   sig_masks:    (n_onset x n_diffs_to_plot x n_tags x n_timepoints)

coh_mean  = NaN(n_onset, n_cues_to_plot, n_tags, length(time_low));
coh_ci_lo = NaN(n_onset, n_cues_to_plot, n_tags, length(time_low));
coh_ci_hi = NaN(n_onset, n_cues_to_plot, n_tags, length(time_low));

diff_mean  = NaN(n_onset, n_diffs_to_plot, n_tags, length(time_low));
diff_ci_lo = NaN(n_onset, n_diffs_to_plot, n_tags, length(time_low));
diff_ci_hi = NaN(n_onset, n_diffs_to_plot, n_tags, length(time_low));

sig_masks    = zeros(n_onset, n_diffs_to_plot, n_tags, length(time_low));
cluster_info = cell(n_onset, n_diffs_to_plot, n_tags);

for ons = 1:n_onset

    disp("--- " + onset_labels(ons) + ": bootstrapping (" + num2str(n_boot) + " resamples) ---");

    % Grand average CIs
    for c = 1:n_cues_to_plot
        for i = 1:n_tags
            traces = squeeze(coh_traces(:, ons, c, i, :)); % (participants x timepoints)
            coh_mean(ons, c, i, :) = mean(traces, 1, "omitnan");
            ci = bootci(n_boot, {@mean, traces}, 'Alpha', alpha);
            coh_ci_lo(ons, c, i, :) = ci(1, :);
            coh_ci_hi(ons, c, i, :) = ci(2, :);
            disp("  CI done: " + cue_labels(c) + " / " + tag_labels(i));
        end
    end

    % Difference CIs
    for d = 1:n_diffs_to_plot
        for i = 1:n_tags
            traces = squeeze(diff_traces(:, ons, d, i, :)); % (participants x timepoints)
            diff_mean(ons, d, i, :) = mean(traces, 1, "omitnan");
            ci = bootci(n_boot, {@mean, traces}, 'Alpha', alpha);
            diff_ci_lo(ons, d, i, :) = ci(1, :);
            diff_ci_hi(ons, d, i, :) = ci(2, :);
            disp("  Diff CI done: " + diff_plot_labels(d) + " / " + tag_labels(i));
        end
    end

    % Cluster permutation tests
    if run_cluster_test
        disp("  Running cluster permutation tests (" + num2str(n_perm) + " perms)...");
        for d = 1:n_diffs_to_plot
            for i = 1:n_tags
                traces   = squeeze(diff_traces(:, ons, d, i, :));
                clusters = struct('t_start', {}, 't_end', {}, 'p_val', {}, 'direction', {});

                [sig_p, si_p, cs_p, Tmass_true_p, sig_mask_pos, ~, Tmass_perm_p, ~] = ...
                    OneDimClusterPermutation(traces, min_cluster_size, n_perm, cluster_alpha, t_alpha);
                [sig_n, si_n, cs_n, Tmass_true_n, sig_mask_neg, ~, Tmass_perm_n, ~] = ...
                    OneDimClusterPermutation(-traces, min_cluster_size, n_perm, cluster_alpha, t_alpha);

                sig_masks(ons, d, i, :) = sig_mask_pos | sig_mask_neg;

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

                cluster_info{ons, d, i} = clusters;

                disp("  Cluster done: " + diff_plot_labels(d) + " / " + tag_labels(i));
                for c = 1:length(clusters)
                    p = clusters(c).p_val;
                    if p == 0, p_str = sprintf("p < %.4f", 2/n_perm); else, p_str = sprintf("p = %.4f", p); end
                    fprintf("    Cluster %d (%s): t = [%.3f, %.3f] s,  %s\n", ...
                        c, clusters(c).direction, clusters(c).t_start, clusters(c).t_end, p_str);
                end
            end
        end
    end

end % onset loop (stats)

% Shared y-axis limits across all difference subplots and both onsets
diff_y_min = min(diff_ci_lo(:));
diff_y_max = max(diff_ci_hi(:));
diff_y_pad = 0.1 * (diff_y_max - diff_y_min);
diff_ylim  = [diff_y_min - diff_y_pad, diff_y_max + diff_y_pad];
sig_y      = diff_ylim(1) + 0.06 * diff(diff_ylim);


%% Figures — one set per onset

for ons = 1:n_onset

    %% Overview figure

    if plot_overview
        figure('Name', onset_labels(ons) + " — Overview");

        n_grid_rows = 2 + n_diffs_to_plot;
        n_grid_cols = n_tags;

        for i = 1:n_tags

            % Grand average subplot (spans rows 1-2)
            subplot(n_grid_rows, n_grid_cols, [i, i + n_grid_cols]); hold on;
            ax = gca; set(ax, 'FontName', font_name);

            for c = 1:n_cues_to_plot
                lo = squeeze(coh_ci_lo(ons, c, i, :))';
                hi = squeeze(coh_ci_hi(ons, c, i, :))';
                fill([t_array, fliplr(t_array)], [hi, fliplr(lo)], ...
                     cue_colors(cues_to_plot(c), :), ...
                     'FaceAlpha', 0.2, 'EdgeColor', 'none', 'HandleVisibility', 'off');
                plot(t_array, squeeze(coh_mean(ons, c, i, :)), ...
                     'Color', cue_colors(cues_to_plot(c), :), ...
                     'LineWidth', 1.5, 'DisplayName', cue_labels(c));
            end

            xline(-0.5, 'k--', 'HandleVisibility', 'off');
            xline(0,    'k--', 'HandleVisibility', 'off');
            xregion(0.8, 1.5, FaceAlpha=0.2, HandleVisibility="off");
            xlabel("Time (s)"); ylabel("Coherence");
            title(tag_labels(i));
            legend('Location', 'northwest');
            hold off;

            % Difference subplots
            for d = 1:n_diffs_to_plot
                row = 2 + d;
                subplot(n_grid_rows, n_grid_cols, (row - 1) * n_grid_cols + i); hold on;
                ax = gca; set(ax, 'FontName', font_name);

                lo = squeeze(diff_ci_lo(ons, d, i, :))';
                hi = squeeze(diff_ci_hi(ons, d, i, :))';
                fill([t_array, fliplr(t_array)], [hi, fliplr(lo)], ...
                     diff_color, 'FaceAlpha', 0.2, 'EdgeColor', 'none', 'HandleVisibility', 'off');
                plot(t_array, squeeze(diff_mean(ons, d, i, :)), ...
                     'Color', diff_color, 'LineWidth', 1.5);

                xline(-0.5, 'k--', 'HandleVisibility', 'off');
                xline(0,    'k--', 'HandleVisibility', 'off');
                yline(0,    'k-',  'HandleVisibility', 'off');
                xregion(0.8, 1.5, FaceAlpha=0.2, HandleVisibility="off");
                xlabel("Time (s)"); ylabel("\Delta Coherence");
                title(sprintf('\n%s', diff_plot_labels(d)));
                ylim(diff_ylim);

                if run_cluster_test
                    mask = squeeze(sig_masks(ons, d, i, :))';
                    if any(mask)
                        sig_times = t_array(logical(mask));
                        plot(sig_times, repmat(sig_y, size(sig_times)), ...
                             '.', 'Color', [0 0.7 0], 'MarkerSize', 8, 'HandleVisibility', 'off');
                    end
                end

                hold off;
            end
        end

        sgtitle(onset_labels(ons) + " — Grand Average Coherence & Difference Traces");
    end


    %% Per-tag figures

    if plot_per_tag
        for i = 1:n_tags

            figure('Name', onset_labels(ons) + " — " + tag_labels(i));
            n_rows = n_diffs_to_plot;

            % Grand average (left column, spanning all rows)
            subplot(n_rows, 2, 1:2:n_rows*2); hold on;
            ax = gca; set(ax, 'FontName', font_name);

            for c = 1:n_cues_to_plot
                lo = squeeze(coh_ci_lo(ons, c, i, :))';
                hi = squeeze(coh_ci_hi(ons, c, i, :))';
                fill([t_array, fliplr(t_array)], [hi, fliplr(lo)], ...
                     cue_colors(cues_to_plot(c), :), ...
                     'FaceAlpha', 0.2, 'EdgeColor', 'none', 'HandleVisibility', 'off');
                plot(t_array, squeeze(coh_mean(ons, c, i, :)), ...
                     'Color', cue_colors(cues_to_plot(c), :), ...
                     'LineWidth', 1.5, 'DisplayName', cue_labels(c));
            end

            xline(-0.5, 'k--', 'HandleVisibility', 'off');
            xline(0,    'k--', 'HandleVisibility', 'off');
            xregion(0.8, 1.5, FaceAlpha=0.2, HandleVisibility="off");
            xlabel("Time (s)"); ylabel("Coherence");
            title("Grand Average");
            legend('Location', 'northwest');
            hold off;

            % Difference subplots (right column, stacked)
            for d = 1:n_diffs_to_plot
                subplot(n_rows, 2, d * 2); hold on;
                ax = gca; set(ax, 'FontName', font_name);

                lo = squeeze(diff_ci_lo(ons, d, i, :))';
                hi = squeeze(diff_ci_hi(ons, d, i, :))';
                fill([t_array, fliplr(t_array)], [hi, fliplr(lo)], ...
                     diff_color, 'FaceAlpha', 0.2, 'EdgeColor', 'none', 'HandleVisibility', 'off');
                plot(t_array, squeeze(diff_mean(ons, d, i, :)), ...
                     'Color', diff_color, 'LineWidth', 1.5);

                xline(-0.5, 'k--', 'HandleVisibility', 'off');
                xline(0,    'k--', 'HandleVisibility', 'off');
                yline(0,    'k-',  'HandleVisibility', 'off');
                xregion(0.8, 1.5, FaceAlpha=0.2, HandleVisibility="off");
                xlabel("Time (s)"); ylabel("\Delta Coherence");
                title(diff_plot_labels(d));
                ylim(diff_ylim);

                if run_cluster_test
                    mask = squeeze(sig_masks(ons, d, i, :))';
                    if any(mask)
                        sig_times = t_array(logical(mask));
                        plot(sig_times, repmat(sig_y, size(sig_times)), ...
                             '.', 'Color', [0 0.7 0], 'MarkerSize', 8, 'HandleVisibility', 'off');
                    end
                end

                hold off;
            end

            sgtitle(onset_labels(ons) + " — " + tag_labels(i) + " (" + num2str(tagged_freqs(i)) + " Hz)");
        end
    end

end % onset loop (figures)
