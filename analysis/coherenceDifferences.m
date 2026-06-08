%% coherenceDifferences.m
% =========================================================================
% Computes pairwise cue-condition difference traces from precomputed
% coherence data (saved by coherenceAll.m) and saves them to a single
% .mat file for downstream plotting or analysis.
%
% For each participant, for each tagged frequency, the coherence at the
% closest spectrogram frequency is extracted, averaged across the top 6
% channels, and then pairwise differences between cue conditions are
% computed.
%
% REQUIREMENTS:
%   - Coherence data must have been computed and saved by coherenceAll.m
%     (files: <participant>/analysis/coherence_data_all.mat)
%   - Signal parameters below (trial_window, f_s, downsample_factor, freq,
%     tagged_freqs, cue_values) must match those used in coherenceAll.m.
%
% PARAMETERS:
%   dir_data       - path to participant data folders
%   output_file    - full path (including filename) for the output .mat file
%   participants   - string array of participant IDs to process, or
%                    ["all"] to auto-detect all participants with existing
%                    coherence_data_all.mat files in dir_data.
%   diff_pairs     - Nx2 matrix of cue VALUES to subtract row-wise (A - B).
%                    Default: all 6 ordered permutations of cues [1, 2, 3].
%   diff_labels    - optional string array of custom labels (one per row of
%                    diff_pairs). Leave empty [] to auto-generate from
%                    cue_labels_map.
%   cue_labels_map - containers.Map mapping cue values to display names.
%                    Used for auto-generating diff_labels.
%   channel_mode   - "per_cue"  : select top 6 channels independently for
%                                 each cue condition (default)
%                    "overall"  : use top 6 channels from cue 0 (overall /
%                                 all trials) for all conditions
%
% OUTPUT (.mat file at output_file):
%   diff_data         - 4D matrix (participants x timepoints x tagged_freqs
%                      x differences)
%   diff_pairs        - Nx2 matrix of cue value pairs that were subtracted
%   diff_labels       - string array of labels for each difference
%   tagged_freqs      - tagged frequency values [65.45, 62.6, 60]
%   t_array           - time axis vector (seconds)
%   participants_list - resolved string array of participant IDs
%   channel_mode      - which channel selection mode was used
%
% =========================================================================

%% Settings
clear all; close all; clc

% --- User parameters (change these) ---

% Data path (where participant folders with saved coherence data live)
dir_data = "<path_to_data>/";

% Output file (full path including filename)
output_file = "<path_to_output>/";

% Participants to process.
% Specify a list like ["DD", "EE", "FF"] or use ["all"] to auto-detect
% all participants with an existing coherence_data_all.mat file.
participants = ["all"];

% Difference pairs: Nx2 matrix of cue VALUES to subtract (row-wise: A - B).
% Default: all 6 ordered permutations of cues 1, 2, 3.
diff_pairs = [1, 2;  ...  % Inner - Outer
              1, 3;  ...  % Inner - Both
              2, 1;  ...  % Outer - Inner
              2, 3;  ...  % Outer - Both
              3, 1;  ...  % Both  - Inner
              3, 2];      % Both  - Outer

% Custom labels for each difference (one per row of diff_pairs).
% Leave empty [] to auto-generate from cue_labels_map.
diff_labels = [];

% Mapping from cue values to display names (used for auto-generating labels)
cue_labels_map = containers.Map( ...
    {0, 1, 2, 3}, ...
    {"Overall", "Inner", "Outer", "Both"});

% Channel selection mode:
%   "per_cue"  - select top 6 channels independently for each cue
%                condition. Each side of the subtraction uses its own
%                best channels.
%   "overall"  - use top 6 channels from cue 0 (overall / all trials)
%                for all conditions. Both sides of every subtraction
%                share the same channel set.
%   "per_tag"  - trial-balanced: uses coherence_data_per_tag saved by
%                coherenceAll.m (equal-weight average across cues 1,2,3,
%                each subsampled to n_min trials). Top 6 channels are the
%                same for all cue conditions within a tagged frequency.
%
% NOTE: When channel_mode = "per_cue", each side of the subtraction uses
% its own top-6 channel selection. This may introduce bias from
% condition-specific channel selection.
channel_mode = "per_tag";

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
n_diffs = size(diff_pairs, 1);


%% Resolve participants

if isscalar(participants) && participants == "all" %#ok<BDSCI>
    % Auto-detect: scan dir_data for subdirectories containing
    % analysis/coherence_data_all.mat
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

if ~exist('diff_labels', 'var') || isempty(diff_labels) || length(diff_labels) < n_diffs
    diff_labels = strings(1, n_diffs);
    for d = 1:n_diffs
        label_a = cue_labels_map(diff_pairs(d, 1));
        label_b = cue_labels_map(diff_pairs(d, 2));
        diff_labels(d) = label_a + " - " + label_b;
    end
end

disp("Difference pairs:");
for d = 1:n_diffs
    disp("  " + num2str(d) + ". " + diff_labels(d) + ...
         " (cue " + num2str(diff_pairs(d,1)) + " - cue " + num2str(diff_pairs(d,2)) + ")");
end
disp("Channel mode: " + channel_mode);


%% Load data and compute differences

% Output matrix: (participants x timepoints x tagged_freqs x differences)
diff_data = NaN(n_participants, length(time_low), length(tagged_freqs), n_diffs);

% Determine which cue values are needed
cues_needed = unique(diff_pairs(:));

% Map cue value -> index in dim 1 of coherence_data
cue_val_to_idx = containers.Map(num2cell(cue_values), num2cell(1:n_cues));

for p = 1:n_participants

    tic;
    disp("*** " + participants_list(p) + " ***");
    load([char(dir_data + "/" + participants_list(p) + "/analysis/coherence_data_all")]);

    % --- Channel selection ---
    % cue_traces: store the extracted trace per cue value and tagged freq
    % Shape per entry: (1 x timepoints)
    cue_traces = containers.Map('KeyType', 'char', 'ValueType', 'any');

    if channel_mode == "overall"
        % Use top 6 channels from cue 0 (overall) for all conditions
        overall_cue_idx = cue_val_to_idx(0);

        for i = 1:length(tagged_freqs)
            % Rank channels by mean coherence at the tagged frequency from
            % -0.4s to 1s 
            chan_wise_coh = squeeze(mean( ...
                coherence_data(overall_cue_idx, i, freq_idxs(i), 1:64, ...
                dsearchn(t_array', -0.4):dsearchn(t_array', 1)), [5], "omitnan"));
            [~, sorted_chans] = sort(chan_wise_coh, 'descend');
            top_chans = sorted_chans(1:6);

            % Extract traces for all needed cue conditions using these channels
            for c = 1:length(cues_needed)
                cv = cues_needed(c);
                ci = cue_val_to_idx(cv);
                key = num2str(cv) + "_" + num2str(i);
                % Average across top 6 channels, select tagged frequency row
                cue_traces(char(key)) = squeeze(mean( ...
                    coherence_data(ci, i, freq_idxs(i), top_chans, :), ...
                    [4], "omitnan"))';
            end
        end

    elseif channel_mode == "per_cue"
        % Select top 6 channels independently for each cue condition
        for i = 1:length(tagged_freqs)
            for c = 1:length(cues_needed)
                cv = cues_needed(c);
                ci = cue_val_to_idx(cv);
                key = num2str(cv) + "_" + num2str(i);

                % Rank channels by mean coherence at the tagged frequency 
                % from -0.4s to 1s 
                chan_wise_coh = squeeze(mean( ...
                    coherence_data(ci, i, freq_idxs(i), 1:64, ...
                    dsearchn(t_array', -0.4):dsearchn(t_array', 1)), [5], "omitnan"));
                [~, sorted_chans] = sort(chan_wise_coh, 'descend');
                top_chans = sorted_chans(1:6);

                % Average across top 6 channels, select tagged frequency row
                cue_traces(char(key)) = squeeze(mean( ...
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

        for i = 1:length(tagged_freqs)
            % Rank channels using trial-balanced coherence over tagging window
            chan_wise_coh = squeeze(mean( ...
                coherence_data_per_tag(i, freq_idxs(i), 1:64, tag_win_start:tag_win_end), ...
                [4], "omitnan"));
            [~, sorted_chans] = sort(chan_wise_coh, 'descend');
            top_chans = sorted_chans(1:6);

            % Extract traces for all needed cue conditions using shared channels
            for c = 1:length(cues_needed)
                cv = cues_needed(c);
                ci = cue_val_to_idx(cv);
                key = num2str(cv) + "_" + num2str(i);
                cue_traces(char(key)) = squeeze(mean( ...
                    coherence_data(ci, i, freq_idxs(i), top_chans, :), ...
                    [4], "omitnan"))';
            end
        end

    else
        error("Unknown channel_mode: " + channel_mode + ". Use ""per_cue"", ""overall"", or ""per_tag"".");
    end

    % --- Compute differences ---
    for i = 1:length(tagged_freqs)
        for d = 1:n_diffs
            key_a = char(num2str(diff_pairs(d,1)) + "_" + num2str(i));
            key_b = char(num2str(diff_pairs(d,2)) + "_" + num2str(i));
            diff_data(p, :, i, d) = cue_traces(key_a) - cue_traces(key_b);
        end
    end

    elapsed = toc;
    disp("Done in " + num2str(round(elapsed, 1)) + " sec.");
end


%% Save

disp("Saving to " + output_file);
save(char(output_file), 'diff_data', 'diff_pairs', 'diff_labels', ...
     'tagged_freqs', 't_array', 'participants_list', 'channel_mode', '-v7.3');
disp("Saved successfully.");
