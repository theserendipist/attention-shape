%% coherenceOnset.m
% =========================================================================
% Computes trial-balanced coherence at tagged frequencies only, with an
% early/late onset split based on a median split of target delay
% (trialinfo(:,7)) within each (participant, cue, tagged-frequency) group.
%
% Derived from coherenceAll.m. Key differences vs the original:
%
%   1. Coherence is computed only at the tagged stimulus frequencies
%      (no spectrogram / freq loop), which greatly reduces runtime.
%   2. Trial balancing mirrors the per_tag section of coherenceAll.m:
%      within each tagged frequency, all non-zero cue conditions are
%      subsampled to n_min trials (same seeded RNG as coherenceAll).
%   3. Each cue's balanced trial set is further split into early (delay
%      <= median) and late (delay > median) halves using trialinfo(:,7).
%      The median trial goes to early; if n_min is odd the early half has
%      one extra trial.
%   4. Output is coherence_data_onset: a 5-D trial-balanced matrix with
%      dimensions (n_noncue0 x n_onset x n_tags x n_channels x n_timepoints).
%      This is the primary input for onset-split plotting scripts.
%
% Because trial counts within each (cue, onset) cell are equal by
% construction (within +-1 for odd n_min), the same top-6 channel
% selection criterion (average over all cue x onset cells per tag) can
% be applied consistently in downstream plotting scripts.
%
% REQUIREMENTS:
%   - Preprocessed data: <participant>/<participant>_preprocessed.mat
%     containing data_temp_3 with fields .trial and .trialinfo.
%   - FieldTrip on MATLAB path (ft_defaults, ft_preproc_bandpassfilter).
%   - coherence.m and any other helpers/ on the MATLAB path.
%
% PARAMETERS (edit in Settings section below):
%   dir_data           - path to participant data folders
%   dir_saving         - path where output is saved
%   participants       - string array of IDs, or ["all"] to auto-detect
%   trial_window       - [start, end] of epoch in seconds
%   baseline_time      - [start, end] of baseline window in seconds
%   f_s                - original sampling rate (Hz)
%   downsample_factor  - integer downsampling ratio
%   tagged_freqs       - vector of tagged stimulus frequencies (Hz)
%   cue_values         - cue condition codes; 0 = overall (used for
%                        n_trials_per_cue bookkeeping only)
%   delta              - half-width of bandpass filter (Hz)
%   saving             - 1 = save output, 0 = skip
%
% OUTPUT (per participant, saved to <dir_saving>/<ID>/analysis/):
%   coherence_data_onset  - 5-D matrix
%                           (n_noncue0 x n_onset x n_tags x
%                            n_channels x n_timepoints)
%                           Trial-balanced coherence split by onset.
%                           Onset dim: 1 = early (<= median delay),
%                                      2 = late  (>  median delay).
%   onset_cue_values      - (1 x n_noncue0) cue values for dim 1
%   n_min_per_tag         - (1 x n_tags) n_min trial count used per tag
%   n_trials_per_cue      - (1 x n_cues) total trials per cue condition
%   cue_values            - the full cue_values vector used
%
% =========================================================================

%% Settings
clear all; close all; clc
% addpath(genpath('<path_to_data>/'))  % not needed; add helpers via addpath below
addpath('../helpers/')
addpath('<path_to_fieldtrip>'); ft_defaults;

% Participants to process.
% Specify a list like ["DD", "EE", "FF"] or use ["all"] to auto-detect.
participants = ["all"];

dir_data   = "<path_to_data>/";
dir_saving = "<path_to_data>/";

% Parameters
trial_window      = [-1.5, 1.5]; baseline_time = [-1.5, -1];
f_s               = 2048; % Hz
downsample_factor = 8;
dt                = 1/f_s; t_f = sum(abs(trial_window));
tagged_freqs      = [65.45, 62.6, 60]; % Hz
delta             = 1.9; % Hz, bandpass half-width

% Cue conditions. 0 is reserved for overall (counted but not used in
% trial-balanced onset computation). Non-zero values must match
% data_temp_3.trialinfo(:, 5).
cue_values = [0, 1, 2, 3];
n_cues     = length(cue_values);

saving = 1;

% Derived arrays
time       = (0:dt:t_f-dt)';
time_low   = time(1:downsample_factor:end);
t_array    = linspace(trial_window(1), trial_window(2), length(time_low));
ds_indices = 1:downsample_factor:length(time);

n_onset       = 2; % 1 = early, 2 = late
n_tags        = length(tagged_freqs);
noncue0_mask  = cue_values ~= 0;
noncue0_idxs  = find(noncue0_mask);
onset_cue_values = cue_values(noncue0_mask);
n_noncue0     = sum(noncue0_mask);


%% Resolve participants

if isscalar(participants) && participants == "all" %#ok<BDSCI>
    all_dirs = dir(char(dir_data));
    participants_list = string.empty;
    for d = 1:length(all_dirs)
        if all_dirs(d).isdir && ~startsWith(all_dirs(d).name, '.') && ~startsWith(all_dirs(d).name, '_')
            prep_file = fullfile(dir_data, all_dirs(d).name, all_dirs(d).name + "_preprocessed.mat");
            if isfile(prep_file)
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


%% Main loop

for p = 1:n_participants

    tic; disp("*** " + participants_list(p) + " ***")
    load(char(dir_data + participants_list(p) + "/" + participants_list(p) + "_preprocessed.mat"));
    phase_skew_info   = data_temp_3.trialinfo(:, 8:10); % (n_trials x 3), one col per tag
    cue_type_info     = data_temp_3.trialinfo(:, 5);    % (n_trials x 1)
    target_delay_info = data_temp_3.trialinfo(:, 7);    % (n_trials x 1), ms

    % Reshape cell array into padded matrix (full sample rate)
    disp("%%% Reshaping data matrix %%%");
    n_channels     = size(data_temp_3.trial{1}, 1);
    n_trials       = length(data_temp_3.trial);
    padding_length = floor(f_s * 0.25);

    data_eeg_ordered = zeros(n_channels, n_trials, length(time) + padding_length);
    data_eeg_ordered(:, :, (padding_length+1):end) = ...
        permute(reshape(cell2mat(data_temp_3.trial), n_channels, length(time), n_trials), [1, 3, 2]);

    % Count valid trials per cue condition
    n_trials_per_cue = zeros(1, n_cues);
    for cue_idx = 1:n_cues
        if cue_values(cue_idx) == 0
            n_trials_per_cue(cue_idx) = n_trials;
        else
            n_trials_per_cue(cue_idx) = sum(cue_type_info == cue_values(cue_idx));
        end
    end
    disp("Trials per cue: [" + strjoin(string(n_trials_per_cue), ", ") + "]");

    % Preallocate output
    % (n_noncue0 x n_onset x n_tags x n_channels x n_timepoints)
    coherence_data_onset = NaN(n_noncue0, n_onset, n_tags, n_channels, size(time_low, 1));
    n_min_per_tag        = zeros(1, n_tags);

    for tag = 1:n_tags

        % --- Phase-skew correction at full sample rate, then downsample ---
        data_eeg_skewed = zeros(n_channels, n_trials, size(time_low, 1));
        first_idxs = padding_length - floor((f_s/1440) * phase_skew_info(:, tag)); % (n_trials x 1)
        for tr = 1:n_trials
            data_eeg_skewed(:, tr, :) = data_eeg_ordered(:, tr, first_idxs(tr) + ds_indices);
        end

        % --- Baseline correction ---
        baseline_tpoints = dsearchn(t_array', baseline_time(1)):dsearchn(t_array', baseline_time(2));
        data_eeg_skewed  = data_eeg_skewed - repmat( ...
            squeeze(mean(data_eeg_skewed(:, :, baseline_tpoints), 3, "omitnan")), ...
            [1, 1, size(data_eeg_skewed, 3)]);

        % --- Find n_min across non-zero cues (raw trial counts) ---
        cue_trial_sets_full = cell(1, n_cues);
        for k = 1:length(noncue0_idxs)
            ci = noncue0_idxs(k);
            cue_trial_sets_full{ci} = find(cue_type_info == cue_values(ci));
        end
        n_min_tag_val    = min(cellfun(@length, cue_trial_sets_full(noncue0_idxs)));
        n_min_per_tag(tag) = n_min_tag_val;
        disp("%%% Tag " + num2str(tag) + " (" + num2str(tagged_freqs(tag)) + " Hz):" + ...
             "  n_min = " + num2str(n_min_tag_val) + " %%%");

        % Reference sine for this tagged frequency
        signal = sin(2*pi*tagged_freqs(tag)*time_low + 0.5*pi);

        % --- Per-cue: balanced selection, median split, coherence ---
        for k = 1:length(noncue0_idxs)
            ci = noncue0_idxs(k);
            cv = cue_values(ci);

            % Seeded RNG — same seed as coherenceAll per_tag section
            rng(p * 100000 + tag * 100 + cv, 'twister');
            all_tr = cue_trial_sets_full{ci};
            sel    = all_tr(randperm(length(all_tr), n_min_tag_val));

            % Median split on target delay within the balanced set.
            % Sort ascending; <= median (lower half) → early,
            %                  > median (upper half) → late.
            % If n_min is odd, early gets the extra trial.
            delays            = target_delay_info(sel);
            [~, sort_idx]     = sort(delays, 'ascend');
            n_early           = ceil(n_min_tag_val / 2);
            early_local       = sort_idx(1:n_early);
            late_local        = sort_idx(n_early+1:end);

            disp("  Cue " + num2str(cv) + ": " + ...
                 num2str(n_early) + " early, " + num2str(length(late_local)) + " late trials");

            % Bandpass filter all balanced trials for this cue at once
            data_cue = data_eeg_skewed(:, sel, :);                     % (ch x n_min x tp)
            data_2d  = reshape(data_cue, n_channels * n_min_tag_val, size(data_cue, 3));

            temp_all = ft_preproc_bandpassfilter(data_2d, f_s/downsample_factor, ...
                [tagged_freqs(tag)-delta, tagged_freqs(tag)+delta], ...
                4, 'but', 'twopass', [], [], 'hamming');

            temp_3d = reshape(temp_all, n_channels, n_min_tag_val, []);  % (ch x n_min x tp)

            % Coherence per channel for early and late
            for ch = 1:n_channels
                coherence_data_onset(k, 1, tag, ch, :) = coherence( ...
                    squeeze(temp_3d(ch, early_local, :))', signal);
                coherence_data_onset(k, 2, tag, ch, :) = coherence( ...
                    squeeze(temp_3d(ch, late_local,  :))', signal);
            end

        end % cue loop

    end % tag loop

    % Save
    if saving
        save_dir = char(dir_saving + "/" + participants_list(p) + "/analysis/");
        if ~isfolder(save_dir); mkdir(save_dir); end
        disp("Saving onset coherence data...");
        save(fullfile(save_dir, 'coherence_data_onset'), ...
            'coherence_data_onset', 'onset_cue_values', ...
            'n_min_per_tag', 'n_trials_per_cue', 'cue_values', '-v7.3');
    end

    run_dur(p) = toc; %#ok<SAGROW>
    disp("This subject took " + num2str(floor(round(run_dur(p))/60)) + " min, " + ...
         num2str(round(run_dur(p)) - floor(round(run_dur(p))/60)*60) + " sec.");
    avg_time = mean(run_dur) * (n_participants - p);
    disp("Expected time remaining: " + num2str(floor(round(avg_time)/60)) + " min, " + ...
         num2str(round(avg_time) - floor(round(avg_time)/60)*60) + " sec.");

end
