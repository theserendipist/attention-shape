%% coherenceAll.m
% =========================================================================
% Computes coherence spectrograms and trial-balanced per-tag coherence for
% every participant.
%
% For every participant the script:
%   1. Loads preprocessed EEG data and reshapes trials into a matrix.
%   2. Applies per-trial phase-skew correction at the full sample rate
%      (f_s) for sub-millisecond alignment precision, then downsamples.
%   3. Baseline-corrects each trial.
%   4. For each cue condition, bandpass-filters around every spectrogram
%      frequency and computes sliding-window coherence against a
%      sine-wave reference (via coherence.m).
%   5. Saves the resulting 5-D coherence matrix per participant, plus a
%      4-D trial-balanced per-tag coherence matrix (coherence_data_per_tag).
%
% REQUIREMENTS:
%   - Preprocessed data for each participant
%     (<participant>/<participant>_preprocessed.mat, containing
%     data_temp_3 with fields .trial and .trialinfo).
%   - FieldTrip must be on the MATLAB path (ft_defaults,
%     ft_preproc_bandpassfilter).
%   - Helper functions (coherence.m and any others in helpers/) must
%     be on the MATLAB path.
%
% PARAMETERS:
%   dir_data           - path to participant data folders
%   dir_saving         - path where output is saved (may equal dir_data)
%   participants       - string array of participant IDs, or ["all"]
%                        to auto-detect from dir_data by scanning for
%                        <ID>_preprocessed.mat files
%   trial_window       - [start, end] of the epoch in seconds
%   baseline_time      - [start, end] of the baseline window (seconds)
%   f_s                - original sampling rate (Hz)
%   downsample_factor  - integer downsampling ratio
%   freq               - frequency axis for the spectrogram (Hz)
%   tagged_freqs       - vector of tagged stimulus frequencies (Hz)
%   cue_values         - vector of cue condition codes; 0 = overall
%                        (all trials), additional entries correspond to
%                        cue types in data_temp_3.trialinfo(:, 5)
%   delta              - half-width of the bandpass filter (Hz)
%   saving             - 1 = save output, 0 = skip
%
% OUTPUT (per participant, saved to <dir_saving>/<ID>/analysis/):
%   coherence_data          - 5-D matrix
%                             (cue_conditions x tagged_freqs x spectrogram_freqs
%                              x channels x timepoints)
%   coherence_data_per_tag  - 4-D matrix
%                             (tagged_freqs x spectrogram_freqs x channels
%                              x timepoints). Equal-weight average of coherence
%                             across cues 1,2,3, each subsampled to n_min trials
%                             (seeded RNG). Used for trial-balanced channel
%                             selection (per_tag mode) in downstream scripts.
%   n_trials_per_cue        - 1 x n_cues vector, number of valid trials per
%                             cue condition
%   cue_values              - the cue condition codes used
%
% =========================================================================

%% Settings
clear all; close all; clc
% addpath(genpath('<path_to_data>/'))  % not needed; add helpers via addpath below
addpath('../helpers/')
addpath('<path_to_fieldtrip>'); ft_defaults;

% Participants to process.
% Specify a list like ["DD", "EE", "FF"] or use ["all"] to auto-detect
% all participants with an existing <ID>_preprocessed.mat file.
participants = ["all"];

dir_data = "<path_to_data>/";
dir_saving = "<path_to_data>/";

% Parameters
trial_window = [-1.5, 1.5]; baseline_time = [-1.5, -1];
f_s = 2048; % Hz
downsample_factor = 8;
dt = 1/f_s; t_f = sum(abs(trial_window)); % sec
freq = (60-1.35*3):1.35:(60+1.35*9); % Hz, range from ~56 to ~72Hz for spectrogram
tagged_freqs = [65.45, 62.6, 60];

% Cue conditions
% Cue value 0 reserved for overall (all trials combined)
% should match cue types found in data_temp_3.trialinfo(:, 5)
cue_values = [0, 1, 2, 3];
n_cues = length(cue_values);

saving = 1;
time = (0:dt:t_f-dt)'; % sec
time_low = time(1:downsample_factor:end);
delta = 1.9; % Hz, bandpass filter width

t_array = linspace(trial_window(1), trial_window(2), length(time_low));

% Precompute downsampled index stride (Part 2: used in phase-skew loop)
ds_indices = 1:downsample_factor:length(time);


%% Resolve participants

if isscalar(participants) && participants == "all" %#ok<BDSCI>
    % Auto-detect: scan dir_data for subdirectories containing
    % <ID>_preprocessed.mat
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


%% Coherence

for p = 1:n_participants

    % Import data
    tic; disp("*** "+participants_list(p)+" ***")
    load(char(dir_data+participants_list(p)+"/"+participants_list(p)+"_preprocessed.mat"));
    phase_skew_info = data_temp_3.trialinfo(:, 8:10);
    cue_type_info = data_temp_3.trialinfo(:, 5); % extract cue type info

    % Reshape cell into matrix (full sample rate, with padding for skewing)
    disp("%%% Reshaping data matrix for coherence function %%%");
    n_channels = size(data_temp_3.trial{1}, 1);
    n_trials   = length(data_temp_3.trial);
    padding_length = floor(f_s * 0.25); % padding at full sample rate

    % Part 2: replace per-trial padarray loop with cell2mat + reshape
    % cell2mat concatenates (n_channels x n_timepoints) cells horizontally
    % → (n_channels x n_trials*n_timepoints); reshape + permute →
    % (n_channels x n_trials x n_timepoints)
    data_eeg_ordered = zeros(n_channels, n_trials, length(time) + padding_length);
    data_eeg_ordered(:, :, (padding_length+1):end) = ...
        permute(reshape(cell2mat(data_temp_3.trial), n_channels, length(time), n_trials), [1, 3, 2]);

    coherence_data = NaN(n_cues, length(tagged_freqs), length(freq), n_channels, size(time_low, 1));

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

    % Trial-balanced per-tag coherence: (tagged_freqs x freq x channels x timepoints)
    coherence_data_per_tag = NaN(length(tagged_freqs), length(freq), n_channels, size(time_low, 1));

    % For each tagged frequency
    for tag = 1:length(tagged_freqs)

        data_eeg_skewed = zeros(n_channels, n_trials, size(time_low, 1)); % (channels x trials x timepoints)

        % Part 2: phase-skew using direct strided indexing (no squeeze/downsample/transpose)
        first_idxs = padding_length - floor((f_s/1440) * phase_skew_info(:, tag));  % (n_trials x 1)
        for tr = 1:n_trials
            data_eeg_skewed(:, tr, :) = data_eeg_ordered(:, tr, first_idxs(tr) + ds_indices);
        end

        % Baseline correct
        baseline_tpoints = dsearchn(t_array', baseline_time(1)):dsearchn(t_array', baseline_time(2));
        data_eeg_skewed = data_eeg_skewed - repmat(squeeze(mean(data_eeg_skewed(:, :, baseline_tpoints), 3, "omitnan")), [1, 1, size(data_eeg_skewed, 3)]);

        % For each cue condition
        for cue_idx = 1:n_cues

            % Select trials for this cue condition
            if cue_values(cue_idx) == 0
                % Cue 0 = overall: use all trials
                cue_trials = 1:size(data_eeg_skewed, 2);
            else
                % Individual cue type
                cue_trials = find(cue_type_info == cue_values(cue_idx));
            end

            % Skip if no trials found for this cue type
            if isempty(cue_trials)
                disp("WARNING: No trials found for cue " + num2str(cue_values(cue_idx)) + " in participant " + participants_list(p));
                continue;
            end

            disp("%%% Computing coherence for cue " + num2str(cue_values(cue_idx)) + " (tag " + num2str(tag) + ") — " + num2str(length(cue_trials)) + " trials %%%")

            n_ct = length(cue_trials);
            prev_len = 0;
            for i = 1:length(freq)
                signal = sin(2*pi*freq(i)*time_low + 0.5*pi);

                % Part 2: batch bandpass filter across all channels at once
                % Reshape (n_channels x n_ct x timepoints) → (n_channels*n_ct x timepoints)
                data_cue = data_eeg_skewed(:, cue_trials, :);
                data_2d  = reshape(data_cue, n_channels * n_ct, size(data_cue, 3));

                temp_all = ft_preproc_bandpassfilter(data_2d, f_s/downsample_factor, ...
                    [freq(i)-delta freq(i)+delta], 4, 'but', 'twopass', [], [], 'hamming');

                % Reshape back: (n_channels x n_ct x timepoints)
                temp_3d = reshape(temp_all, n_channels, n_ct, []);

                % Compute coherence per channel using vectorized coherence
                for ch = 1:n_channels
                    coherence_data(cue_idx, tag, i, ch, :) = coherence( ...
                        squeeze(temp_3d(ch, :, :))', signal);
                end

                fprintf(repmat('\b',1,prev_len));
                prev_len = fprintf('  [%-25s] %3d%%  %.2f Hz', repmat('=',1,floor(i/length(freq)*25)), round(i/length(freq)*100), freq(i));
            end
            fprintf('\n');

        end

        % --- Trial-balanced per-tag coherence ---
        % For each non-overall cue, subsample to n_min trials and average
        % coherence equally across cues 1, 2, 3.
        noncue0_idxs = find(cue_values ~= 0);
        cue_trial_sets = cell(1, n_cues);
        for k = 1:length(noncue0_idxs)
            ci = noncue0_idxs(k);
            cue_trial_sets{ci} = find(cue_type_info == cue_values(ci));
        end
        n_min_tag = min(cellfun(@length, cue_trial_sets(noncue0_idxs)));
        disp("%%% Balancing per tag: n_min = " + num2str(n_min_tag) + " (tag " + num2str(tag) + ") %%%");

        prev_len = 0;
        for i = 1:length(freq)
            signal = sin(2*pi*freq(i)*time_low + 0.5*pi);
            coh_acc = zeros(n_channels, size(time_low, 1));

            for k = 1:length(noncue0_idxs)
                ci = noncue0_idxs(k);
                cv = cue_values(ci);

                % Seeded RNG — reproducible per (participant, tag, cue value)
                rng(p * 100000 + tag * 100 + cv, 'twister');
                all_tr     = cue_trial_sets{ci};
                sel_trials = all_tr(randperm(length(all_tr), n_min_tag));

                % Part 2: batch filter across all channels
                data_cue = data_eeg_skewed(:, sel_trials, :);
                data_2d  = reshape(data_cue, n_channels * n_min_tag, size(data_cue, 3));

                temp_all = ft_preproc_bandpassfilter(data_2d, f_s/downsample_factor, ...
                    [freq(i)-delta freq(i)+delta], 4, 'but', 'twopass', [], [], 'hamming');

                temp_3d = reshape(temp_all, n_channels, n_min_tag, []);

                for ch = 1:n_channels
                    coh_acc(ch, :) = coh_acc(ch, :) + coherence( ...
                        squeeze(temp_3d(ch, :, :))', signal);
                end
            end

            coherence_data_per_tag(tag, i, :, :) = coh_acc / length(noncue0_idxs);
            fprintf(repmat('\b',1,prev_len));
            prev_len = fprintf('  [%-25s] %3d%%  %.2f Hz', repmat('=',1,floor(i/length(freq)*25)), round(i/length(freq)*100), freq(i));
        end
        fprintf('\n');

    end

    % Folders
    if saving
        if ~isfolder(dir_saving+"/"+participants_list(p)+"/analysis/"); mkdir(dir_saving+"/"+participants_list(p)+"/analysis/"); end
        disp("Saving coherence data (trial-averaged + trial-balanced per-tag)");
        save([char(dir_saving+"/"+participants_list(p)+"/analysis/coherence_data_all")], ...
            'coherence_data', 'coherence_data_per_tag', 'n_trials_per_cue', 'cue_values', '-v7.3');
    end

    % Code duration
    run_dur(p) = toc;
    disp("This subject took "+num2str(floor(round(run_dur(p))/60))+" min, "+ num2str(round(run_dur(p)) - (floor(round(run_dur(p))/60))*60) +" sec.");
    avg_time = mean(run_dur)*(n_participants-p);
    disp("Expected time remaining is "+num2str(floor(round(avg_time)/60))+" min, "+ num2str(round(avg_time) - (floor(round(avg_time)/60))*60) +" sec.");
end
