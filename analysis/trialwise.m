%% trialwise.m
% =========================================================================
% Computes trialwise phase similarity at tagged frequencies for each
% participant, using fastTEPSpow_LOO (doLOO=false, no power weighting).
%
% Derived from coherenceOnset.m. Key differences:
%   1. No cue condition loop – all trials are used.
%   2. No trial balancing or onset split.
%   3. Phase similarity (cosine of instantaneous-phase difference to the
%      cross-trial mean phase) replaces the coherence metric.
%   4. Output is phase_similarity_data: 4-D matrix
%      (n_trials x n_tags x n_channels x n_timepoints).
%
% Downstream channel selection and plotting are handled by the
% plotTopoTrialwise.m and plotTrialwiseAB.m scripts.
%
% REQUIREMENTS:
%   - Preprocessed data: <participant>/<participant>_preprocessed.mat
%     containing data_temp_3 with fields .trial and .trialinfo.
%   - FieldTrip on MATLAB path (ft_defaults, ft_preproc_bandpassfilter).
%   - fastTEPSpow_LOO.m on the MATLAB path.
%
% PARAMETERS (edit Settings section below):
%   dir_data          - path to participant data folders
%   dir_saving        - path where output is saved
%   participants      - string array of IDs, or ["all"] to auto-detect
%   output_name       - filename (without .mat) for saved output
%   trial_window      - [start, end] of epoch in seconds
%   baseline_time     - [start, end] of baseline window in seconds
%   f_s               - original sampling rate (Hz)
%   downsample_factor - integer downsampling ratio
%   tagged_freqs      - vector of tagged stimulus frequencies (Hz)
%   delta             - half-width of bandpass filter (Hz)
%   saving            - 1 = save output, 0 = skip
%
% OUTPUT (per participant, saved to <dir_saving>/<ID>/analysis/):
%   phase_similarity_data - (n_trials x n_tags x n_channels x n_timepoints)
%                           Trialwise phase similarity.
%   t_array               - (1 x n_timepoints) time axis in seconds
%   tagged_freqs          - (1 x n_tags) tagged frequencies in Hz
%   n_trials              - scalar, trial count for this participant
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

output_name = 'trialwise_data';

% Parameters
trial_window      = [-1.5, 1.5]; baseline_time = [-1.5, -1];
f_s               = 2048; % Hz
downsample_factor = 8;
dt                = 1/f_s; t_f = sum(abs(trial_window));
tagged_freqs      = [65.45, 62.6, 60]; % Hz
delta             = 1.9; % Hz, bandpass half-width
cue_values        = [0, 1, 2, 3];       % 0 = all trials; others must match trialinfo(:,5)

saving = 1;

% Derived arrays
time       = (0:dt:t_f-dt)';
time_low   = time(1:downsample_factor:end);
t_array    = linspace(trial_window(1), trial_window(2), length(time_low));
ds_indices = 1:downsample_factor:length(time);

n_tags = length(tagged_freqs);
n_cues = length(cue_values);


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
    phase_skew_info = data_temp_3.trialinfo(:, 8:10); % (n_trials x 3), one col per tag
    cue_type_info   = data_temp_3.trialinfo(:, 5);

    % Reshape cell array into padded matrix (full sample rate)
    disp("%%% Reshaping data matrix %%%");
    n_channels     = size(data_temp_3.trial{1}, 1);
    n_trials       = length(data_temp_3.trial);
    padding_length = floor(f_s * 0.25);

    data_eeg_ordered = zeros(n_channels, n_trials, length(time) + padding_length);
    data_eeg_ordered(:, :, (padding_length+1):end) = ...
        permute(reshape(cell2mat(data_temp_3.trial), n_channels, length(time), n_trials), [1, 3, 2]);

    % Preallocate output: (n_trials x n_tags x n_channels x n_timepoints)
    n_timepoints          = length(time_low);
    phase_similarity_data = NaN(n_trials, n_tags, n_channels, n_timepoints);

    for tag = 1:n_tags

        disp("%%% Tag " + num2str(tag) + " (" + num2str(tagged_freqs(tag)) + " Hz) %%%");

        % --- Phase-skew correction at full sample rate, then downsample ---
        data_eeg_skewed = zeros(n_channels, n_trials, n_timepoints);
        first_idxs = padding_length - floor((f_s/1440) * phase_skew_info(:, tag)); % (n_trials x 1)
        for tr = 1:n_trials
            data_eeg_skewed(:, tr, :) = data_eeg_ordered(:, tr, first_idxs(tr) + ds_indices);
        end

        % --- Baseline correction ---
        baseline_tpoints = dsearchn(t_array', baseline_time(1)):dsearchn(t_array', baseline_time(2));
        data_eeg_skewed  = data_eeg_skewed - repmat( ...
            squeeze(mean(data_eeg_skewed(:, :, baseline_tpoints), 3, "omitnan")), ...
            [1, 1, n_timepoints]);

        % --- Bandpass filter all trials at once ---
        data_2d  = reshape(data_eeg_skewed, n_channels * n_trials, n_timepoints);
        temp_all = ft_preproc_bandpassfilter(data_2d, f_s/downsample_factor, ...
            [tagged_freqs(tag)-delta, tagged_freqs(tag)+delta], ...
            4, 'but', 'twopass', [], [], 'hamming');
        temp_3d = reshape(temp_all, n_channels, n_trials, n_timepoints); % (ch x n_trials x tp)

        % --- Phase similarity per channel ---
        for ch = 1:n_channels
            % fastTEPSpow_LOO expects (n_trials x n_timepoints)
            eeg_ch = squeeze(temp_3d(ch, :, :)); % (n_trials x n_timepoints)
            [ps, ~] = fastTEPSpow_LOO(eeg_ch, false, false);
            phase_similarity_data(:, tag, ch, :) = reshape(ps, n_trials, 1, 1, n_timepoints);
        end

    end % tag loop

    % Build per-cue trial index sets
    cue_trial_indices = cell(1, n_cues);
    for ci = 1:n_cues
        if cue_values(ci) == 0
            cue_trial_indices{ci} = (1:n_trials)';
        else
            cue_trial_indices{ci} = find(cue_type_info == cue_values(ci));
        end
    end

    % Save
    if saving
        save_dir = char(dir_saving + "/" + participants_list(p) + "/analysis/");
        if ~isfolder(save_dir); mkdir(save_dir); end
        disp("Saving trialwise data...");
        save(fullfile(save_dir, output_name), ...
            'phase_similarity_data', 't_array', 'tagged_freqs', 'n_trials', ...
            'cue_values', 'cue_trial_indices', '-v7.3');
    end

    run_dur(p) = toc; %#ok<SAGROW>
    disp("This subject took " + num2str(floor(round(run_dur(p))/60)) + " min, " + ...
         num2str(round(run_dur(p)) - floor(round(run_dur(p))/60)*60) + " sec.");
    avg_time = mean(run_dur) * (n_participants - p);
    disp("Expected time remaining: " + num2str(floor(round(avg_time)/60)) + " min, " + ...
         num2str(round(avg_time) - floor(round(avg_time)/60)*60) + " sec.");

end
