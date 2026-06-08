%% plotSpectro.m
% =========================================================================
% Plotting script for grand-average time–frequency spectrograms of
% steady-state visual evoked potential (SSVEP) coherence, separated by
% cue condition and tagged frequency.
%
% Produces a single figure with a grid of spectrograms:
%   - Rows = cue conditions (overall, cue 1, cue 2, cue 3, …)
%   - Columns = tagged frequencies
%
% For each participant the top 6 channels (ranked by mean coherence at
% the tagged frequency from –0.75 s onward) are selected per cue
% condition and tagged frequency. Coherence is averaged across those
% channels and then across participants before being displayed.
%
% REQUIREMENTS:
%   - Coherence data must have been computed and saved by coherenceAll.m
%     (<participant>/analysis/coherence_data_all.mat).
%   - Signal parameters and workspace variables below (tagged_freqs,
%     freq, time_low, t_array, cue_values, n_cues, dir_saving) must
%     match those used in coherenceAll.m.
%   - The "skymap" colormap must be on the MATLAB path.
%
% PARAMETERS:
%   participants           - string array of participant IDs to include
%   dir_saving             - path to participant data folders (must
%                            contain <participant>/analysis/)
%   tagged_freqs           - vector of tagged stimulus frequencies (Hz)
%   freq                   - frequency axis for the spectrogram (Hz)
%   time_low               - downsampled time vector (s)
%   t_array                - trial-relative time axis (s)
%   cue_values             - vector of cue condition codes (0 = overall)
%   n_cues                 - number of cue conditions
%
% =========================================================================

%% Settings
clear all; close all; clc

dir_data = "<path_to_data>/";
dir_saving = "<path_to_data>/";

% Participants
% string array of participants to include, ["all"] to automatically detect
% all participants within dir_data
participants = ["AA", "CC", "DD", "EE", "FF", "GG", "HH", "II", "JJ", "KK", "LL", ...
                "NN", "OO", "PP", "QQ", "SS", "TT", "UU", "VV", "XX", "YY"];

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

time = (0:dt:t_f-dt)'; % sec
time_low = downsample(time, downsample_factor);

t_array = linspace(trial_window(1), trial_window(2), length(time_low));

% Channel selection mode:
%   "per_cue"  - select top 6 channels independently per cue and tagged freq
%                (original behaviour).
%   "overall"  - use top 6 channels from cue 0 (overall) for all conditions.
%   "per_tag"  - trial-balanced: uses coherence_data_per_tag saved by
%                coherenceAll.m. The same top 6 channels are used for all
%                cue conditions within each tagged frequency.
channel_mode = "per_tag";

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

%% Load data - time series

coherence_data_imported = zeros(length(participants_list), n_cues, length(tagged_freqs), length(freq), length(time_low)); 
top_chan_idxs = zeros(length(participants_list), n_cues, length(tagged_freqs), 6);
freq_idxs = dsearchn(freq', tagged_freqs');

for p = 1:length(participants_list)

    load([char(dir_saving+"/"+participants_list(p)+"/analysis/coherence_data_all")]);

    % For per_tag: precompute top channels once per tagged freq (same for all cues)
    if channel_mode == "per_tag"
        if ~exist('coherence_data_per_tag', 'var')
            error("coherence_data_per_tag not found for %s. Re-run coherenceAll.m.", participants_list(p));
        end
        tag_win_start = dsearchn(t_array', -0.4);
        tag_win_end   = dsearchn(t_array', 1);
        per_tag_top_chans = zeros(length(tagged_freqs), 6);
        for i = 1:length(tagged_freqs)
            cw = squeeze(mean(coherence_data_per_tag(i, freq_idxs(i), 1:64, ...
                tag_win_start:tag_win_end), [4], "omitnan"));
            [~, s] = sort(cw, 'descend');
            per_tag_top_chans(i, :) = s(1:6);
        end
    end

    for cue_idx = 1:n_cues
        for i = 1:length(tagged_freqs)

            if channel_mode == "per_cue"
                cw = squeeze(mean(coherence_data(cue_idx, i, freq_idxs(i), 1:64, ...
                    dsearchn(t_array', -0.4):dsearchn(t_array', 1)), [5], "omitnan"));
                [~, temp_s] = sort(cw, 'descend');
                top_chans = temp_s(1:6);

            elseif channel_mode == "overall"
                oci = find(cue_values == 0, 1);
                cw = squeeze(mean(coherence_data(oci, i, freq_idxs(i), 1:64, ...
                    dsearchn(t_array', -0.4):dsearchn(t_array', 1)), [5], "omitnan"));
                [~, temp_s] = sort(cw, 'descend');
                top_chans = temp_s(1:6);

            elseif channel_mode == "per_tag"
                top_chans = per_tag_top_chans(i, :)';

            else
                error('Unknown channel_mode: %s. Use "per_cue", "overall", or "per_tag".', channel_mode);
            end

            top_chan_idxs(p, cue_idx, i, :) = top_chans;
            coherence_data_imported(p, cue_idx, i, :, :) = squeeze(mean( ...
                coherence_data(cue_idx, i, :, top_chans, :), [4], "omitnan"));
        end
    end

end


%% Spectrograms

% Rows = cue conditions (0=overall, 1, 2, 3, ...)
% Columns = tagged frequencies
close all; figure;

for cue_idx = 1:n_cues
    for i = 1:length(tagged_freqs)
        subplot(n_cues, length(tagged_freqs), (cue_idx-1)*length(tagged_freqs) + i);
        ax = gca; set(ax, 'FontName', 'Nexa-Bold');
        % Average across participants (dim 1)
        imagesc('XData', t_array, 'YData', freq, 'CData', squeeze(mean(coherence_data_imported(:, cue_idx, i, :, :), [1], "omitnan")));
        xlim([t_array(1), t_array(end)]); ylim([freq(1), freq(end)]);
        colormap sky; xlabel("Time (s)"); ylabel("Freq (Hz)");
        xline(-0.5, 'k--'); yline(tagged_freqs(i), 'k'); colorbar;

        % Labels
        if cue_values(cue_idx) == 0
            cue_label = "Overall";
        else
            cue_label = "Cue " + num2str(cue_values(cue_idx));
        end
        % title(cue_label + ", " + num2str(tagged_freqs(i)) + " Hz");
        title(sprintf('\n%s, %s Hz', cue_label, num2str(tagged_freqs(i))));
    end
end