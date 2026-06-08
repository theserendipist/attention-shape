%% plotTopo.m
% =========================================================================
% Plotting script for grand-average topographies of SSVEP coherence at
% each tagged stimulus frequency.
%
% Produces one figure per tagged frequency, each showing a single
% 64-channel topoplot of coherence averaged across participants. Only the
% overall condition (cue 0, all trials pooled) is used. Coherence is
% extracted at the tagged frequency bin and averaged over a configurable
% tagging window (default -0.4 s to 1 s).
%
% REQUIREMENTS:
%   - Coherence data must have been computed and saved by coherenceAll.m
%     (<participant>/analysis/coherence_data_all.mat).
%   - Signal parameters below must match those used in coherenceAll.m.
%   - The helper function plot_topotemplate.m and topotemplate.mat must
%     be on the MATLAB path (in helpers/).
%   - FieldTrip must be on the MATLAB path (ft_topoplotER,
%     biosemi64.lay).
%
% PARAMETERS:
%   dir_data       - path to participant data folders
%   participants   - string array of participant IDs, or ["all"] to
%                    auto-detect from dir_data
%   tagged_freqs   - vector of tagged stimulus frequencies (Hz)
%   tag_labels     - display labels for each tagged frequency
%   topo_window    - [start, end] time window (seconds) over which
%                    coherence is averaged for the topography
%   freq           - frequency axis for the spectrogram (Hz)
%   cue_values     - vector of cue condition codes (0 = overall)
%
% =========================================================================

%% Settings
clear all; close all; clc
addpath('../helpers/');
addpath('<path_to_fieldtrip>'); ft_defaults;

dir_data = "<path_to_data>/";

% Participants to load.
% Use ["all"] to auto-detect participants with coherence_data_all.mat.
participants = ["AA", "CC", "DD", "EE", "FF", "GG", "HH", "II", "JJ", "KK", "LL", ...
                "NN", "OO", "PP", "QQ", "SS", "TT", "UU", "VV", "XX", "YY"];

% Parameters (must match coherenceAll.m)
trial_window = [-1.5, 1.5];
f_s = 2048; % Hz
downsample_factor = 8;
dt = 1/f_s; t_f = sum(abs(trial_window)); % sec
freq = (60-1.35*3):1.35:(60+1.35*9); % Hz
tagged_freqs = [65.45, 62.6, 60];

% Cue conditions (must match coherenceAll.m)
cue_values = [0, 1, 2, 3];
n_cues = length(cue_values);

% Tagging window: time range to average coherence over
topo_window = [-0.4, 1]; % seconds

% Display labels for each tagged frequency
tag_labels = ["Inner Circle", "Middle Circle", "Outer Circle"];

% Derived time arrays
time = (0:dt:t_f-dt)'; % sec
time_low = downsample(time, downsample_factor);
t_array = linspace(trial_window(1), trial_window(2), length(time_low));

freq_idxs = dsearchn(freq', tagged_freqs');
n_tags = length(tagged_freqs);

% Tagging window indices
topo_t_start = dsearchn(t_array', topo_window(1));
topo_t_end   = dsearchn(t_array', topo_window(2));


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


%% Load data

% Overall condition index (cue 0)
overall_cue_idx = find(cue_values == 0, 1);

% topo_data: (participants x tags x 64 channels)
topo_data = NaN(n_participants, n_tags, 64);

for p = 1:n_participants

    load([char(dir_data + "/" + participants_list(p) + "/analysis/coherence_data_all")]);

    for i = 1:n_tags
        % Extract coherence at the tagged frequency, for the overall
        % condition, across all 64 channels, averaged over the tagging window.
        % coherence_data dims: (cues x tags x freqs x channels x timepoints)
        topo_data(p, i, :) = squeeze(mean( ...
            coherence_data(overall_cue_idx, i, freq_idxs(i), 1:64, ...
            topo_t_start:topo_t_end), [5], "omitnan"));
    end

    disp("Loaded " + participants_list(p));
end


%% Plot topographies

% Grand average across participants
grand_avg = squeeze(mean(topo_data, 1, "omitnan")); % (n_tags x 64)

figure('Name', 'Grand Average Topographies');

fig_px = get(gcf, 'Position');  % figure size in pixels [l b w h]

for i = 1:n_tags
    subplot(1, n_tags, i);

    [cfg, topotemplate] = plot_topotemplate(grand_avg(i, :)', 'biosemi64');
    cfg.figure = 'gca';
    ft_topoplotER(cfg, topotemplate);
    colormap sky;

    % Add a colorbar sized to the topo circle without overlapping it.
    % colorbar() shrinks the axes to make room, but the circle was already
    % drawn at full size, causing overlap. Fix: save the axes position first,
    % restore it after adding the colorbar, then place the colorbar manually
    % just outside the axes right edge.
    topo_ax  = gca;
    ax_pre   = topo_ax.Position;       % full-size position before colorbar
    cb       = colorbar(topo_ax);
    topo_ax.Position = ax_pre;         % restore so circle keeps its full size

    ax_w_px  = ax_pre(3) * fig_px(3);
    ax_h_px  = ax_pre(4) * fig_px(4);
    circ_h   = min(ax_w_px, ax_h_px) / fig_px(4);         % height in norm units
    circ_y   = ax_pre(2) + (ax_pre(4) - circ_h) / 2;      % vertically centred
    cb.Position = [ax_pre(1) + ax_pre(3) + 0.005, circ_y, cb.Position(3), circ_h];

    title(tag_labels(i) + " (" + num2str(tagged_freqs(i)) + " Hz)");
end
