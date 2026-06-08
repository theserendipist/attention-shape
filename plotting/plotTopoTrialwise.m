%% plotTopoTrialwise.m
% =========================================================================
% Plots grand-average topographies of the phase similarity values used for
% channel selection in plotTrialwiseAB.m.
%
% Layout: one subplot per tagged frequency (per-tag mean phase similarity
% averaged over trials and the split time window) plus one "Combined"
% subplot showing the actual channel-selection weights (average over all
% tags). The top-N selected channels (based on the grand-average combined
% weights) are highlighted in each subplot.
%
% REQUIREMENTS:
%   - trialwise_data.mat files produced by trialwise.m in each
%     participant's analysis/ subfolder.
%   - plot_topotemplate.m and topotemplate.mat in helpers/.
%   - FieldTrip on the MATLAB path (ft_topoplotER, biosemi64.lay).
%
% PARAMETERS (edit Settings section below):
%   dir_data          - path to participant data folders
%   participants      - string array of IDs, or ["all"] to auto-detect
%   data_filename     - filename stem of saved trialwise output (no .mat)
%   tagged_freqs      - must match the values used in trialwise.m
%   split_time_window - [start, end] in seconds (must match plotTrialwiseAB.m)
%   n_top_channels    - number of channels to select/highlight (default: 6)
% =========================================================================

%% Settings
clear all; close all; clc
addpath('../helpers/');
addpath('<path_to_fieldtrip>'); ft_defaults;

participants = ["AA", "CC", "DD", "EE", "FF", "GG", "HH", "II", "JJ", "KK", "LL", ...
                "NN", "OO", "PP", "QQ", "SS", "TT", "UU", "VV", "XX", "YY"];
dir_data     = "<path_to_data>/";

data_filename     = 'trialwise_data_all';
tagged_freqs      = [65.45, 62.6, 60]; % Hz — must match trialwise.m
split_time_window = [0, 1.5];          % seconds
n_top_channels    = 6;
cue_values        = [0, 1, 2, 3]; % must match trialwise.m; 0 = all trials
cue_labels        = ["Overall", "Inner cued", "Outer cued", "Both cued"]; % [] = auto-generate

% Which cue conditions to plot. Use "all" or a subset of cue_values, e.g.:
%   cues_to_plot = "all"   → plot every condition in cue_values
%   cues_to_plot = [0]     → overall only
%   cues_to_plot = [1,2,3] → Inner, Middle, Outer only
cues_to_plot = [0];

n_tags     = length(tagged_freqs);
freq_label = arrayfun(@(f) num2str(f) + " Hz", tagged_freqs, 'UniformOutput', false);

% Custom subplot labels (one per tagged_freqs entry).
% Leave empty [] to fall back to default "<freq> Hz" labels.
tag_labels = ["Inner", "Middle", "Outer"];

% --- Style settings ---
font_name = 'Nexa-Bold';


%% Resolve labels

% Resolve cues_to_plot to indices into cue_values
if isstring(cues_to_plot) && cues_to_plot == "all"
    cue_plot_idx = 1:length(cue_values);
else
    cue_plot_idx = find(ismember(cue_values, cues_to_plot));
    if isempty(cue_plot_idx)
        error("cues_to_plot contains values not found in cue_values.");
    end
end

n_cues = length(cue_values);
if isempty(cue_labels) || length(cue_labels) < n_cues
    cue_labels = strings(1, n_cues);
    for ci = 1:n_cues
        if cue_values(ci) == 0
            cue_labels(ci) = "Overall";
        else
            cue_labels(ci) = "Cue " + num2str(cue_values(ci));
        end
    end
end


if ~exist('tag_labels', 'var') || isempty(tag_labels) || length(tag_labels) < n_tags
    tag_labels = strings(1, n_tags);
    for t = 1:n_tags
        tag_labels(t) = freq_label{t};
    end
end

axis_labels = strings(1, n_tags);
for t = 1:n_tags
    axis_labels(t) = freq_label{t} + " (" + tag_labels(t) + ")";
end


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


%% Compute per-participant channel weights

% ch_avg_combined: (n_cues x n_participants x 64) — combined selection criterion
% ch_avg_per_tag:  (n_cues x n_participants x n_tags x 64)
ch_avg_combined = NaN(n_cues, n_participants, 64);
ch_avg_per_tag  = NaN(n_cues, n_participants, n_tags, 64);

for p = 1:n_participants

    data_path = fullfile(dir_data, participants_list(p), 'analysis', [data_filename '.mat']);
    disp("Loading " + participants_list(p) + " ...");
    load(char(data_path), 'phase_similarity_data', 't_array', 'cue_trial_indices');
    % phase_similarity_data: (n_trials x n_tags x n_channels x n_timepoints)

    tw_samples = dsearchn(t_array', split_time_window(1)) : dsearchn(t_array', split_time_window(2));

    for ci = 1:n_cues
        trial_idx = cue_trial_indices{ci};

        ps_tw = phase_similarity_data(trial_idx, :, 1:64, tw_samples);
        ch_avg_combined(ci, p, :) = squeeze(mean(mean(mean(ps_tw, 1), 2), 4))';

        for tag = 1:n_tags
            ps_tag = phase_similarity_data(trial_idx, tag, 1:64, tw_samples);
            ch_avg_per_tag(ci, p, tag, :) = squeeze(mean(mean(ps_tag, 1), 4))';
        end
    end

end


%% Plot — one figure per selected cue condition

n_cols = n_tags + 1;

for ci = cue_plot_idx

    disp("Drawing figure: " + cue_labels(ci) + " ...");

    grand_combined = squeeze(mean(ch_avg_combined(ci, :, :), 2, 'omitnan')); % (64 x 1)
    grand_per_tag  = squeeze(mean(ch_avg_per_tag(ci, :, :, :), 2, 'omitnan')); % (n_tags x 64)

    % Top-N channels from this cue's grand-average combined weights
    [~, ch_sort] = sort(grand_combined, 'descend');
    top_ch_grand  = ch_sort(1:n_top_channels);

    figure('Name', 'Trialwise topographies — ' + cue_labels(ci), ...
           'Units', 'normalized', 'Position', [0.05, 0.2, 0.9, 0.55]);

    for tag = 1:n_tags
        subplot(1, n_cols, tag);

        topo_vals = grand_per_tag(tag, :)';
        [cfg, topotemplate] = plot_topotemplate(topo_vals, 'biosemi64');
        cfg.figure           = 'gca';
        cfg.highlight        = {'on'};
        cfg.highlightchannel = {topotemplate.label(top_ch_grand)};
        cfg.highlightsymbol  = {'o'};
        cfg.highlightsize    = {8};
        cfg.highlightcolor   = {[0 0 0]};
        ft_topoplotER(cfg, topotemplate);
        colormap sky;
        title(char(axis_labels(tag)), 'FontSize', 9, 'FontName', font_name);
    end

    subplot(1, n_cols, n_cols);

    [cfg, topotemplate] = plot_topotemplate(grand_combined, 'biosemi64');
    cfg.figure           = 'gca';
    cfg.highlight        = {'on'};
    cfg.highlightchannel = {topotemplate.label(top_ch_grand)};
    cfg.highlightsymbol  = {'o'};
    cfg.highlightsize    = {8};
    cfg.highlightcolor   = {[0 0 0]};
    ft_topoplotER(cfg, topotemplate);
    colormap sky;
    title('Combined', 'FontSize', 9, 'FontName', font_name);

    sgtitle(sprintf('%s — Grand-Average Phase Similarity Topographies', ...
        cue_labels(ci)), 'FontName', font_name);

end
