%% Eyetracking Preprocessing
% =========================================================================
% Preprocesses eyetracking data from EDF files for all participants.
%
% Pipeline:
%   1. Import raw gaze data from EDF and apply blink-edge correction
%   2. Extract trial-locked epochs aligned to stimulus onset
%   3. Mark trials with saccades (eccentricity > threshold during stim)
%   4. Align epochs to cue onset (cue-centred latency)
%   5. Mark trials with NaNs / blinks during the post-cue window
%   6. Baseline correction and conversion to degrees of visual angle (dva)
%   7. Exclude artefact trials and average per attention direction
%
% REQUIREMENTS:
%   Edf2Mat toolbox and helper functions must be on the MATLAB path.
%   Behavioural data files (data.mat) for each participant.
%
% OUTPUT:
%   Averaged, baseline-corrected gaze traces (dva) per attention direction,
%   together with bootstrapped confidence intervals and cluster permutation
%   test results. Figures are produced inline.
% =========================================================================

close all; clear all; clc;
addpath('../helpers/')
% addpath('<path_to_edf2mat>')  % Edf2Mat toolbox — set path here

%% Info and parameters

% ---- Configuration ----
dir_data   = '<path_to_data>/';  % root folder with participant subfolders
dir_saving = dir_data;           % where to save intermediate files
% -----------------------

% Participant Info
participants = ["AA", "CC", "DD", "EE", "FF", "GG", "HH", "II", "JJ", "KK", "LL", ...
                "MM", "NN", "OO", "PP", "QQ", "RR", "SS", "TT", "UU", "VV", "WW", "XX", "YY"];

% Collection info
f_s = 500; % Hz
trial_latency = [-0.35, +3]; % sec, has to include 0

% Parameters
dist_from_screen = 72; screen_dim = [48 27.2]; % cm
screen_pxs = [1920 1080];
screen_dva = rad2deg(2*atan((0.5*screen_dim)/dist_from_screen));
dva_per_px = screen_dva(1)/screen_pxs(1);
num_trials = 48*15;

%% Import eyetracking data (only needed the first time)
disp("(1/7) Importing data from edf files and blink correcting");

for p = 1:length(participants)
    disp("Participant "+num2str(p)+" of "+num2str(length(participants)));

    % Import data
    filename = dir_data+"/"+participants(p)+"/"+participants(p)+".edf";
    edf_data = Edf2Mat(char(filename));
    edf_samples_time = edf_data.Samples.time;
    edf_messages_time = edf_data.Events.Messages.time;

    x_data_blinkcorrected = []; y_data_blinkcorrected = [];

    triggers = find(strncmpi(edf_data.Events.Messages.info, "Trial", 5)); % ignore triggers during calibration
    num_trials(p) = length(triggers);
    sampling_freqs = edf_data.RawEdf.RECORDINGS(1).sample_rate;

    for eye = 1:2
        if size(edf_data.Samples.pupilSize, 2) == 1 % only one eye recorded
            disp("Only one eye "+num2str(p));
            x_data_blinkcorrected(eye, :) = blink_edge_correction(edf_data.Samples.pupilSize(:, 1)', edf_data.Samples.posX(:, 1)', f_s);
            y_data_blinkcorrected(eye, :) = blink_edge_correction(edf_data.Samples.pupilSize(:, 1)', edf_data.Samples.posY(:, 1)', f_s);
        else
            x_data_blinkcorrected(eye, :) = blink_edge_correction(edf_data.Samples.pupilSize(:, eye)', edf_data.Samples.posX(:, eye)', f_s);
            y_data_blinkcorrected(eye, :) = blink_edge_correction(edf_data.Samples.pupilSize(:, eye)', edf_data.Samples.posY(:, eye)', f_s); 
        end
    end
    disp("Done blink correction for participant "+num2str(p)+" of "+num2str(length(participants)));

    save([char(dir_saving+"/"+participants(p)+"/eyetrack/"+"/x_data_blinkcorrected")],'x_data_blinkcorrected','-v7.3');
    save([char(dir_saving+"/"+participants(p)+"/eyetrack/"+"/y_data_blinkcorrected")],'y_data_blinkcorrected','-v7.3');
    save([char(dir_saving+"/"+participants(p)+"/eyetrack/"+"/edf_samples_time")],'edf_samples_time','-v7.3');
    save([char(dir_saving+"/"+participants(p)+"/eyetrack/"+"/edf_messages_time")],'edf_messages_time','-v7.3');
    save([char(dir_saving+"/"+participants(p)+"/eyetrack/"+"/edf_triggers")],'triggers','-v7.3');
    save([char(dir_saving+"/"+participants(p)+"/eyetrack/"+"/edf_sampling_freq")],'sampling_freqs','-v7.3');
end

% Are all trial numbers same?
if nnz(diff(num_trials))
    disp("Warning: Unequal numbers of trials across participants");
end

%% Prepare variables

x_pos_unmatched = zeros(num_trials(1), floor(sum(abs(trial_latency))*f_s), 2, length(participants)); % both eyes
y_pos_unmatched = x_pos_unmatched; % trials x timepoints x eyes x participants

disp("(2/7) Importing saved data");

% Extract position traces and store
for p = 1:length(participants)

    load([char(dir_saving+"/"+participants(p)+"/eyetrack/"+"/x_data_blinkcorrected")],'x_data_blinkcorrected');
    load([char(dir_saving+"/"+participants(p)+"/eyetrack/"+"/y_data_blinkcorrected")],'y_data_blinkcorrected');
    load([char(dir_saving+"/"+participants(p)+"/eyetrack/"+"/edf_samples_time")],'edf_samples_time');
    load([char(dir_saving+"/"+participants(p)+"/eyetrack/"+"/edf_messages_time")],'edf_messages_time');
    load([char(dir_saving+"/"+participants(p)+"/eyetrack/"+"/edf_triggers")],'triggers');
    load([char(dir_saving+"/"+participants(p)+"/eyetrack/"+"/edf_sampling_freq")],'sampling_freqs');

    f_s_temp = sampling_freqs;

    for tr = 1:num_trials(1)
        trig = triggers(tr);
    
        % Start time as per trigger
        [~, trig_time_idx(tr)] = min(abs(edf_samples_time - edf_messages_time(1, trig)));
    
        % Start and end times
        start_t = trig_time_idx(tr) + floor(trial_latency(1)*f_s_temp);
        end_t = start_t + floor(sum(abs(trial_latency))*f_s_temp) - 1;

        % Extract position with either original trace (250Hz) or downsampled trace (500Hz)
        x_pos_temp = []; y_pos_zeros = [];
        if f_s_temp == 500
            x_pos_temp = x_data_blinkcorrected(:, start_t:end_t)';
            y_pos_temp = y_data_blinkcorrected(:, start_t:end_t)';
        else
            disp("Unrecognized sampling frequency");
        end
    
        % Store position
        x_pos_unmatched(tr, :, :, p) = x_pos_temp;
        y_pos_unmatched(tr, :, :, p) = y_pos_temp;     
    end

    disp("Done for participant "+num2str(p)+" of "+num2str(length(participants)));
end

%% Mark trials with saccades

disp("(3/7) Marking trials with saccades");

% Parameters
screen_pxs = [1920 1080];
saccade_threshold = 1.5; %dva
x_deviation = []; y_deviation = []; eccentricities_px = []; saccade_thresh_dur = 0.05;

% Identify timepoints exceeding threshold
for p = 1:length(participants)
    for eye = 1:2
        x_deviation(:, :, eye, p) = x_pos_unmatched(:, [floor((1.5)*f_s):floor((1.5 + 1)*f_s)], eye, p) - mean(x_pos_unmatched(:, :, eye, p), "all", "omitnan");
        y_deviation(:, :, eye, p) = y_pos_unmatched(:, [floor((1.5)*f_s):floor((1.5 + 1)*f_s)], eye, p) - mean(y_pos_unmatched(:, :, eye, p), "all", "omitnan");        

        eccentricities_px(:, :, eye, p) = sqrt(x_deviation(:, :, eye, p).^2 + y_deviation(:, :, eye, p).^2);
    end
end
points_beyond_threshold = eccentricities_px > (saccade_threshold/dva_per_px);

% Average eyes
eyes_averaged = mean(points_beyond_threshold, 3);

saccade_trials = zeros(num_trials(1), length(participants));

for p = 1:length(participants)
    for tr = 1:num_trials(1)
        saccade_trials(tr, p) = (nnz(eyes_averaged(tr, :, p)) > saccade_thresh_dur*f_s);        
    end
    disp("--- Participant "+num2str(p)+" made saccades in "+num2str(nnz(saccade_trials(:, p)/num_trials(1)))+" trials out of "+num_trials(1))
end

%% Cue-matching of stimulus onset-locked data
disp("(4/7) Cue-matching the data");

% Portion to select
ccl = [-1, 1.5]; % cue-centered latency, sec, must include 0

% Variables for cue-matched data
x_pos_uncorrected = zeros(num_trials(1), floor(sum(abs(ccl))*f_s) + 1, 2, length(participants));
y_pos_uncorrected = x_pos_uncorrected; % trials x timepoints x eyes x participants

for p = 1:length(participants)
    % Load collection info
    load(dir_data+"/"+participants(p)+"/data.mat");
    
    % Cue delays per trial
    base_delays = [reshape(data.base_delay(:, :)', [], 1)'];
    post_trigger_time_sec = -trial_latency(1) + base_delays + 0.75 + 0.5; % sample start to cue
    post_trigger_time_eytckr = floor(post_trigger_time_sec*f_s); % Convert to samples  

    % Direction of attention
    temp = [reshape(data.cue_dirs', [], 1)'];
    attend_sides(p, :) = temp;

    % Extract post-cue portion
    for tr = 1:num_trials
        x_pos_uncorrected(tr, :, :, p) = x_pos_unmatched(tr, (post_trigger_time_eytckr(tr) + floor(ccl(1)*f_s)):(post_trigger_time_eytckr(tr) + floor(ccl(2)*f_s)), :, p);
        y_pos_uncorrected(tr, :, :, p) = y_pos_unmatched(tr, (post_trigger_time_eytckr(tr) + floor(ccl(1)*f_s)):(post_trigger_time_eytckr(tr) + floor(ccl(2)*f_s)), :, p);
    end
end

%% Mark trials with NaNs/blinks
disp("(5/7) Marking trials with NaNs");

% Parameters
screen_pxs = [1920 1080];
nan_free_period = [0, 1] + (-ccl(1)); % cue centered;

% Identify timepoints exceeding threshold
for p = 1:length(participants)
    for tr = 1:size(x_pos_uncorrected, 1)
        nan_or_not = anynan(x_pos_uncorrected(tr, floor(nan_free_period(1)*f_s):floor(nan_free_period(2)*f_s), :, p));    
        nan_trials(tr, p) = nan_or_not;
    end
    disp("--- Participant "+num2str(p)+" had NaNs in "+num2str(nnz(nan_trials(:, p)/num_trials(1)))+" trials out of "+num_trials(1))

    nan_trials_p = nan_trials(:, p);
end

%% NaN Corrections

min_nan_length = 0.02; % sec, patches < this will be interpolated

% Prepare variables
x_pos_unbaselined = x_pos_uncorrected; y_pos_unbaselined = y_pos_uncorrected;

% Commented out, NaNs not interpolated - doesn't actually make a big difference
% % Interpolate patches that are small enough
% fix_counter = 0;
% for p = 1:length(participants)
%     counter_sh = 0; counter_lo = 0;
%     for tr = 1:num_trials
%         nans_logical = isnan(squeeze(x_pos_uncorrected(tr, :, :, 1)));
% 
%         for eye = 1:2
%             state_changes = diff([0 nans_logical(:, eye)' 0]); % when this is 1/-1, a NaN block has started/ended 
% 
%             % Find NaN start/ends
%             idxs_NaN_starts{tr} = find(state_changes==1); 
%             idxs_NaN_ends{tr} = find(state_changes==-1);
% 
%             % If NaNs are present,
%             if ~isempty(idxs_NaN_starts{tr})
%                 % then for each NaN block,
%                 for i = 1:length(idxs_NaN_starts{tr})
%                     % which is within acceptable range,
%                     block_length = idxs_NaN_ends{tr}(i)-idxs_NaN_starts{tr}(i);
% 
%                     if block_length < min_nan_length*f_s
%                         % interpolate the block.
%                         fix_counter = fix_counter + 1;
% 
%                         if idxs_NaN_starts{tr}(i) == 1
%                             % if trial start is already a NaN, interpolate with block end point
%                             x_pos_unbaselined(tr, idxs_NaN_starts{tr}(i):idxs_NaN_ends{tr}(i)-1, eye, p) = ...
%                                 linspace(x_pos_uncorrected(tr, idxs_NaN_ends{tr}(i), eye, p), x_pos_uncorrected(tr, idxs_NaN_ends{tr}(i), eye, p), block_length);
%                             y_pos_unbaselined(tr, idxs_NaN_starts{tr}(i):idxs_NaN_ends{tr}(i)-1, eye, p) = ...
%                                 linspace(y_pos_uncorrected(tr, idxs_NaN_ends{tr}(i), eye, p), y_pos_uncorrected(tr, idxs_NaN_ends{tr}(i), eye, p), block_length);
% 
%                         elseif idxs_NaN_ends{tr}(i) == length(state_changes)
%                             % if trial end is a NaN, interpolate with block start point
%                             x_pos_unbaselined(tr, idxs_NaN_starts{tr}(i):idxs_NaN_ends{tr}(i)-1, eye, p) = ...
%                                 linspace(x_pos_uncorrected(tr, idxs_NaN_starts{tr}(i)-1, eye, p), x_pos_uncorrected(tr, idxs_NaN_starts{tr}(i)-1, eye, p), block_length);
%                             y_pos_unbaselined(tr, idxs_NaN_starts{tr}(i):idxs_NaN_ends{tr}(i)-1, eye, p) = ...
%                                 linspace(y_pos_uncorrected(tr, idxs_NaN_starts{tr}(i)-1, eye, p), y_pos_uncorrected(tr, idxs_NaN_starts{tr}(i)-1, eye, p), block_length);
% 
%                         else
%                             % if both start and end point are available
%                             x_pos_unbaselined(tr, idxs_NaN_starts{tr}(i)-1:idxs_NaN_ends{tr}(i), eye, p) = ...
%                                 linspace(x_pos_uncorrected(tr, idxs_NaN_starts{tr}(i)-1, eye, p), x_pos_uncorrected(tr, idxs_NaN_ends{tr}(i), eye, p), block_length+2);
%                             y_pos_unbaselined(tr, idxs_NaN_starts{tr}(i)-1:idxs_NaN_ends{tr}(i), eye, p) = ...
%                                 linspace(y_pos_uncorrected(tr, idxs_NaN_starts{tr}(i)-1, eye, p), y_pos_uncorrected(tr, idxs_NaN_ends{tr}(i), eye, p), block_length+2);
% 
%                         end
%                     end
%                 end
%             end           
%         end
%     end
% end


%% Baseline Correction
disp("(6/7) Baseline correcting and converting to dva")

% Baseline period
baseline_int = [-0.9 -0.2] + (-ccl(1)); % sec, wrt. cue onset, + cue latency(1)

% Prepare variables
x_pos_px = x_pos_unbaselined; y_pos_px = y_pos_unbaselined;

x_pos_px = x_pos_unbaselined - repmat(mean(x_pos_unbaselined(:, floor(baseline_int(1)*f_s):floor(baseline_int(2)*f_s), :, :), 2, "omitnan"), 1, size(x_pos_unbaselined, 2), 1, 1);
y_pos_px = y_pos_unbaselined - repmat(mean(y_pos_unbaselined(:, floor(baseline_int(1)*f_s):floor(baseline_int(2)*f_s), :, :), 2, "omitnan"), 1, size(y_pos_unbaselined, 2), 1, 1);

% DVA conversion
x_pos_dva = x_pos_px.*dva_per_px;
y_pos_dva = y_pos_px.*dva_per_px;


% Note trials with outlier baselines
baseline_outlier_trials = [];
for p = 1:length(participants)
    baselines = mean(x_pos_unbaselined(:, floor(baseline_int(1)*f_s):floor(baseline_int(2)*f_s), :, :), 2, "omitnan");
    baselines_avgd = squeeze(mean(baselines(:, :, :, p), 3, "omitnan"));
    baselines_y = mean(y_pos_unbaselined(:, floor(baseline_int(1)*f_s):floor(baseline_int(2)*f_s), :, :), 2, "omitnan");
    baselines_avgd_y = squeeze(mean(baselines_y(:, :, :, p), 3, "omitnan"));    

    % Find stdev
    threshold = 2*std(baselines_avgd, "omitnan"); avg_base = mean(baselines_avgd, "omitnan");
    threshold_y = 2*std(baselines_avgd_y, "omitnan"); avg_base_y = mean(baselines_avgd_y, "omitnan");

    % Trial idxs
    baseline_outlier = ((baselines_avgd) > (avg_base + threshold)) | ((baselines_avgd) < (avg_base - threshold));
    baseline_outlier_y = ((baselines_avgd_y) > (avg_base_y + threshold_y)) | ((baselines_avgd_y) < (avg_base_y - threshold_y));

    baseline_outlier_trials(:, p) = baseline_outlier | baseline_outlier_y;
end


%% Exclude bad trials and average
disp("(7/7) Averaging trials without saccades")

% prepare variables
x_pos_dva_trlavgd = zeros([2, size(x_pos_dva, [2 3 4])]); y_pos_dva_trlavgd = x_pos_dva_trlavgd;
x_pos_dva_p_avgd = zeros([2, size(x_pos_dva, [2 3])]); y_pos_dva_p_avgd = x_pos_dva_p_avgd;
x_pos_dva_no_sac = []; y_pos_dva_no_sac = [];

att_vals = [1, 3]; % Horizontal comparison, 1 = right, 3 = left
% att_vals = [2, 4]; % Vertical comparison, 2  = up, 4 = down

avoid_trials = saccade_trials | baseline_outlier_trials; temp = [];

for p = 1:length(participants)
    disp("--- Participant "+num2str(p)+", omitting "+num2str(nnz(avoid_trials(:, p)/num_trials(1)))+" trials out of "+num_trials(1))
    temp(p) = nnz(avoid_trials(:, p)/num_trials(1));
    for att = 1:2 % left or right
        % Select trials
        accepted_trials = all([attend_sides(p, :) == att_vals(att); ~(avoid_trials(:, p)')]);
        x_pos_dva_no_sac{p} = x_pos_dva(accepted_trials, :, :, p); y_pos_dva_no_sac{p} = y_pos_dva(accepted_trials, :, :, p);

        % Average
        x_pos_dva_trlavgd(att, :, :, p) = squeeze(mean(x_pos_dva_no_sac{p}, 1, "omitnan"));         
        y_pos_dva_trlavgd(att, :, :, p) = squeeze(mean(y_pos_dva_no_sac{p}, 1, "omitnan")); 
    end
end

% Manually determined eyes to use based on data inspection, per participant
% 0 - both, 1 - just left, 2 - just right
eyes_to_use = zeros(1, length(participants));
% eyes_to_use([1, 15]) = 1; eyes_to_use([14, 20]) = 2;
x_pos_dva_e_avgd = []; y_pos_dva_e_avgd = [];
% Average eyes
for p = 1:length(participants)
    switch eyes_to_use(p)
        case 0
            x_pos_dva_e_avgd(:, :, p) = squeeze(mean(x_pos_dva_trlavgd(:, :, :, p), 3)); y_pos_dva_e_avgd(:, :, p) = squeeze(mean(y_pos_dva_trlavgd(:, :, :, p), 3));
        case 1
            x_pos_dva_e_avgd(:, :, p) = squeeze(x_pos_dva_trlavgd(:, :, 1, p)); y_pos_dva_e_avgd(:, :, p) = squeeze(y_pos_dva_trlavgd(:, :, 1, p));
        case 2
            x_pos_dva_e_avgd(:, :, p) = squeeze(x_pos_dva_trlavgd(:, :, 2, p)); y_pos_dva_e_avgd(:, :, p) = squeeze(y_pos_dva_trlavgd(:, :, 2, p));
    end
end

% Filter
filt_duration = 0.025; % s

win = floor(filt_duration*f_s); b = (1/win)*ones(1,win); a = 1;
x_pos_dva_e_avgd_filt = filter(b, a, x_pos_dva_e_avgd, [], 2);
y_pos_dva_e_avgd_filt = filter(b, a, y_pos_dva_e_avgd, [], 2);

x_p_avgd_filt = permute(x_pos_dva_e_avgd_filt, [3, 1, 2]);
y_p_avgd_filt = permute(y_pos_dva_e_avgd_filt, [3, 1, 2]);

%% Prepare plots

% CI
ci = []; ci_y = [];
for att = 1:2
    ci(att, :, :) = bootci(5000, @mean, squeeze(x_p_avgd_filt(:, att, :)))';
    ci_y(att, :, :) = bootci(5000, @mean, squeeze(y_p_avgd_filt(:, att, :)))';
end

% Cluster test
a = []; b = []; c = []; d = []; f = []; g = [];
[a{1}, b{1}, c{1}, d{1}, clust_sigs, f{1}, g{1}] = OneDimClusterPermutation(squeeze(x_p_avgd_filt(:, 1, :) - x_p_avgd_filt(:, 2, :)), 0.01*f_s, 5000, 0.05, 0.05);
[a{2}, b{2}, c{2}, d{2}, clust_sigs_y, f{2}, g{2}] = OneDimClusterPermutation(squeeze(y_p_avgd_filt(:, 1, :) - y_p_avgd_filt(:, 2, :)), 0.01*f_s, 5000, 0.05, 0.05);
[a{3}, b{3}, c{3}, d{3}, clust_sigs_neg, f{3}, g{3}] = OneDimClusterPermutation(squeeze(x_p_avgd_filt(:, 2, :) - x_p_avgd_filt(:, 1, :)), 0.01*f_s, 5000, 0.05, 0.05);
[a{4}, b{4}, c{4}, d{4}, clust_sigs_neg_y, f{4}, g{4}] = OneDimClusterPermutation(squeeze(y_p_avgd_filt(:, 2, :) - y_p_avgd_filt(:, 1, :)), 0.01*f_s, 5000, 0.05, 0.05);

% CI Diffs
ci_diffs = []; ci_y_diffs = [];
ci_diffs = bootci(5000, @mean, squeeze(x_p_avgd_filt(:, 1, :) - x_p_avgd_filt(:, 2, :)))';
ci_y_diffs = bootci(5000, @mean, squeeze(y_p_avgd_filt(:, 1, :) - y_p_avgd_filt(:, 2, :)))';

% Cluster tests prior to differences
cluster_sigs_nondiffs = []; cluster_sigs_nondiffs_y = [];
z = []; y = []; x = []; w = []; u = []; s = [];
for pos = 1:2
    [z{pos, 1}, y{pos, 1}, x{pos, 1}, w{pos, 1}, cluster_sigs_nondiffs(pos, 1, :), u{pos, 1}, s{pos, 1}] = OneDimClusterPermutation(squeeze(x_p_avgd_filt(:, pos, :)), 0.01*f_s, 5000, 0.05, 0.05);
    [z{pos, 2}, y{pos, 2}, x{pos, 2}, w{pos, 2}, cluster_sigs_nondiffs_y(pos, 1, :), u{pos, 2}, s{pos, 2}] = OneDimClusterPermutation(squeeze(y_p_avgd_filt(:, pos, :)), 0.01*f_s, 5000, 0.05, 0.05);

    [z{pos, 3}, y{pos, 3}, x{pos, 3}, w{pos, 3}, cluster_sigs_nondiffs(pos, 2, :), u{pos, 3}, s{pos, 3}] = OneDimClusterPermutation(squeeze(-x_p_avgd_filt(:, pos, :)), 0.01*f_s, 5000, 0.05, 0.05);
    [z{pos, 4}, y{pos, 4}, x{pos, 4}, w{pos, 4}, cluster_sigs_nondiffs_y(pos, 2, :), u{pos, 4}, s{pos, 4}] = OneDimClusterPermutation(squeeze(-y_p_avgd_filt(:, pos, :)), 0.01*f_s, 5000, 0.05, 0.05);
end

y_p_avgd_filt = -y_p_avgd_filt;
ci_y = - ci_y;
ci_y_diffs = -ci_y_diffs;

t = linspace(ccl(1), ccl(2), size(x_p_avgd_filt, 3));


%% Paper figures - x direction (Horizontal comparison)

close all
fi = figure('Units', 'Normalized', 'Position', [0.1, 0.1, 0.4, 0.75]);

col_vals = [65, 84, 191; 123, 42, 156]/255;

% --- Plot 1/2, actual traces
ax_main = axes('Position', [0.2, 0.45, 0.7, 0.45], 'FontName', 'Nexa-bold', 'FontSize', 12); axes(ax_main); hold on;

% Plot
fill([t, fliplr(t)], [squeeze(ci(1, :, 1)), fliplr(squeeze(ci(1, :, 2)))], col_vals(1, :), 'FaceAlpha', 0.2, 'HandleVisibility', 'off', 'EdgeColor', 'none');
plot(t, squeeze(mean(x_p_avgd_filt(:, 1, :))), 'Color', col_vals(1, :), 'LineWidth', 1.5);
fill([t, fliplr(t)], [squeeze(ci(2, :, 1)), fliplr(squeeze(ci(2, :, 2)))], col_vals(2, :), 'FaceAlpha', 0.2, 'HandleVisibility', 'off', 'EdgeColor', 'none');
plot(t, squeeze(mean(x_p_avgd_filt(:, 2, :))), 'Color', col_vals(2, :), 'LineWidth', 1.5);

for sign = 1:2
    plot(t(find(cluster_sigs_nondiffs(1, sign, :))), 0.09*ones(size(t(find(cluster_sigs_nondiffs(1, sign, :))))), '.', 'Color', 0.9*col_vals(1, :), 'linewidth', 2, 'HandleVisibility', 'off');
    plot(t(find(cluster_sigs_nondiffs(2, sign, :))), -0.09*ones(size(t(find(cluster_sigs_nondiffs(2, sign, :))))), '.', 'Color', 0.9*col_vals(2, :), 'linewidth', 2, 'HandleVisibility', 'off');    
end

% Decor
xline(0, 'k--', 'HandleVisibility', 'off'); yline(0, 'k-', 'linewidth', 1.5, 'HandleVisibility', 'off');
legend('Cue L', 'Cue R', 'Location', 'Southwest'); box on;
ylabel("Horizontal Position (dva,     )", 'FontSize', 14); xticks([]); %xlabel("Time from cue onset (s)");
ylim([-0.1, 0.1]); xlim([-0.25, 1]);


% --- Plot 2/2, difference
ax_main = axes('Position', [0.2, 0.2, 0.7, 0.2], 'FontName', 'Nexa-bold', 'FontSize', 12); axes(ax_main); hold on;

diff_traces = squeeze(x_p_avgd_filt(:, 1, :)) - squeeze(x_p_avgd_filt(:, 2, :));
fill([t, fliplr(t)], [ci_diffs(:, 1)', fliplr(ci_diffs(:, 2)')], 'k', 'FaceAlpha', 0.3, 'EdgeColor', 'none', 'HandleVisibility', 'off');
plot(t, squeeze(mean(diff_traces)), 'k-', 'LineWidth', 2);
plot(t(find(clust_sigs)), -0.11*ones(size(t(find(clust_sigs)))), '.', 'Color', [0, 0, 0], 'linewidth', 2, 'HandleVisibility', 'off');
plot(t(find(clust_sigs_neg)), 0.11*ones(size(t(find(clust_sigs_neg)))), '.', 'Color', [0, 0, 0], 'linewidth', 2, 'HandleVisibility', 'off');

% Decor
xlim([-0.25, 1]); xline(0, 'k--', 'HandleVisibility', 'off'); yline(0, 'k--', 'HandleVisibility', 'off'); box on;
ylabel("Cued L - R", 'FontSize', 14); xlabel("Time after cue onset (s)");
ylim([-0.2, 0.2]); yticks(0.1*[-1, 0, 1]); 

% exportgraphics(fi, 'horizontal_gaze.png', 'Resolution', 400)

%% Paper figures - y direction (Horizontal comparison)

close all
fi = figure('Units', 'Normalized', 'Position', [0.1, 0.1, 0.4, 0.75]);

col_vals = [65, 84, 191; 123, 42, 156]/255;

% --- Plot 1/2, actual traces
ax_main = axes('Position', [0.2, 0.45, 0.7, 0.45], 'FontName', 'Nexa-bold', 'FontSize', 12); axes(ax_main); hold on;

% Plot
fill([t, fliplr(t)], [squeeze(ci_y(1, :, 1)), fliplr(squeeze(ci_y(1, :, 2)))], col_vals(1, :), 'FaceAlpha', 0.1, 'HandleVisibility', 'off', 'EdgeColor', 'none');
plot(t, squeeze(mean(y_p_avgd_filt(:, 1, :))), 'Color', col_vals(1, :), 'LineWidth', 1.5);
fill([t, fliplr(t)], [squeeze(ci_y(2, :, 1)), fliplr(squeeze(ci_y(2, :, 2)))], col_vals(2, :), 'FaceAlpha', 0.1, 'HandleVisibility', 'off', 'EdgeColor', 'none');
plot(t, squeeze(mean(y_p_avgd_filt(:, 2, :))), 'Color', col_vals(2, :), 'LineWidth', 1.5);

for sign = 1:2
    plot(t(find(cluster_sigs_nondiffs_y(1, sign, :))), 0.09*ones(size(t(find(cluster_sigs_nondiffs_y(1, sign, :))))), '.', 'Color', 0.9*col_vals(1, :), 'linewidth', 2, 'HandleVisibility', 'off');
    plot(t(find(cluster_sigs_nondiffs_y(2, sign, :))), -0.09*ones(size(t(find(cluster_sigs_nondiffs_y(2, sign, :))))), '.', 'Color', 0.9*col_vals(2, :), 'linewidth', 2, 'HandleVisibility', 'off');    
end

% Decor
xline(0, 'k--', 'HandleVisibility', 'off'); yline(0, 'k-', 'linewidth', 1.5, 'HandleVisibility', 'off');
legend('Cue L', 'Cue R', 'Location', 'Southwest'); box on;
ylabel("Vertical Position (dva,     )", 'FontSize', 14); xticks([]); %xlabel("Time from cue onset (s)");
ylim([-0.1, 0.1]); xlim([-0.25, 1]);


% --- Plot 2/2, difference
ax_main = axes('Position', [0.2, 0.2, 0.7, 0.2], 'FontName', 'Nexa-bold', 'FontSize', 12); axes(ax_main); hold on;

diff_traces = squeeze(y_p_avgd_filt(:, 1, :)) - squeeze(y_p_avgd_filt(:, 2, :));
fill([t, fliplr(t)], [ci_y_diffs(:, 1)', fliplr(ci_y_diffs(:, 2)')], 'k', 'FaceAlpha', 0.3, 'EdgeColor', 'none', 'HandleVisibility', 'off');
plot(t, squeeze(mean(diff_traces)), 'k-', 'LineWidth', 2);
plot(t(find(clust_sigs_y)), -0.11*ones(size(t(find(clust_sigs_y)))), '.', 'Color', [0, 0, 0], 'linewidth', 2, 'HandleVisibility', 'off');
plot(t(find(clust_sigs_neg_y)), 0.11*ones(size(t(find(clust_sigs_neg_y)))), '.', 'Color', [0, 0, 0], 'linewidth', 2, 'HandleVisibility', 'off');

% Decor
xlim([-0.25, 1]); xline(0, 'k--', 'HandleVisibility', 'off'); yline(0, 'k--', 'HandleVisibility', 'off'); box on;
ylabel("Cued L - R", 'FontSize', 14); xlabel("Time after cue onset (s)");
ylim([-0.2, 0.2]); yticks(0.1*[-1, 0, 1]); 

% exportgraphics(fi, 'vertical_gaze.png', 'Resolution', 400)


%% Paper figures - x direction (Vertical comparison)

close all
fi = figure('Units', 'Normalized', 'Position', [0.1, 0.1, 0.4, 0.75]);

col_vals = [173, 47, 152; 209, 2, 2]/255;

% --- Plot 1/2, actual traces
ax_main = axes('Position', [0.2, 0.45, 0.7, 0.45], 'FontName', 'Nexa-bold', 'FontSize', 12); axes(ax_main); hold on;

% Plot
fill([t, fliplr(t)], [squeeze(ci(1, :, 1)), fliplr(squeeze(ci(1, :, 2)))],  col_vals(1, :), 'FaceAlpha', 0.1, 'HandleVisibility', 'off', 'EdgeColor', 'none');
plot(t, squeeze(mean(x_p_avgd_filt(:, 1, :))), 'Color', col_vals(1, :), 'LineWidth', 1.5);
fill([t, fliplr(t)], [squeeze(ci(2, :, 1)), fliplr(squeeze(ci(2, :, 2)))],  col_vals(2, :), 'FaceAlpha', 0.1, 'HandleVisibility', 'off', 'EdgeColor', 'none');
plot(t, squeeze(mean(x_p_avgd_filt(:, 2, :))), 'Color', col_vals(2, :), 'LineWidth', 1.5);

for sign = 1:2
    plot(t(find(cluster_sigs_nondiffs(1, sign, :))), 0.09*ones(size(t(find(cluster_sigs_nondiffs(1, sign, :))))), '.', 'Color', 0.9* col_vals(1, :), 'linewidth', 2, 'HandleVisibility', 'off');
    plot(t(find(cluster_sigs_nondiffs(2, sign, :))), -0.09*ones(size(t(find(cluster_sigs_nondiffs(2, sign, :))))), '.', 'Color', 0.9* col_vals(2, :), 'linewidth', 2, 'HandleVisibility', 'off');    
end

% Decor
xline(0, 'k--', 'HandleVisibility', 'off'); yline(0, 'k-', 'linewidth', 1.5, 'HandleVisibility', 'off');
legend('Cue U', 'Cue D', 'Location', 'Southwest'); box on;
ylabel("Horizontal Position (dva,     )", 'FontSize', 14); xticks([]); %xlabel("Time from cue onset (s)");
ylim([-0.1, 0.1]); xlim([-0.25, 1]);


% --- Plot 2/2, difference
ax_main = axes('Position', [0.2, 0.2, 0.7, 0.2], 'FontName', 'Nexa-bold', 'FontSize', 12); axes(ax_main); hold on;

diff_traces = squeeze(x_p_avgd_filt(:, 1, :)) - squeeze(x_p_avgd_filt(:, 2, :));
fill([t, fliplr(t)], [ci_diffs(:, 1)', fliplr(ci_diffs(:, 2)')], 'k', 'FaceAlpha', 0.3, 'EdgeColor', 'none', 'HandleVisibility', 'off');
plot(t, squeeze(mean(diff_traces)), 'k-', 'LineWidth', 2);
plot(t(find(clust_sigs)), 0.11*ones(size(t(find(clust_sigs)))), '.', 'Color', [0, 0, 0], 'linewidth', 2, 'HandleVisibility', 'off');
plot(t(find(clust_sigs_neg)), -0.11*ones(size(t(find(clust_sigs_neg)))), '.', 'Color', [0, 0, 0], 'linewidth', 2, 'HandleVisibility', 'off');

% Decor
xlim([-0.25, 1]); xline(0, 'k--', 'HandleVisibility', 'off'); yline(0, 'k--', 'HandleVisibility', 'off'); box on;
ylabel("Cued U - D", 'FontSize', 14); xlabel("Time after cue onset (s)");
ylim([-0.2, 0.2]); yticks(0.1*[-1, 0, 1]); 

% exportgraphics(fi, 'horizontal_gaze.png', 'Resolution', 400)

%% Figures - y direction (Vertical comparison)

close all
fi = figure('Units', 'Normalized', 'Position', [0.1, 0.1, 0.4, 0.75]);

col_vals = [173, 47, 152; 209, 2, 2]/255;

% --- Plot 1/2, actual traces
ax_main = axes('Position', [0.2, 0.45, 0.7, 0.45], 'FontName', 'Nexa-bold', 'FontSize', 12); axes(ax_main); hold on;

% Plot
fill([t, fliplr(t)], [squeeze(ci_y(1, :, 1)), fliplr(squeeze(ci_y(1, :, 2)))],  col_vals(1, :), 'FaceAlpha', 0.1, 'HandleVisibility', 'off', 'EdgeColor', 'none');
plot(t, squeeze(mean(y_p_avgd_filt(:, 1, :))), 'Color', col_vals(1, :), 'LineWidth', 1.5);
fill([t, fliplr(t)], [squeeze(ci_y(2, :, 1)), fliplr(squeeze(ci_y(2, :, 2)))],  col_vals(2, :), 'FaceAlpha', 0.1, 'HandleVisibility', 'off', 'EdgeColor', 'none');
plot(t, squeeze(mean(y_p_avgd_filt(:, 2, :))), 'Color', col_vals(2, :), 'LineWidth', 1.5);

for sign = 1:2
    plot(t(find(cluster_sigs_nondiffs_y(1, sign, :))), 0.09*ones(size(t(find(cluster_sigs_nondiffs_y(1, sign, :))))), '.', 'Color', 0.9* col_vals(1, :), 'linewidth', 2, 'HandleVisibility', 'off');
    plot(t(find(cluster_sigs_nondiffs_y(2, sign, :))), -0.09*ones(size(t(find(cluster_sigs_nondiffs_y(2, sign, :))))), '.', 'Color', 0.9* col_vals(2, :), 'linewidth', 2, 'HandleVisibility', 'off');    
end

% Decor
xline(0, 'k--', 'HandleVisibility', 'off'); yline(0, 'k-', 'linewidth', 1.5, 'HandleVisibility', 'off');
legend('Cue U', 'Cue D', 'Location', 'Southwest'); box on;
ylabel("Vertical Position (dva,     )", 'FontSize', 14); xticks([]); %xlabel("Time from cue onset (s)");
ylim([-0.1, 0.1]); xlim([-0.25, 1]);


% --- Plot 2/2, difference
ax_main = axes('Position', [0.2, 0.2, 0.7, 0.2], 'FontName', 'Nexa-bold', 'FontSize', 12); axes(ax_main); hold on;

diff_traces = squeeze(y_p_avgd_filt(:, 1, :)) - squeeze(y_p_avgd_filt(:, 2, :));
fill([t, fliplr(t)], [ci_y_diffs(:, 1)', fliplr(ci_y_diffs(:, 2)')], 'k', 'FaceAlpha', 0.3, 'EdgeColor', 'none', 'HandleVisibility', 'off');
plot(t, squeeze(mean(diff_traces)), 'k-', 'LineWidth', 2);
plot(t(find(clust_sigs_y)), 0.11*ones(size(t(find(clust_sigs_y)))), '.', 'Color', [0, 0, 0], 'linewidth', 2, 'HandleVisibility', 'off');
plot(t(find(clust_sigs_neg_y)), -0.11*ones(size(t(find(clust_sigs_neg_y)))), '.', 'Color', [0, 0, 0], 'linewidth', 2, 'HandleVisibility', 'off');

% Decor
xlim([-0.25, 1]); xline(0, 'k--', 'HandleVisibility', 'off'); yline(0, 'k--', 'HandleVisibility', 'off'); box on;
ylabel("Cued U - D", 'FontSize', 14); xlabel("Time after cue onset (s)");
ylim([-0.2, 0.2]); yticks(0.1*[-1, 0, 1]); 

% exportgraphics(fi, 'vertical_gaze.png', 'Resolution', 400)



























%% Plot 3/3 - number of trials spread
close all

figure('units','normalized','outerposition',[0.5 0 0.12 0.75]);

trial_inclusion_rates = 1 - sum(avoid_trials, 1)/size(avoid_trials, 1);
x = ones(1, length(participants)) + 0.02*rand(1, length(participants));
c = linspace(1, 7, length(x));

scatter(x, trial_inclusion_rates, [], c, "filled"); 

xlim([0.98 1.04]); ylim([0 1]); xticks([]); ylabel("Proportion of trials included")
