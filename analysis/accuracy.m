%% accuracy.m
% =========================================================================
% Extracts per-trial accuracy and cue type from preprocessed data for
% each participant, then computes per-participant accuracy percentages
% (overall and per cue condition).
%
% PARAMETERS:
%   dir_data      - path to participant data folders
%   dir_saving    - path where output is saved
%   participants  - string array of participant IDs, or ["all"] to
%                   auto-detect from dir_data
%
% OUTPUT (saved to dir_saving):
%   accuracy_data - struct with fields:
%     .participants     - string array of participant IDs
%     .overall          - n_participants x 1 vector, overall accuracy (%)
%     .per_cue          - n_participants x n_cue_conditions matrix,
%                         accuracy (%) per cue condition (cols: inner, middle, outer)
%     .cue_values       - cue condition codes [1, 2, 3]
%     .cue_labels       - labels for cue conditions
%     .trial_data       - cell array (n_participants x 1); each cell is
%                         an n_trials x 2 matrix [accuracy, cue_type]
%
% =========================================================================

%% Settings
clear all; close all; clc

participants = ["all"];

dir_data   = "<path_to_data>/";
dir_saving = "<path_to_output>/";

% Cue conditions to report per-condition accuracy for (exclude 0 = overall)
cue_values = [1, 2, 3];
cue_labels = ["Inner", "Outer", "Both"];

% How to handle missed trials (accuracy == -2):
%   "exclude" - remove missed trials before computing accuracy
%   "wrong"   - count missed trials as incorrect (0)
missed_trial_handling = "exclude";

saving = 1;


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

n_cues = length(cue_values);


%% Extract accuracy

overall_acc  = NaN(n_participants, 1);
per_cue_acc  = NaN(n_participants, n_cues);
trial_data   = cell(n_participants, 1);

for p = 1:n_participants

    disp("*** " + participants_list(p) + " ***");
    prep_file = char(dir_data + participants_list(p) + "/" + participants_list(p) + "_preprocessed.mat");
    load(prep_file, "data_temp_3");

    button   = data_temp_3.trialinfo(:, 3); % button press 0 = absent (left), 1 = present (right, -1 = other, -2 missed
    target   = data_temp_3.trialinfo(:, 6); % target 0 = absent, 1 = present
    acc      = (button == target) ./ (button >= 0);  % 1=correct, 0=wrong, NaN=missed/other button
    cue_type = data_temp_3.trialinfo(:, 5);  % cue condition per trial

    % Handle missed trials
    missed = isnan(acc);
    if missed_trial_handling == "exclude"
        
    elseif missed_trial_handling == "wrong"
        acc(missed) = 0;
    else
        error("Unknown missed_trial_handling value: " + missed_trial_handling);
    end

    % Store raw trial-level data
    trial_data{p} = [acc, cue_type];

    % Overall accuracy (exclude NaN trials)
    overall_acc(p) = mean(acc(~isnan(acc))) * 100;

    % Per-cue accuracy
    for c = 1:n_cues
        mask = cue_type == cue_values(c) & ~isnan(acc);
        if any(mask)
            per_cue_acc(p, c) = mean(acc(mask)) * 100;
        end
    end

    disp("  Overall: " + sprintf("%.1f", overall_acc(p)) + "%" + ...
         "  |  Inner: " + sprintf("%.1f", per_cue_acc(p,1)) + "%" + ...
         "  |  Outer: " + sprintf("%.1f", per_cue_acc(p,2)) + "%" + ...
         "  |  Both: " + sprintf("%.1f", per_cue_acc(p,3)) + "%");
end


%% Save

accuracy_data.participants = participants_list;
accuracy_data.overall      = overall_acc;
accuracy_data.per_cue      = per_cue_acc;
accuracy_data.cue_values   = cue_values;
accuracy_data.cue_labels   = cue_labels;
accuracy_data.trial_data   = trial_data;

if saving
    if ~isfolder(dir_saving)
        mkdir(char(dir_saving));
    end
    save(char(dir_saving + "accuracy_data.mat"), "accuracy_data");
    disp("Saved to " + dir_saving + "accuracy_data.mat");
end

disp("Done.");
