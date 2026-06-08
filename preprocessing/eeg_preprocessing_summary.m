%% eeg_preprocessing_summary.m
%  Loops through subject folders, loads preprocessing quality files,
%  and creates a summary table of bad reference channels and bad trials.
%
%  Output: a table saved as both .mat and .csv in the parent folder.

%% ---- Configuration ----
% Path to the folder containing all subject folders
parent_folder = '<path_to_data>';

% Output filename (without extension). Files will be saved as .mat and .csv
output_name = 'preproc_summary';

% Regex pattern to identify subject folders (default: exactly 2 uppercase letters)
subject_pattern = '^[A-Z]{2}$';

% Total number of trials per subject (used to compute bad trial percentage)
total_trials = 720;

%% ---- Find subject folders ----
all_entries = dir(parent_folder);
all_entries = all_entries([all_entries.isdir]);  % keep only directories
folder_names = {all_entries.name};

% Filter folders matching the subject pattern
is_subject = ~cellfun('isempty', regexp(folder_names, subject_pattern));
subject_ids = sort(folder_names(is_subject))';  % column cell array, sorted

n_subjects = length(subject_ids);
fprintf('Found %d subject folders matching pattern "%s".\n\n', n_subjects, subject_pattern);

%% ---- Pre-allocate result arrays ----
bad_refchans  = NaN(n_subjects, 1);
bad_trials    = NaN(n_subjects, 1);
bad_trials_pct = NaN(n_subjects, 1);

%% ---- Loop through subjects ----
for i = 1:n_subjects
    subj = subject_ids{i};
    preproc_dir = fullfile(parent_folder, subj, 'preproc');

    % Check if preproc folder exists
    if ~isfolder(preproc_dir)
        fprintf('  [%s] preproc folder not found — skipping.\n', subj);
        continue
    end

    % Build file paths
    badrefchans_file = fullfile(preproc_dir, sprintf('badrefchans_%s.mat', subj));
    badtrial_file    = fullfile(preproc_dir, sprintf('%s_badtrial_idxs.mat', subj));

    % --- Load bad reference channels ---
    if isfile(badrefchans_file)
        tmp = load(badrefchans_file, 'badrefchans');
        if isfield(tmp, 'badrefchans')
            bad_refchans(i) = length(tmp.badrefchans);
        else
            fprintf('  [%s] Variable "badrefchans" not found in %s — storing NaN.\n', subj, badrefchans_file);
        end
    else
        fprintf('  [%s] File not found: %s\n', subj, badrefchans_file);
    end

    % --- Load bad trial indices ---
    if isfile(badtrial_file)
        tmp = load(badtrial_file, 'removed_trials_logical');
        if isfield(tmp, 'removed_trials_logical')
            % 1 = keep, 0 = removed  =>  bad trials = number of zeros
            n_bad = sum(tmp.removed_trials_logical == 0);
            bad_trials(i)     = n_bad;
            bad_trials_pct(i) = (n_bad / total_trials) * 100;
        else
            fprintf('  [%s] Variable "removed_trials_logical" not found in %s — storing NaN.\n', subj, badtrial_file);
        end
    else
        fprintf('  [%s] File not found: %s\n', subj, badtrial_file);
    end
end

%% ---- Build summary table ----
SubjectID   = string(subject_ids);
BadRefChans = bad_refchans;
BadTrials   = bad_trials;
BadTrialsPct = bad_trials_pct;

summary_table = table(SubjectID, BadRefChans, BadTrials, BadTrialsPct);

%% ---- Display table ----
fprintf('\n===== Preprocessing Summary =====\n\n');
disp(summary_table);

%% ---- Save outputs ----
mat_path = fullfile(parent_folder, [output_name, '.mat']);
csv_path = fullfile(parent_folder, [output_name, '.csv']);

save(mat_path, 'summary_table');
writetable(summary_table, csv_path);

fprintf('Saved: %s\n', mat_path);
fprintf('Saved: %s\n', csv_path);
