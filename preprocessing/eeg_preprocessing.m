%% EEG Preprocessing
% =========================================================================
% Template script for preprocessing one EEG participant.
% Run once per participant; set subject and dir_data below.
%
% Pipeline:
%   1. Specify bad channels
%   2. Re-reference to common average (excluding bad channels) + high-pass
%      and notch filtering (FieldTrip)
%   3. ICA decomposition and (blink) artefact component removal
%   4. Add behavioural trial information from the task data file
%   5. Remove overlapping trials
%   6. Manual trial rejection
%   7. Save cleaned data
%
% REQUIREMENTS:
%   FieldTrip must be on the MATLAB path (set dir_fieldtrip below).
%   Raw EEG data must be in BioSemi .bdf format.
%
% OUTPUT:
%   <subject>_preprocessed.mat  — cleaned FieldTrip data structure
%   preproc/                    — folder with ICA components, bad channels,
%                                 and bad trial indices
% =========================================================================

% ---- Configuration ----
subject      = 'XX';                  % two-letter participant ID
dir_data     = '<path_to_data>/';     % root folder containing participant subfolders
dir_fieldtrip = '<path_to_fieldtrip>'; % FieldTrip toolbox root
% -----------------------

filename = char(dir_data+subject+"/"+subject+"_EEG.bdf");
triggers = 5; window = [1.5, 1.5];

addpath(dir_fieldtrip); ft_defaults;

cd(char(dir_data+subject+"/"));

if ~exist('./preproc', 'dir')
    mkdir preproc;
end

%% Specify Bad Channels

bad_chans = []; % by name
badchannums = []; % by number

badrefchans = {};
for ch = 1:length(bad_chans)
    badrefchans{ch} = char(bad_chans(ch));
end

% Make channel list
for i = 1:length(badchannums)
    badrefchans{i+length(badrefchans)} = data_temp.label{badchannums(i)};
end

badrefchans = badrefchans(~cellfun('isempty',badrefchans));

% Remove duplicates
try
    for brc1 = 1:length(badrefchans)
        idxx = 1:length(badrefchans);
        idxx(brc1) = [];
        for brc2 = idxx
            if strcmp(badrefchans{brc1},badrefchans{brc2})
                badrefchans(brc2) = [];
                break
            end
        end
    end
catch
end

save(['./preproc/badrefchans_' subject '.mat'],'badrefchans','-v7.3')
fprintf('\nBad channels specified: %d channels total\n', length(badrefchans))

%% Rereference, resample

% Info
cfg = [];
cfg.channel = {'EEG'; 'EXG1'; 'EXG2'; 'Erg1'; 'EXG3';'EXG4';'-EXG5';'-EXG6';'-EXG7';'-Status'};
cfg.trialdef.eventtype  = 'STATUS';
cfg.trialdef.eventvalue = triggers;
cfg.trialdef.prestim    = window(1);
cfg.trialdef.poststim   = window(2);
cfg.dataset             = filename;
cfg = ft_definetrial(cfg);

% Rereference to common average
cfg.reref = 'yes';
cfg.refchannel = {'EEG'};
for ii = 1:length(badrefchans)
    cfg.refchannel{end+1} = ['-' badrefchans{ii}];
end

% Preprocess
cfg.demean         = 'no';
cfg.hpfilter       = 'yes';        % high-pass filtering
cfg.hpfreq         = 0.01;         
cfg.hpfiltord      = 3;
cfg.dftfilter      = 'yes';        % notch filtering
cfg.dftfreq        = [50 100 150]; 
data_temp_allchan = ft_preprocessing(cfg);

% % Resample
% cfg = [];
% cfg.resamplefs = 1024;
% data_temp = ft_resampledata(cfg,data_temp_allchan);
data_temp = data_temp_allchan;
save(['./preproc/data_temp_' subject '.mat'],'data_temp','-v7.3')
fprintf('\nRereference and filtering done, data saved as "data_temp_%s.mat"\n', subject)

%% View data (optional)
close all

% Time-domain Multiplot
cfg = [];
cfg.channel = {'EEG'};
cfg.layout = 'biosemi64.lay';
% cfg.allowoverlap = 'yes';
for ii = 1:length(badrefchans)
    cfg.channel{end+1} = ['-' badrefchans{ii}];
end
ft_databrowser(cfg, data_temp)

tmlck = ft_timelockanalysis(cfg, data_temp);
cfg = [];
cfg.layout  = 'biosemi64.lay';
cfg.channel = {'EEG'};
ft_multiplotER(cfg,tmlck)

cfg          = [];
cfg.layout   = 'biosemi64.lay';
cfg.method   = 'summary';
cfg.channel  = {'EEG'};
dummy        = ft_rejectvisual(cfg, data_temp);

%% ICA

load(['preproc/data_temp_' subject '.mat'])

cfg = [];
cfg.demean = 'yes';

cfg.method = 'runica';
% Alternative: fastica (faster on some systems)
% cfg.method = 'fastica';
% cfg.fastica.approach = 'symm';
% cfg.fastica.g = 'gauss';

% % Remove bad channels from ICA
% cfg.channel = {'EEG'};
% for ii = 1:length(badrefchans)
%     cfg.channel{end+1} = ['-' badrefchans{ii}];
% end

% Run ICA
tic
comp_tms = ft_componentanalysis(cfg, data_temp);
toc
save(['./preproc/compN_' subject],'comp_tms','-v7.3')
fprintf('\nDecomposition done, components saved as "compN_%s.mat"\n', subject)

%% Visualise ICA

% ICA topoplot
cfg           = [];
cfg.component = 1:30;
cfg.comment   = 'no';
cfg.layout    = 'biosemi64.lay';
ft_topoplotIC(cfg, comp_tms);

% ICA by trial
cfg          = [];
cfg.layout   = 'biosemi64.lay';
cfg.viewmode = 'component'; 
ft_databrowser(cfg, comp_tms);

cfg = [];
tmlckcmp = ft_timelockanalysis(cfg, comp_tms);

% ICA by component average across trials
cfg          = [];
cfg.layout   = 'biosemi64.lay';
cfg.xlim     = [-2.3 4];
ft_databrowser(cfg, tmlckcmp);

%% Remove ICA components 

% Bad components
bad_comp  = [];
save(['./preproc/bad_compN_' subject],'bad_comp','-v7.3')  

% load(['./preproc/compN_' subject]);
% load(['./preproc/bad_compN_' subject]);

% Removal
cfg            = [];
cfg.demean     = 'no';
cfg.unmixing   = comp_tms.unmixing; 
cfg.topolabel  = comp_tms.topolabel; 
comp_tms       = ft_componentanalysis(cfg, data_temp);

cfg            = [];
cfg.component  = bad_comp;
cfg.demean     = 'no';
data_temp_2    = ft_rejectcomponent(cfg, comp_tms);

fprintf('\nBad components removed: %d component(s) total\n', length(bad_comp))

%% Add trial information

load(char(dir_data+subject+"/data.mat"));

all_info = [];
all_info(:, 1) = 1:(15*48);
all_info(:, 2) = [reshape(data.responses', [], 1)'];
all_info(:, 3) = [reshape(data.reaction_time', [], 1)'];
all_info(:, 4) = [reshape(data.cue_types', [], 1)'];
all_info(:, 5) = [reshape(data.singleton_present', [], 1)'];
all_info(:, 6) = [reshape(data.cue_target_delays', [], 1)'];
for i = 1:3
    all_info(:, 6+i) = [reshape(squeeze(data.random_phases(:, :, i))', [], 1)'];
end
all_info(:, 10) = [reshape(data.base_delay', [], 1)'];

% if ~isempty(data.missed.missed_number)
%     for miss = 1:length(data.missed.missed_number)
%         all_info(data.missed.missed_number(miss), :) = [];
%     end
% end
% all_info(1:9,:) = [];

data_temp_2.trialinfo(:, 2:11) = all_info;

disp("Trial information added")

%% Remove overlapping trials

times = data_temp_2.sampleinfo;
overlap_info = (times(2:end, 1) - times(1:end-1, 2))/2048;
trials_to_keep = [find(overlap_info >= 0.05); size(times, 1)]; 

cfg = []; cfg.trials = trials_to_keep;
data_temp_2 = ft_selectdata(cfg, data_temp_2);

fprintf('\nOverlapping trials removed: %d/%d overlapping trials\n', length(times)-length(trials_to_keep), length(times))

%% Remove bad trials manually

load(['./preproc/badrefchans_' subject '.mat'])

% Remove bad channels from view
cfg = [];
cfg.channel{1} = 'EEG';
for yy = 1:length(badrefchans)
    cfg.channel{yy+1} = ['-' badrefchans{yy}];
end

% Mark bad trials
cfg.allowoverlap = 'yes';
[rtfct] = ft_databrowser(cfg, data_temp_2); 
rtfct = rtfct.artfctdef.visual.artifact;

save(['./preproc/bad_trials_post2_' subject],'rtfct','-v7.3')

% Remove bad trials
cfg_artifact = [];
cfg_artifact.artfctdef.reject = 'complete';
cfg_artifact.allowoverlap = 'yes';
cfg_artifact.artfctdef.eog.artifact =  rtfct;
data_temp_3 = ft_rejectartifact(cfg_artifact, data_temp_2);

%% Find and save indices of bad trials
trial_startpoints = data_temp_2.sampleinfo(:, 1);
load(['./preproc/bad_trials_post2_' subject])

% First, indices of removed overlap trials
removed_trials_logical = zeros(1, 15*48);
removed_trials_logical(trials_to_keep) = 1;

% Then, artifact trials
removed_trials_within_nonoverlapping = ones(1, length(trials_to_keep));
for tr = 1:size(rtfct, 1)
    removed_trials_within_nonoverlapping(find(diff(sign(trial_startpoints - 1 - rtfct(tr, 1))))) = 0;
end

removed_trials_logical(trials_to_keep) = removed_trials_within_nonoverlapping;

save(['./preproc/' subject '_badtrial_idxs'],'removed_trials_logical','-v7.3');

fprintf('\nBad trials removed: %d/%d (%.2f %%)\n', length(removed_trials_logical) - sum(removed_trials_logical), length(trial_startpoints), (length(removed_trials_logical) - sum(removed_trials_logical))/length(trial_startpoints)*100)

%% Save data

save([subject '_preprocessed'],'data_temp_3','-v7.3');

fprintf('\nPreprocessed data saved as "%s_preprocessed.mat"\n', subject)
