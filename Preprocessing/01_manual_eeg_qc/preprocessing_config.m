function cfg = preprocessing_config()
% PREPROCESSING_CONFIG Editable settings for the 64-channel N2/N3 QC workflow.
% Defaults run the supplied synthetic example; edit paths for your own data.
root = fileparts(mfilename('fullpath')); % portable project root
toolboxes = fullfile(root,'..','toolboxes');
if ~isfolder(toolboxes)
    toolboxes = fullfile(root,'..','睡眠预处理以及特征提取');
end
cfg.eeglab_root = fullfile(toolboxes,'eeglab2023.1');
cfg.cleaner_root = fullfile(toolboxes,'Hd-SleepCleaner-master');
if ~isempty(getenv('EEGLAB_ROOT')), cfg.eeglab_root=getenv('EEGLAB_ROOT'); end
if ~isempty(getenv('HD_SLEEP_CLEANER_ROOT')), cfg.cleaner_root=getenv('HD_SLEEP_CLEANER_ROOT'); end
cfg.eeg_file = fullfile(root,'example_data','sub-demo_eeg.mat'); % variable EEG
cfg.stage_file = fullfile(root,'example_data','sub-demo_staging.mat');
cfg.stage_variable = 'data2'; % explicit name; never guess between MAT fields
cfg.stage_coding = 'negative'; % negative: W=1,REM=0,N1=-1,N2=-2,N3=-3
% For positive coding (W=0,N1=1,N2=2,N3=3,REM=4), use 'positive'.
cfg.subject = 'sub-demo';
cfg.output_dir = fullfile(root,'example_outputs','NREM_sub-demo');
cfg.epoch_seconds = 30;
cfg.target_srate = 125;
cfg.apply_lowpass = true; % Kaiser FIR: pass 30 Hz, stop 49.75 Hz
% Input MUST NOT already have a high-pass filter. Apply one 0.1-Hz FIR here.
cfg.input_processing_description = 'Synthetic EEG without prior high-pass filtering; see example_data/README.md.';
cfg.channel_location_file = fullfile(cfg.cleaner_root,'chanlocs','locs64.loc');
% Input data rows MUST follow this exact study montage. Do not use for
% another montage by changing labels alone: interpEPO has fixed indices.
cfg.channel_labels = {'Fp1','Fp2','F3','F4','C3','C4','P3','P4','O1','O2',...
    'F7','F8','T7','T8','P7','P8','Fz','Cz','Pz','REOG','FC1','FC2',...
    'CP1','CP2','FC5','FC6','CP5','CP6','LECG','RECG','M1','M2',...
    'F1','F2','C1','C2','P1','P2','AF3','AF4','FC3','FC4','CP3','CP4',...
    'PO3','PO4','F5','F6','C5','C6','P5','P6','LEMG','REMG','FT7',...
    'FT8','EMGREF','LEOG','PO7','PO8','Fpz','CPz','POz','Oz'};
cfg.manual_good_epochs = []; % original 1-based epochs; [] means no extra mask
cfg.review_checkpoint = ''; % optional checkpoint produced by THIS wrapper
% Set true to zero globally bad channels using their original EEG row indices.
% Default false preserves their signal values and records the QC indices.
cfg.zero_globally_bad_channels = false;
end


