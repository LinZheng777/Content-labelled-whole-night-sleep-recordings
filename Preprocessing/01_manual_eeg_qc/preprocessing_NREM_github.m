function outputs = preprocessing_NREM_github(cfg)
% PREPROCESSING_NREM_GITHUB Interactive N2/N3 artifact QC and interpolation.
%
% Usage:
%   Run run_demo_NREM from the project root for the supplied synthetic data.
%   For your own data:
%   1. Edit preprocessing_config.m: set toolbox paths, EEG and staging files,
%      staging variable/coding, subject ID and a new output directory.
%   2. Run:
%        cfg = preprocessing_config();
%        outputs = preprocessing_NREM_github(cfg);
%   3. Complete the eight artifact-review screens when prompted.
%
% Inputs:
%   EEG MAT file containing a continuous 64-channel EEGLAB structure named
%   EEG, without prior high-pass filtering. Channel order must match cfg.
%   Staging MAT file containing aligned 30-s sleep-stage labels; set the
%   variable name and coding scheme explicitly in cfg.
%
% Processing:
%   Low-pass filter (if enabled), resample to 125 Hz, apply one 0.1-Hz
%   high-pass filter, review N2/N3 artifacts and interpolate eligible channels.
%   Four markers are reviewed on the input reference and four on an
%   artifact-aware average reference, which is retained in the output.
%
% Outputs (saved in cfg.output_dir):
%   <subject>.mat and .set/.fdt: continuous EEG after interpolation.
%   <subject>_dele.mat: artifact decisions; artout.delepoch contains rejected
%     N2/N3 epoch indices on the original overnight timeline (1-based).
%   <subject>_review.mat: checkpoint for repeating interpolation/export.
%   <subject>_provenance.mat: processing configuration and version information.
%   Rejected epochs remain in the EEG; exclude them during later analysis.

if nargin == 0, cfg = preprocessing_config(); end
if isempty(cfg.review_checkpoint)
    assert(isfile(cfg.eeg_file),...
        'Set cfg.eeg_file to your whole-night EEG MAT file. Missing: %s',cfg.eeg_file);
    assert(isfile(cfg.stage_file),...
        'Set cfg.stage_file to the matching staging MAT file. Missing: %s',cfg.stage_file);
else
    assert(isfile(cfg.review_checkpoint),'Review checkpoint does not exist.');
end
assert(isfolder(cfg.eeglab_root) && isfolder(cfg.cleaner_root),...
    'Set cfg.eeglab_root and cfg.cleaner_root to installed toolbox folders.');
addpath(cfg.eeglab_root); eeglab nogui;
% Add only required subfolders; recursively adding Brainstorm can shadow
% unrelated MATLAB/EEGLAB functions.
addpath(cfg.cleaner_root,fullfile(cfg.cleaner_root,'functions'),...
    fullfile(cfg.cleaner_root,'chanlocs'),fullfile(cfg.cleaner_root,'colormap'),'-begin');
[found,expected_interp]=fileattrib(fullfile(cfg.cleaner_root,'functions','interpEPO.m'));
assert(found,'Configured toolkit does not contain functions/interpEPO.m.');
% fileattrib resolves '..' in the default relative toolbox path, whereas
% WHICH already returns a resolved absolute path. Compare canonical paths.
assert(strcmpi(which('interpEPO'),expected_interp.Name),...
    'Another interpEPO shadows the configured toolkit. Change Current Folder.');
assert(cfg.epoch_seconds == 30 && cfg.target_srate == 125,...
    'This study configuration supports 30-s epochs at 125 Hz.');
assert(~isempty(regexp(cfg.subject,'^sub-[A-Za-z0-9]+$','once')),...
    'cfg.subject must be a safe identifier such as sub-001.');
if ~isfolder(cfg.output_dir), mkdir(cfg.output_dir); end
names = {'_review.mat','.mat','_dele.mat','.set','.fdt','_provenance.mat'};
for k=1:numel(names)
    assert(~isfile(fullfile(cfg.output_dir,[cfg.subject names{k}])),...
        'Output already exists. Choose a new output_dir; no files overwritten.');
end
% The seven non-EEG rows match the locally adapted interpEPO implementation.
removed = [20 29 30 53 54 57 58];
chans_excl = removed; altern_ref = [31 32];
if isempty(cfg.review_checkpoint)
    S=load(cfg.eeg_file,'EEG'); assert(isfield(S,'EEG'),'MAT must contain EEG.');
    EEG=S.EEG;
    assert(size(EEG.data,1)==64 && numel(cfg.channel_labels)==64,...
        'Requires the documented 64-channel montage in the original row order.');
    assert(EEG.trials==1 && ismatrix(EEG.data),'Continuous EEG is required.');
    EEG=eeg_checkset(EEG);
    EEG.chanlocs=readlocs(cfg.channel_location_file);
    assert(numel(EEG.chanlocs)==64,'Location file must contain 64 positions.');
    % Read locations by original row order, then restore the study labels.
    for k=1:64, EEG.chanlocs(k).labels=cfg.channel_labels{k}; end
    T=load(cfg.stage_file,cfg.stage_variable);
    assert(isfield(T,cfg.stage_variable),'Configured staging variable is absent.');
    visnum=double(T.(cfg.stage_variable)(:).');
    assert(all(isfinite(visnum)),'Stages must be finite numeric codes.');
    if strcmpi(cfg.stage_coding,'positive')
        assert(all(ismember(visnum,0:4)),'Unexpected positive stage code.');
        map=[1 -1 -2 -3 0]; visnum=map(visnum+1);
    else
        assert(strcmpi(cfg.stage_coding,'negative'),'Specify positive or negative.');
        assert(all(ismember(visnum,[-3 -2 -1 0 1])),'Unexpected negative stage code.');
    end
    if cfg.apply_lowpass
        assert(EEG.srate/2 > 49.75,'Input Nyquist frequency must exceed 49.75 Hz.');
        F=designfilt('lowpassfir','PassbandFrequency',30,...
            'StopbandFrequency',49.75,'PassbandRipple',0.02,...
            'StopbandAttenuation',60,'SampleRate',EEG.srate,...
            'DesignMethod','kaiser','MinOrder','Even');
        EEG=firfilt(EEG,F.Coefficients);
    end
    if EEG.srate~=cfg.target_srate, EEG=pop_resample(EEG,cfg.target_srate); end
    % The sole high-pass stage: 0.1-Hz passband edge, 0.08-Hz stopband edge.
    % Designing a filter alone does NOT filter EEG: firfilt applies it below.
    H=designfilt('highpassfir','PassbandFrequency',0.1,...
        'StopbandFrequency',0.08,'PassbandRipple',0.05,...
        'StopbandAttenuation',30,'SampleRate',EEG.srate,...
        'DesignMethod','kaiser','MinOrder','Even');
    EEG=firfilt(EEG,H.Coefficients);
    n=floor(EEG.pnts/(cfg.epoch_seconds*EEG.srate));
    % Only a single label for an incomplete final epoch may be discarded.
    assert(numel(visnum)==n || (numel(visnum)==n+1 && ...
        rem(EEG.pnts,cfg.epoch_seconds*EEG.srate)>0),...
        'EEG/staging length mismatch; do not silently truncate or shift labels.');
    original_staging=visnum; visnum=visnum(1:n);
    interest=find(ismember(visnum,[-2 -3]));
    if ~isempty(cfg.manual_good_epochs)
        validateattributes(cfg.manual_good_epochs,{'numeric'},...
            {'vector','integer','>=',1,'<=',n});
        interest=intersect(interest,cfg.manual_good_epochs);
    end
    assert(~isempty(interest),'No eligible N2/N3 epochs.');
    artndxn=false(64,n); artndxn(:,interest)=true; artndxn(chans_excl,:)=false;
    M=compute_marker(EEG,30,interest,artndxn,chans_excl,...
        'L1',0.5,'L2',4.5,'H1',20,'H2',30);
    artndxn=outlier_routine(EEG,M,artndxn,visnum,8,10,8,...
        'scoringlen',30,'stages_of_interest',interest,...
        'chans_excl',chans_excl,'altern_ref',altern_ref);
    clear M
    % Average reference before the second pass; retain this reference in output.
    EEG=prep_avgref(EEG,EEG.srate,1:64,30,artndxn);
    M=compute_marker(EEG,30,interest,artndxn,chans_excl,...
        'L1',0.5,'L2',4.5,'H1',20,'H2',30);
    artndxn=outlier_routine(EEG,M,artndxn,visnum,10,12,10,...
        'scoringlen',30,'stages_of_interest',interest,...
        'chans_excl',chans_excl,'altern_ref',altern_ref);
    clear M
    EEG_review=EEG;
    checkpoint_cfg=cfg;
    save(fullfile(cfg.output_dir,[cfg.subject '_review.mat']),...
        'EEG_review','artndxn','visnum','original_staging','checkpoint_cfg','-v7.3');
else
    % Restore the reviewed EEG and decisions together, preserving the exact
    % reference/filter state. Supply a checkpoint generated by this function.
    C=load(cfg.review_checkpoint,'EEG_review','artndxn','visnum',...
        'original_staging','checkpoint_cfg');
    assert(isfield(C,'checkpoint_cfg'),'Not a wrapper-generated checkpoint.');
    assert(strcmp(C.checkpoint_cfg.subject,cfg.subject),'Checkpoint subject mismatch.');
    assert(isequal(C.checkpoint_cfg.channel_labels,cfg.channel_labels),...
        'Checkpoint montage mismatch.');
    EEG=C.EEG_review; artndxn=C.artndxn; visnum=C.visnum;
    original_staging=C.original_staging;
end
assert(EEG.srate==125 && size(artndxn,1)==64 && ...
    size(artndxn,2)==numel(visnum),'Checkpoint dimensions/rate mismatch.');
assert(all(ismember(artndxn(:),[0 1])),'artndxn must be binary.');
% Explicit epoch duration prevents dependence on a toolbox default.
[EEG0,artout]=interpEPO(EEG,artndxn,visnum,...
    'scoringlen',30,'srate',EEG.srate,'exclChans',[32 54 64]);
artout.delepoch=setdiff(artout.allNREM,artout.cleanNREM);
% Three mutually exclusive categories: retained without interpolation,
% retained with interpolation, and rejected.
artout.retained_interpolated=intersect(artout.cleanNREM,artout.interpNREM);
artout.freeN2N3=setdiff(artout.cleanNREM,artout.retained_interpolated);
artout.cleanrate=[numel(artout.freeN2N3),...
    numel(artout.retained_interpolated),numel(artout.delepoch)]/numel(artout.allNREM);
% interpEPO removes seven rows internally. chansBAD indexes that REDUCED
% montage. Map to original rows before exposing or zeroing these channels.
retained_channels=setdiff(1:64,removed);
artout.chansBAD_original=retained_channels(artout.chansBAD);
artout.chansBAD_original_labels=cfg.channel_labels(artout.chansBAD_original);
artout.channel_index_note='chansBAD: reduced montage; chansBAD_original: original 64 rows';
artout.epoch_seconds=30; artout.srate=EEG0.srate;
if cfg.zero_globally_bad_channels
    EEG0.data(artout.chansBAD_original,:,:)=0;
end
EEG0.etc.artifact_qc=artout;
EEG0=eeg_checkset(EEG0);
% MAT and SET now contain the SAME signal. Both retain rejected time periods.
save(fullfile(cfg.output_dir,[cfg.subject '.mat']),'EEG0','-v7.3');
save(fullfile(cfg.output_dir,[cfg.subject '_dele.mat']),...
    'artout','artndxn','visnum','original_staging','-v7.3');
pop_saveset(EEG0,'filename',[cfg.subject '.set'],'filepath',cfg.output_dir,...
    'savemode','twofiles');
provenance.config=cfg;
provenance.created_at=char(datetime('now','Format','yyyy-MM-dd''T''HH:mm:ss'));
if ~isempty(cfg.review_checkpoint), provenance.checkpoint_config=C.checkpoint_cfg; end
provenance.matlab_version=version;
provenance.interpEPO=which('interpEPO');
provenance.highpass_applied_in_this_wrapper=isempty(cfg.review_checkpoint);
provenance.highpass_passband_hz=0.1;
provenance.highpass_stopband_hz=0.08;
provenance.time_samples_deleted=false;
save(fullfile(cfg.output_dir,[cfg.subject '_provenance.mat']),'provenance');
outputs.output_dir=cfg.output_dir; outputs.artout=artout;
fprintf('%s: %d N2/N3 epochs; %d retained, %d rejected (marked, not deleted).\n',...
    cfg.subject,numel(artout.allNREM),numel(artout.cleanNREM),numel(artout.delepoch));
end
