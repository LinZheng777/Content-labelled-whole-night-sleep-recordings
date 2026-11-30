function M=select_clean_nrem_epochs(stage,artout,n_samples,srate,epoch_seconds,coding)
% Pure selection/mapping logic; no source data are modified.
if nargin<5,epoch_seconds=30;end
if nargin<6,coding='auto';end
stage=double(stage(:));assert(~isempty(stage)&&all(isfinite(stage)),'Invalid staging.');
coding=char(coding);
if strcmp(coding,'auto')
    if any(stage<0),coding='negative';else,coding='positive';end
end
if strcmp(coding,'negative')
    assert(all(ismember(stage,[-3 -2 -1 0 1])),'Unexpected stage encoding.');normal=stage;
elseif strcmp(coding,'positive')
    assert(all(ismember(stage,0:4)),'Unexpected stage encoding.');
    map=[1 -1 -2 -3 0];normal=reshape(map(stage+1),[],1);
else,error('NREM_QC:StageCoding','Use auto, negative or positive.');end
ep=srate*epoch_seconds;assert(ep>=1&&ep==fix(ep),'Noninteger epoch length.');
n_full=floor(n_samples/ep);
assert(numel(stage)>=n_full && numel(stage)<=n_full+1,...
    'NREM_QC:LengthMismatch','Staging/EEG mismatch exceeds a trailing partial/extra epoch.');
assert(isfield(artout,'delepoch')&&isfield(artout,'allNREM'),...
    'NREM_QC:DeleFields','artout must contain delepoch and allNREM.');
all_nrem=find(ismember(normal,[-2 -3]));
a=double(artout.allNREM(:));bad=double(artout.delepoch(:));
assert(all(isfinite(a))&&all(a==fix(a))&&numel(unique(a))==numel(a),'Invalid allNREM.');
assert(all(a>=1)&all(a<=numel(stage)),'QC epoch index exceeds staging length.');
% The historical GUI often dropped the final partial 30-s label before QC.
% Only that unanalysable trailing epoch may differ; COMPLETE epochs must match.
assert(isequal(sort(a(a<=n_full)),all_nrem(all_nrem<=n_full)),...
    'NREM_QC:WrongPair','dele/staging differ inside complete EEG epochs; check participant/night/version.');
assert(all(isfinite(bad))&&all(bad==fix(bad))&&all(ismember(bad,a)),...
    'NREM_QC:BadIndex','delepoch must contain original 1-based NREM epoch indices.');
bad=unique(bad);
if isfield(artout,'cleanNREM')
    assert(isequal(sort(double(artout.cleanNREM(:))),setdiff(a,bad)),...
        'NREM_QC:InconsistentQC','cleanNREM, allNREM and delepoch disagree.');
end
partial=union(all_nrem(all_nrem>n_full),a(a>n_full));
kept=all_nrem(all_nrem<=n_full & ~ismember(all_nrem,bad));
assert(~isempty(kept),'NREM_QC:NoCleanNREM','No complete retained NREM epochs.');
run_start=kept([true;diff(kept)>1]);run_end=kept([diff(kept)>1;true]);
ranges=[(run_start-1)*ep+1,run_end*ep];lengths=ranges(:,2)-ranges(:,1)+1;
output_end=cumsum(lengths);output_start=[1;output_end(1:end-1)+1];
M=struct('stage_coding',coding,'epoch_seconds',epoch_seconds,'srate',srate,...
    'samples_per_epoch',ep,'source_n_samples',n_samples,'source_stage_count',numel(stage),...
    'source_complete_epochs',n_full,'source_trailing_samples',mod(n_samples,ep),...
    'n_nrem_original',numel(all_nrem),'all_nrem_original_epoch',all_nrem,...
    'qc_all_nrem_original_epoch',a,'trailing_stage_qc_difference',setxor(all_nrem,a),...
    'removed_bad_nrem_epoch',bad(bad<=n_full),'all_bad_original_epoch',bad,'partial_nrem_epoch',partial,...
    'kept_original_epoch',kept,'kept_stage_negative',normal(kept),...
    'original_sample_ranges',ranges,'output_sample_ranges',[output_start output_end],...
    'n2_minutes',sum(normal(kept)==-2)*epoch_seconds/60,...
    'n3_minutes',sum(normal(kept)==-3)*epoch_seconds/60);
end
