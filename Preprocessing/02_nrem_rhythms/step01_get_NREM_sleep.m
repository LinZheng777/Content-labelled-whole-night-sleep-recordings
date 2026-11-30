function result = step01_get_NREM_sleep(current_file,stage_path,eegsave,dele_path,varargin)
% Extract N2/N3 AFTER excluding original-epoch indices in artout.delepoch.
% EEG and staging are shortened together; originals are never edited.
% Outputs: *_NREM.set/.fdt and *_NREM_staging.mat with boundary/epoch maps.
if nargin<4 || isempty(dele_path)
    error('NREM_QC:MissingDele','A matching dele MAT file is required.');
end
p=inputParser;
addParameter(p,'StageOutputDir',eegsave,@(x)ischar(x)||isstring(x));
addParameter(p,'EpochSeconds',30,@(x)isnumeric(x)&&isscalar(x)&&x>0);
addParameter(p,'StageCoding','auto',@(x)ischar(x)||isstring(x));
parse(p,varargin{:});
stage_dir=char(p.Results.StageOutputDir);
assert(isfile(current_file)&&isfile(stage_path)&&isfile(dele_path),'Input SET, staging or dele file is missing.');
[~,source_name]=fileparts(current_file);
id=regexp(source_name,'^sub-(\d+)(?:_\d+)?$','tokens','once');
assert(~isempty(id),'Expected sub-NNN.set or sub-NNN_00.set.');
for input_file = {stage_path, dele_path}
    [~,stem_input]=fileparts(input_file{1});
    match=regexp(stem_input,'^sub-(\d+)(?:_|$)','tokens','once');
    assert(~isempty(match) && str2double(match{1})==str2double(id{1}), ...
        'NREM_QC:WrongSubject','EEG, staging and artifact filenames must identify the same participant.');
end
subject=sprintf('sub-%03d',str2double(id{1}));stem=[subject '_NREM'];
set_path=fullfile(eegsave,[stem '.set']);fdt_path=fullfile(eegsave,[stem '.fdt']);
stage_output=fullfile(stage_dir,[stem '_staging.mat']);
assert(~isfile(set_path)&&~isfile(fdt_path)&&~isfile(stage_output),...
    'NREM_QC:OutputExists','Outputs exist; choose a new output folder.');
S=load(stage_path);
if isfield(S,'data2'),stage=S.data2;
elseif isfield(S,'stage_result'),stage=S.stage_result;
else,error('NREM_QC:StageVariable','Staging must contain data2 or stage_result.');end
D=load(dele_path,'artout');assert(isfield(D,'artout'),'Missing artout.');
EEG=pop_loadset('filename',current_file);
assert(EEG.trials==1 && size(EEG.data,2)==EEG.pnts,'Expected continuous EEG.');
M=select_clean_nrem_epochs(stage,D.artout,EEG.pnts,EEG.srate,...
    p.Results.EpochSeconds,p.Results.StageCoding);
qc=M;qc.source_set=char(current_file);qc.source_stage=char(stage_path);
qc.source_dele=char(dele_path);qc.subject=subject;qc.created=datestr(now,30);
qc.source_set_info=source_info(current_file);qc.source_stage_info=source_info(stage_path);
qc.source_dele_info=source_info(dele_path);
for name={'data1','data2','timesSec'}
    if isfield(EEG,name{1}),EEG=rmfield(EEG,name{1});end
end

% Select whole contiguous ORIGINAL runs; EEGLAB inserts boundary events.
EEG=pop_select(EEG,'point',M.original_sample_ranges);
assert(EEG.pnts==numel(M.kept_original_epoch)*M.samples_per_epoch,'Unexpected sample count.');
EEG.setname=stem;EEG.xmin=0;EEG.xmax=(EEG.pnts-1)/EEG.srate;
EEG.times=(0:EEG.pnts-1)/EEG.srate*1000;EEG.etc.nrem_qc=qc;
EEG=eeg_checkset(EEG);
if ~isfolder(eegsave),mkdir(eegsave);end
if ~isfolder(stage_dir),mkdir(stage_dir);end
EEG=pop_saveset(EEG,'filename',[stem '.set'],'filepath',eegsave,'savemode','twofiles');
% Explicit encodings: negative data2 for step02/03; positive stage_result.
data2=M.kept_stage_negative(:)';stage_result=-data2;stage_original=stage;
original_epoch_index_1based=M.kept_original_epoch;
removed_bad_epoch_1based=M.removed_bad_nrem_epoch;
qc.output_set=set_path;qc.output_stage=stage_output;
save(stage_output,'data2','stage_result','stage_original','original_epoch_index_1based',...
    'removed_bad_epoch_1based','qc','-v7.3');
result=struct('subject',subject,'source_set',char(current_file),'source_stage',char(stage_path),...
    'source_dele',char(dele_path),'output_set',set_path,'output_stage',stage_output,...
    'n_nrem_before',M.n_nrem_original,'n_bad_removed',numel(M.removed_bad_nrem_epoch),...
    'n_partial_excluded',numel(M.partial_nrem_epoch),'n_retained',numel(M.kept_original_epoch),...
    'n2_minutes',M.n2_minutes,'n3_minutes',M.n3_minutes,'status','completed','message','');
fprintf('%s: NREM %d -> %d; removed bad=%d, partial=%d; N2=%.1f min, N3=%.1f min\n',...
    subject,result.n_nrem_before,result.n_retained,result.n_bad_removed,result.n_partial_excluded,...
    result.n2_minutes,result.n3_minutes);
end

function info=source_info(path)
d=dir(path);assert(numel(d)==1,'Cannot inspect input file.');
info=struct('bytes',d.bytes,'datenum',d.datenum);
end
