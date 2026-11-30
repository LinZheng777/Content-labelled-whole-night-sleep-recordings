function run_nrem_rhythms(set_file, staging_file, output_dir, channel)
% Use the EEG and staging pair written by step01_get_NREM_sleep.
if nargin<4, channel='C3'; end
s=load(staging_file,'data2','stage_result','qc');
[~,name]=fileparts(set_file);
assert(strcmp(name,[s.qc.subject '_NREM']), 'Subject mismatch.');
meta = pop_loadset('filename',set_file,'loadmode','info');
assert(isequal(meta.etc.nrem_qc.kept_original_epoch,s.qc.kept_original_epoch) && ...
    strcmp(meta.etc.nrem_qc.source_set,s.qc.source_set), 'Use the matched staging from the same recording.');
paths=struct('prep',output_dir);
step02_so(set_file,paths,s.qc.srate,s.data2,channel);
for rhythm={'fast','slow','theta'}
    step03_spindle(set_file,paths,rhythm{1},s.qc.srate,s.data2,channel);
    for stage={'N2','N3'}
        step04_coupling(set_file,paths,stage{1},rhythm{1},s.stage_result,channel,[]);
    end
end
end
