function run_spatial_so(set_file, matched_staging, output_dir)
% Calculate participant-level N2 and N3 SO participation and propagation.
stage=load(matched_staging,'stage_result','qc');
meta=pop_loadset('filename',set_file,'loadmode','info');
assert(isequal(meta.etc.nrem_qc.kept_original_epoch,stage.qc.kept_original_epoch) && strcmp(meta.etc.nrem_qc.source_set,stage.qc.source_set),'EEG and staging must match.');
paths=struct('prep',output_dir);
[events,~,signal]=detect_and_classify_local_global_so(set_file,paths,stage.stage_result);
compute_so_origins_and_delays_by_stage(set_file,paths,signal,events);
end
