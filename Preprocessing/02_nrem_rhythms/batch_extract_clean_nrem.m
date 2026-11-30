function report=batch_extract_clean_nrem(cfg)
% Batch by night/cohort; _00 is authoritative if present.
if ~isfolder(cfg.output_root),mkdir(cfg.output_root);end
report=struct('night',{},'cohort',{},'subject',{},'source_set',{},'source_stage',{},...
    'source_dele',{},'output_set',{},'output_stage',{},'n_nrem_before',{},'n_bad_removed',{},...
    'n_partial_excluded',{},'n_retained',{},'n2_minutes',{},'n3_minutes',{},'status',{},'message',{});
for ni=1:numel(cfg.nights)
    night=cfg.nights{ni};
    for ci=1:numel(cfg.cohorts)
        cohort=cfg.cohorts{ci};raw_dir=fullfile(cfg.input_root,night,cohort);
        stage_dir=fullfile(cfg.input_root,night,[cohort '_stage_new']);
        if strcmp(night,'first_night'),suffix='_dele';else,suffix='_dele_file';end
        dele_dir=fullfile(cfg.input_root,night,[cohort suffix]);
        assert(isfolder(raw_dir)&&isfolder(stage_dir)&&isfolder(dele_dir),...
            'Missing raw/staging/dele folder for %s/%s.',night,cohort);
        files=dir(fullfile(raw_dir,'*.set'));ids=[];
        for k=1:numel(files)
            token=regexp(files(k).name,'^sub-(\d+)(?:_\d+)?\.set$','tokens','once');
            if ~isempty(token),ids(end+1)=str2double(token{1});end %#ok<AGROW>
        end
        ids=unique(ids);
        if ~isempty(cfg.subjects),ids=intersect(ids,cellfun(@str2double,cfg.subjects));end
        ids=ids(:)';
        eeg_dir=fullfile(cfg.output_root,night,cohort,'eeg');
        out_stage_dir=fullfile(cfg.output_root,night,cohort,'staging');
        for id=ids
            subject=sprintf('sub-%03d',id);
            r=struct('night',night,'cohort',cohort,'subject',subject,'source_set','','source_stage','',...
                'source_dele','','output_set','','output_stage','','n_nrem_before',NaN,...
                'n_bad_removed',NaN,'n_partial_excluded',NaN,'n_retained',NaN,...
                'n2_minutes',NaN,'n3_minutes',NaN,'status','failed','message','');
            try
                r.source_set=choose_file(raw_dir,id,'set');
                r.source_stage=choose_file(stage_dir,id,'stage');r.source_dele=choose_file(dele_dir,id,'dele');
                r.output_set=fullfile(eeg_dir,[subject '_NREM.set']);
                r.output_stage=fullfile(out_stage_dir,[subject '_NREM_staging.mat']);
                if isfield(cfg,'dry_run') && cfg.dry_run
                    meta=load(r.source_set,'-mat','pnts','srate');S=load(r.source_stage);D=load(r.source_dele,'artout');
                    if isfield(S,'data2'),stage=S.data2;else,stage=S.stage_result;end
                    M=select_clean_nrem_epochs(stage,D.artout,meta.pnts,meta.srate);
                    r.n_nrem_before=M.n_nrem_original;r.n_bad_removed=numel(M.removed_bad_nrem_epoch);
                    r.n_partial_excluded=numel(M.partial_nrem_epoch);r.n_retained=numel(M.kept_original_epoch);
                    r.n2_minutes=M.n2_minutes;r.n3_minutes=M.n3_minutes;
                    r.status='validated';r.message='Read-only pairing/epoch-index validation; no EEG written.';
                elseif cfg.skip_existing && isfile(r.output_set) && isfile(r.output_stage)
                    old=load(r.output_stage,'qc');
                    assert(isfield(old,'qc')&&same_input(old.qc,'source_set',r.source_set)&&...
                        same_input(old.qc,'source_stage',r.source_stage)&&same_input(old.qc,'source_dele',r.source_dele),...
                        'Existing output provenance differs; use a new output folder.');
                    assert(isfile(fullfile(eeg_dir,[subject '_NREM.fdt'])),'Existing output FDT is missing.');
                    r.n_nrem_before=old.qc.n_nrem_original;r.n_bad_removed=numel(old.qc.removed_bad_nrem_epoch);
                    r.n_partial_excluded=numel(old.qc.partial_nrem_epoch);r.n_retained=numel(old.qc.kept_original_epoch);
                    r.n2_minutes=old.qc.n2_minutes;r.n3_minutes=old.qc.n3_minutes;
                    r.status='skipped';r.message='Existing output has matching input identity/metadata.';
                else
                    result=step01_get_NREM_sleep(r.source_set,r.source_stage,eeg_dir,r.source_dele,...
                        'StageOutputDir',out_stage_dir);
                    names=fieldnames(result);
                    for z=1:numel(names),r.(names{z})=result.(names{z});end
                end
            catch ME
                r.status='failed';r.message=getReport(ME,'extended','hyperlinks','off');
                warning('NREM_QC:SubjectFailed','%s/%s/%s: %s',night,cohort,subject,ME.message);
            end
            report(end+1)=r; %#ok<AGROW>
            save(fullfile(cfg.output_root,'batch_report.mat'),'report','cfg','-v7.3');
            fid=fopen(fullfile(cfg.output_root,'batch_report.json'),'w','n','UTF-8');
            assert(fid~=-1,'Cannot write batch report.');fprintf(fid,'%s',jsonencode(report));fclose(fid);
        end
    end
end
end

function path=choose_file(folder,id,kind)
if strcmp(kind,'set'),ext='set';else,ext='mat';end
files=dir(fullfile(folder,['*.' ext]));hits={};rank=[];
for k=1:numel(files)
    name=files(k).name;
    if strcmp(kind,'dele')
        token=regexp(name,'^sub-(\d+)(?:_dele(?:_(\d+))?|_(\d+)_dele)\.mat$','tokens','once');
    else,token=regexp(name,['^sub-(\d+)(?:_(\d+))?\.' ext '$'],'tokens','once');end
    if isempty(token)||str2double(token{1})~=id,continue;end
    if ~isempty(regexp(name,'(?:_00(?:_dele)?|_dele_00)\.(?:mat|set)$','once')),value=1;
    elseif (strcmp(kind,'dele')&&~isempty(regexp(name,'^sub-\d+_dele\.mat$','once'))) ||...
            (~strcmp(kind,'dele')&&~isempty(regexp(name,['^sub-\d+\.' ext '$'],'once'))),value=2;
    else,value=3;end
    hits{end+1}=fullfile(folder,name);rank(end+1)=value; %#ok<AGROW>
end
assert(~isempty(hits),'NREM_QC:MissingMatch','No matching %s file for sub-%03d in %s.',kind,id,folder);
best=find(rank==min(rank));
assert(numel(best)==1 && min(rank)<3,'NREM_QC:AmbiguousMatch',...
    'Ambiguous/unsupported versions for sub-%03d (%s).',id,kind);
path=hits{best};
end

function yes=same_input(qc,field,path)
yes=false;
if ~isfield(qc,field),return;end
[a,old]=fileattrib(qc.(field));[b,new]=fileattrib(path);
if ~(a&&b&&strcmpi(old.Name,new.Name)),return;end
key=[field '_info'];
if ~isfield(qc,key),return;end
d=dir(path);stored=qc.(key);
yes=numel(d)==1&&stored.bytes==d.bytes&&abs(stored.datenum-d.datenum)<1e-9;
end
