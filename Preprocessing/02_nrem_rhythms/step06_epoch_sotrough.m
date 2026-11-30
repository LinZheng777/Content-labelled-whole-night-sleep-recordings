function step06_epoch_sotrough(file_name,path_all,coupling_type,spindle_type)

% Usage: this function aim to select the marks of the NREM data, after
% extract epoch in function step05, we get marked NREM data, then we epoch
% them through SO trough to TF analysis.
%                                                                                                              
% Inputs:
% 'file_name' [string] the number (string format, e.g., '10') of current subject, generated from
% function analysis_bash
%
% 'path_all' [struct] including the path to save results, generated from
% function analysis_bash
%
% 'coupling_type' [string] means current coupling type (N2,N3 or N2N3),
% defined in script pipline, means spindles couped SO in which stage
%
% 'spindle_type' [string] means current spindle type (fast,slow or theta),
% defined in script pipline
%
%
% Outputs: the outputs of the function is .mat file 'epoch', including including raw, so,
% sp, sppeak, raw is the raw data no filtering, so is the data filter
% 0.5-1.25HZ, sp is filted by 12-16HZ, sppeak in the index of sp peak

    % define the path, and according the 
    Dir_path = fullfile(path_all.prep,file_name);
    sub_dir = get_subfolders(Dir_path);
    for h = 1:length(sub_dir)

    file_names = get_allfiles(sub_dir{h},sprintf('_addmarker_%s_%s.set',spindle_type, coupling_type));
    for file_i =1:numel(file_names)
    
    [~,label, ~] =fileparts(fileparts(file_names{file_i}));
    outputsubfolder=fullfile(path_all.prep,[file_name,'/',label]);


    EEG = pop_loadset(file_names{file_i});
    % filter 
    EEG_sp = pop_eegfiltnew(EEG, 'hicutoff',16,'plotfreqz',0);
    EEG_sp = pop_eegfiltnew(EEG_sp, 'locutoff',12,'plotfreqz',0);
    EEG_so = pop_eegfiltnew(EEG, 'hicutoff',1.25,'plotfreqz',0);
    EEG_so = pop_eegfiltnew(EEG_so, 'locutoff',0.5,'plotfreqz',0);


    % EEG.data = detrend(EEG.data')';
    load(fullfile(Dir_path, sprintf('%s_%s_%s.mat',file_name , spindle_type, coupling_type) ));


    EEG_epoch = pop_epoch( EEG, {  'coupling_SOtrough'  }, [-4   4], 'newname', 'SO_trough_epoch', 'epochinfo', 'yes');
    EEG_sp_epoch = pop_epoch( EEG_sp, {  'coupling_SOtrough'  }, [-3   3], 'newname', 'SO_trough_epoch', 'epochinfo', 'yes');
    EEG_so_epoch = pop_epoch( EEG_so, {  'coupling_SOtrough'  }, [-3   3], 'newname', 'SO_trough_epoch', 'epochinfo', 'yes');

    sr=EEG_sp.srate;
    index_epoch_sp = [];
    index_epoch_sp_st = [];
    aa_a=[];
    for i =1:coupling_all.(label).count
        index_so  = coupling_all.(label).so.minIdx(coupling_all.(label).so_index(i));

        index_sp  = coupling_all.(label).sp.ampInd(coupling_all.(label).sp_index(i));
        index_sp_st = coupling_all.(label).sp.startSample(coupling_all.(label).sp_index(i));

        index_epoch_sp = [index_epoch_sp,index_sp-index_so];
        index_epoch_sp_st = [index_epoch_sp_st,index_sp_st-(index_so-3*sr)+1];

    end 

    epoch.raw = EEG_epoch; 
    epoch.sp = EEG_sp_epoch;
    epoch.so = EEG_so_epoch;
    epoch.sp_peak =index_epoch_sp; 
    save(fullfile(outputsubfolder,sprintf('epoch_%s_%s.mat',spindle_type,coupling_type )),"epoch",'-v7.3')
    end 
    end
    % clearvars -except inputfolder subfolder  file_i id_dirs all_folders coupling_type spindle_type inputfolder_all L spindle_types
end 
