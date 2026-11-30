function step05_add_marker(current_file,path_all,coupling_type,spindle_type,epoch_types,channels) 

% Usage: this function aim to add marks to the NREM data, after calculating
% the coupling results, we get all the timepoint we needed, so we addmark
% to SO trough and spindle peak amplitude to next extract the epoch
%                                                                                                             
%    
% Inputs:
% 'current_file' [string] full path of EEG data 
%
% 'inputfolder' [string] the filepath of current subject, generated from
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
% 'epoch_types' [cell]  a cell saved epoch information, the epoch_types
% were defined in function analysis_bash
%
%channels [str or cell] the channel you want to analyse, such as 'C3' or 
% {'C3', 'Fz'}
%
% Outputs: the outputs of the function are .set files, one is NREM file 
% including marks below, another is file epoched by SO trough, and seveal 
% csv files including all data epoched by SO trough.

            % load NREM data and coupling_all data
    
            [in_subF,sub] =fileparts(current_file);
            
            so_folder =fullfile(path_all.prep,sub); 
            if ~ exist(so_folder,'dir')
                mkdir(so_folder)
            end
            
            outputfolder = fullfile(path_all.prep,sub);


            temp_name = split(current_file,'\');
            EEG  = pop_loadset('filename',temp_name{end},'filepath',in_subF);
            chans = {EEG.chanlocs.labels};


            coupling_all = load(fullfile(outputfolder, sprintf('%s_%s_%s.mat',sub,spindle_type,coupling_type)));  coupling_all=coupling_all.coupling_all;
          
            % select the channels, begin add marks
            if ischar(channels)
                current_channel  = find(strcmp(chans , channels));
            elseif  iscell(channels)
                [~, current_channel] = ismember(channels, chans);
            end
    
            for chan_i = current_channel
                chan=chans{chan_i};
                fprintf(['now compute ', chans{chan_i},' step05...'])
                outputsubfolder = fullfile(outputfolder,chans{chan_i});
                if ~exist(outputsubfolder)
                    mkdir(outputsubfolder)
                end 

                SO_trough = struct();
                for i =1:coupling_all.(chan).so.count
                    SO_trough(i).type = 'SO_trough';
                    SO_trough(i).latency = coupling_all.(chan).so.minIdx(i);
                    SO_trough(i).duration = [];
                end 
                
                SO_peak = struct();
                for i =1:coupling_all.(chan).so.count
                    SO_peak(i).type = 'SO_peak';
                    SO_peak(i).latency = coupling_all.(chan).so.maxIdx(i);
                    SO_peak(i).duration = [];
                end 
                
                sp_peak = struct();
                for i =1:coupling_all.(chan).sp.count
                    sp_peak(i).type = 'sp_peak';
                    sp_peak(i).latency = coupling_all.(chan).sp.ampInd(i);
                    sp_peak(i).duration = [];
                end 
    
                coupling_SOtrough = struct();
                for i =1:coupling_all.(chan).count
                    coupling_SOtrough(i).type = 'coupling_SOtrough';
                    coupling_SOtrough(i).latency = coupling_all.(chan).so.minIdx(coupling_all.(chan).so_index(i));
                    coupling_SOtrough(i).duration = [];
                end 
                    
                coupling_SOpeak = struct();
                for i =1:coupling_all.(chan).count
                    coupling_SOpeak(i).type = 'coupling_SOpeak';
                    coupling_SOpeak(i).latency = coupling_all.(chan).so.maxIdx(coupling_all.(chan).so_index(i));
                    coupling_SOpeak(i).duration = [];
                end
                
                coupling_sppeak = struct();
                for i =1:coupling_all.(chan).count
                    coupling_sppeak(i).type = 'coupling_sppeak';
                    coupling_sppeak(i).latency = coupling_all.(chan).sp.ampInd(coupling_all.(chan).sp_index(i));
                    coupling_sppeak(i).duration = [];
                end
                               
                temp_EEG = EEG;
                temp_EEG.event =  cat(2,SO_peak,SO_trough,sp_peak,coupling_SOpeak,coupling_sppeak,coupling_SOtrough);%, event_new
                temp_EEG = pop_select( temp_EEG, 'channel', chans(chan_i));
                % save SO results
                for i_epoch = 1:numel(epoch_types)
                    epoch_type = epoch_types{i_epoch};                    
                    temp_data = epoch_split(temp_EEG,spindle_type,epoch_type,chans{chan_i});
                    if ~contains(epoch_type,'SO')
                        data_wave = temp_data{1};
                        data_SO = temp_data{2};
                        writematrix(data_wave,sprintf( '%s%s%s_epoch_%s_%s_%s_wave.csv',outputsubfolder,filesep,sub, spindle_type, coupling_type,epoch_type)); 
                        writematrix(data_SO,sprintf( '%s%s%s_epoch_%s_%s_%s_SO.csv',outputsubfolder,filesep,sub, spindle_type, coupling_type,epoch_type)); 
                    else
                        writematrix(temp_data,sprintf( '%s%s%s_epoch_%s_%s_%s_SO.csv',outputsubfolder,filesep,sub, spindle_type, coupling_type,epoch_type));        
                    end 
                              
                end  
%                 
                % save set file of all marks
                 pop_saveset(temp_EEG,sprintf( '%s_addmarker_%s_%s.set',sub, spindle_type, coupling_type),outputsubfolder,'version','7.3')
                
               
                % save set file epoched by SO trough
                 temp_EEG_epoch = pop_epoch( temp_EEG, {  'SO_trough'  }, [-4  4]);
                 pop_saveset(temp_EEG_epoch,sprintf('%s_SOtrough_%s_%s.set',sub,spindle_type,coupling_type),outputsubfolder,'version','7.3')
            end 

end 
    

