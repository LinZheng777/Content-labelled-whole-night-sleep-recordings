function step04_coupling(current_file,path_all,coupling_type,spindle_type,stage,channels,L)

% Usage: this function aim to processing the Phase Amplitude Coupling (PAC) of SOs and pindles (fast spindles, 
% slow spindles and theta spindles). We defined the PAC as spindles peak amplitudes in SO duration. Finally, 
% we get each coupling counts, peak amplitudes and phase during NREM sleep.
%
% Inputs:
% 'current_file' [string] full path of EEG data 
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
% stage [matrix] the stage result, format is [0,1,0,0,0,1,1,2,2,2,2,2,3,3]
%
% channels [str or cell] the channel you want to analyse, such as 'C3' or 
% {'C3', 'Fz'}
%
% 'L' [log] log files, created by log4matlab function, save the warning and
% error information during precessing, defined in script pipline
%
% Outputs: the output of the function is struct couplingAll, including
% seveal mat, such as fast_N2, slow_N3, theta_N2N3 and csv file including average data.

% define coupling_count save results
    coupling_count=cell(0,13);

   
        % load the NREM data, the soAll and spindleAll only marked the
        % timpoint, so we need to load raw data
        %                      
                [~,sub] = fileparts(current_file);  % the num of current subject
        
                so_folder =fullfile(path_all.prep,sub); 
                if ~ exist(so_folder,'dir')
                    mkdir(so_folder)
                end


           
                
                coulping_folder = fullfile(path_all.prep,sub);
               
                cfg            = [];
                cfg.dataset    = current_file; % path!
                cfg.continuous = 'yes';
                cfg.channel    = {'all'};
                data           = ft_preprocessing(cfg);
                % load SO files, generated from step02
                load(sprintf('%s%s%s_so.mat',fullfile(path_all.prep,sub),filesep,sub));

                % load Spindle files, generated from step03
                if isequal(spindle_type,'slow')
                  load(sprintf('%s%s%s_slowspindle.mat',fullfile(path_all.prep,sub),filesep,sub));
                elseif isequal(spindle_type,'fast')
                  load(sprintf('%s%s%s_fastspindle.mat',fullfile(path_all.prep,sub),filesep,sub));
                elseif isequal(spindle_type,'theta')
                  load(sprintf('%s%s%s_thetaspindle.mat',fullfile(path_all.prep,sub),filesep,sub));
                else
                    error('please define the spindle_type, which is fast or slow.')
                end 
                NREM = stage((stage == 2|stage == 3));
                % data parameter

                chans = data.label;


                if ischar(channels)
                    current_channel  = find(strcmp(chans , channels));
                elseif  iscell(channels)
                    [~, current_channel] = ismember(channels, chans);
                end
        
                for chan_i = current_channel % choose channel needed. Note, the calculation is so large, so only select seveal inportant channels
                    fprintf(['now compute ', chans{chan_i},' coupling...'])
                    channel_index= find(cellfun(@(x)isequal(x,chans{chan_i}),chans));
                    chan =chans{chan_i};
                    assert(chan_i ==channel_index)

                    %% get coupling, save the coupling results to couping struct
                    soC3 = soAll(channel_index);
                    spC3 = spindleAll(channel_index);
                    sostages = soAll(channel_index).Stage;
                    soC3all = struct;
                    spstages = spindleAll(channel_index).Stage;
                    spC3all = struct;

                    if isequal(coupling_type,'N2N3')
                        so_index = (cellfun(@(x)isequal(x,'NREM3'),sostages)) | (cellfun(@(x)isequal(x,'NREM2'),sostages)) ;
                        sp_index = (cellfun(@(x)isequal(x,'NREM3'),spstages))| (cellfun(@(x)isequal(x,'NREM2'),spstages));
                        stages= [2,3];
                    elseif isequal(coupling_type,'N2')    
                        so_index = (cellfun(@(x)isequal(x,'NREM2'),sostages)) ;
                        sp_index = (cellfun(@(x)isequal(x,'NREM2'),spstages));
                        stages=[2];
                    elseif isequal(coupling_type,'N3')    
                        so_index = (cellfun(@(x)isequal(x,'NREM3'),sostages)) ;
                        sp_index = (cellfun(@(x)isequal(x,'NREM3'),spstages));
                        stages=[3];
                    end   

                    soC3all.label       = chans{channel_index};                            % Channel label
                    soC3all.count       = sum(so_index);                              % Number of SO
                    soC3all.stageSleep  = sum(ismember(NREM,stages)) * 30 /60;            % Length of sleep             
                    soC3all.startSample = soAll(channel_index).startSample(so_index);      % Start of SO (sample)
                    soC3all.endSample   = soAll(channel_index).endSample(so_index);        % End of SO (sample)
                    soC3all.minIdx      = soAll(channel_index).minIdx(so_index);           % Index at minimum (sample)
                    soC3all.maxIdx      = soAll(channel_index).maxIdx(so_index);           % Index at maximum (sample)
                    soC3all.duration    = soAll(channel_index).duration(so_index);         % Duration of SO (seconds)
                    soC3all.tpAmp       = soAll(channel_index).tpAmp(so_index);            % SO trough-to-peak amplitude (uV)
                    soC3all.negPeak     = soAll(channel_index).negPeak(so_index);          % SO minimum negative trough (uV)
                    soC3all.posPeak     = soAll(channel_index).posPeak(so_index);          % SO maximum positive peak (uV)
                    soC3all.stage       =  soAll(channel_index).Stage(so_index);
                    soC3all.phase       =  soAll(channel_index).phase(so_index);



                    spC3all.label       = chans{channel_index};                                % Channel label
                    spC3all.count       = sum(sp_index);                                % Number of spindle
                    spC3all.stageSleep    =    soC3all.stageSleep  ;       % Length of sleep    
                    spC3all.startSample = spindleAll(channel_index).startSample(sp_index);   % Start of spindle (>75% amplitude and time for 0.5-3)
                    spC3all.endSample   = spindleAll(channel_index).endSample(sp_index);   % End of spindle (>75% amplitude and time for 0.5-3)
                    spC3all.duration    = spindleAll(channel_index).duration(sp_index);   % Duration of spindle (>75% amplitude and time for 0.5-3)
                    spC3all.amp         = spindleAll(channel_index).amp(sp_index);   % max Amplitude in event (with moving average)
                    spC3all.ampInd      = spindleAll(channel_index).ampInd(sp_index);   % index of max Amplitude
                    spC3all.startA      = spindleAll(channel_index).startA(sp_index);   % [index of max Amplitude] -extract
                    spC3all.endA        = spindleAll(channel_index).endA(sp_index);   % [index of max Amplitude] +extract
                    spC3all.phase       = spindleAll(channel_index).phase(sp_index);


                    coupling_all.(chan).count = 0;
                    coupling_all.(chan).so_index = [];
                    coupling_all.(chan).sp_index = [];
                    coupling_all.(chan).intersections = [];
                    coupling_all.(chan).so = soC3all;
                    coupling_all.(chan).sp = spC3all;
                    coupling_all.(chan).label = chan;
                    for i =1:numel(spC3all.ampInd)
                        for j = 1:numel(soC3all.startSample)
                            if ~isnan(discretize(spC3all.ampInd(i),[soC3all.startSample(j) soC3all.endSample(j)]))
                                coupling_all.(chan).label = soC3all.label;                   % the channel name                                   
                                coupling_all.(chan).count = coupling_all.(chan).count+1;            % the total count
                                coupling_all.(chan).so = soC3all;                            % the origin SO
                                coupling_all.(chan).sp = spC3all;                            % the origin sp
                                coupling_all.(chan).so_index = [coupling_all.(chan).so_index j];    % the intersection index of so
                                coupling_all.(chan).sp_index = [coupling_all.(chan).sp_index i];    % the intersection index of sp
                                coupling_all.(chan).intersections = [coupling_all.(chan).intersections {intersect(spC3all.startSample(i):spC3all.endSample(i),soC3all.startSample(j):soC3all.endSample(j))}]; % the intersection pnts of data
                            end 
                        end 
                    end 

                    try
                        coupling_count(end+1,1) =  {sub} ;
                        coupling_count(end,2) = {coupling_all.(chan).count} ;
                        coupling_count(end,3) = {coupling_all.(chan).so.count};
                        coupling_count(end,4) = {mean(coupling_all.(chan).so.negPeak)};
                        coupling_count(end,5) = {mean(coupling_all.(chan).so.tpAmp)};
                        coupling_count(end,6) = {coupling_all.(chan).sp.count};
                        coupling_count(end,7) = {mean(coupling_all.(chan).sp.amp)};
                        coupling_count(end,8) = {coupling_all.(chan).so.stageSleep};
                        coupling_count(end,9) = {coupling_all.(chan).count/coupling_all.(chan).so.stageSleep};
                        coupling_count(end,10) = {coupling_all.(chan).so.count/coupling_all.(chan).so.stageSleep};
                        coupling_count(end,11) = {coupling_all.(chan).sp.count/coupling_all.(chan).sp.stageSleep};

                        group_temp = split(sub,'-');
                        coupling_count(end,12) = {group_temp{1}};
                        coupling_count(end,13) = chans(chan_i);
                    catch exception
                        rethrow(exception);
                    end 

                end             
                % save the coupling variable to mat, saved coupling
                % information of selected channels
                save(fullfile(coulping_folder,sprintf('%s_%s_%s.mat',sub,spindle_type,coupling_type)),'coupling_all');
                % the file including the average coupling results as follow
                valid_ind = ~cellfun(@isempty,coupling_count(:,3));
                fin_file = cell2table(coupling_count(valid_ind,:));
                fin_file.Properties.VariableNames={'ID', 'Coupling', 'SO','SOnegPeak','SOpos-neg' , ...
                'spindle','sp_Peak','time','coupleFreq','soFreq','spFreq', 'group','label'};

                analysis_file =fullfile(coulping_folder,sprintf('coupling_%s_%s.csv', spindle_type ,coupling_type));
                writetable(fin_file,analysis_file);

end
