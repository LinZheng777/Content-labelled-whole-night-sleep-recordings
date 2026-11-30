function step02_so(current_file,path_all,sample_rate,stage,channels)

% Usage: this function aim to processing the slow oscillation, get each SO
% counts, peak amplitudes, duration, phase during NREM sleep
%
% Inputs:
% 'current_file' [string] full path of EEG data 
%
%
% 'path_all' [struct] including the path to save results, generated from
% function analysis_bash
%
% 'sample_rate' [int] sample rate of the input data, defined in function 
% analysis_bash
%
% stage [matrix] the stage result, format is [0,1,0,0,0,1,1,2,2,2,2,2,3,3]
%
% channels [str or cell] the channel you want to analyse, such as 'C3' or 
% {'C3', 'Fz'}
%
% Outputs: the output of the function is struct soAll, including SO
% counts, peak amplitudes, duration, phase of input NREM data.
%% preprocessing the NREM data, based on fieldtrip
   

        [~,sub] = fileparts(current_file);  % the num of current subject

        so_folder =fullfile(path_all.prep,sub); 
        if ~ exist(so_folder,'dir')
            mkdir(so_folder)
        end


        cfg            = [];
        cfg.dataset    = current_file; % path!
        cfg.continuous = 'yes';
        cfg.channel    = {'all'};
        data           = ft_preprocessing(cfg);

        % high pass and low pass
        cfg = [];
        cfg.continuous = 'yes';
        cfg.channel    = 'all';
        cfg.hpfilter= 'yes';
        cfg.hpfreq = 0.16;
        cfg.hpfilttype = 'but'; cfg.hpfiltord = 2; cfg.hpfiltdir = 'twopass';
        cfg.lpfilter= 'yes';
        cfg.lpfreq = 1.25;
        cfg.lpfilttype = 'but'; cfg.lpfiltord = 2; cfg.lpfiltdir = 'twopass';
        [data_lphp,analytic,ranges] = filter_qc_runs(data,cfg,current_file,stage,sample_rate);
%% setup parameter
        
        %durCrit =Duration criteria for candidates to be considered as slow waves (seconds). 
        % Default = [0.8 2]
        %ampCrit =Events with the X percent largest amplitude to be considered as slow waves 
        % Default = 25(>= 75% percentile)

        durCrit = [0.8 2]; 
        ampCrit = 25; 
        
        chans = data.label;
        nChannels = size(data.trial{1}, 1);
        srate = data.fsample;
        if ischar(channels)
            current_channel  = find(strcmp(chans , channels));
        elseif  iscell(channels)
            [~, current_channel] = ismember(channels, chans);
        end

        assert(~isempty(current_channel) && all(current_channel>0), 'Missing requested EEG channel.');
        for chan_i = current_channel % defined the channels we wanted
            
            tic
            msg = ['Working on Channel ',chans{chan_i}, '...'];
            fprintf(msg); % Write new msg
            
            currentData = data_lphp.trial{1}(chan_i,:);
            
            hilData = analytic(chan_i,:);
            angleData = angle(hilData);            
            s         = diff(sign(currentData));
            
   

            %% if currentData some point = 0, search all transition and define the 25% highest as SOs
            %  test: 
            % sign(currentData)= [1,1,1,1,0,-1,-1,-1,1,1,1,-1,-1,-1,0,-1,-1,-1,1,1,1,0,1,1,0,0,0,-1,-1,-1,0]
            %        s=[0 0 0 -1 -1 0 0 2 0 0 -2 0 0 1 -1 0 0 2 0 0 -1 1 0 -1 0 0 -1 0 0 1];
            % result   [0,0,0,0, -1,0,0,2,0,0,-2,0,0,0,0,0,0, 2,0,0, 0,0,0, 0,0,0,-1,0,0,0]
            if ismember(1,abs(s))
                last=0;
                for i=1:length(s) % traversal
                    if s(i)~=0
                        now=s(i);
                        if (abs(s(i))~=2)&&(s(i)~=last)
                            s(i)=NaN;
                        end
                        last=now;
                    end
                end
                s=fillmissing(s,'constant',0);  
                msgs = ['Find zero point on Channel ',chans{chan_i}, '...'];
                fprintf(msgs); % Write new msg
            end
        
            downIdx   = find(s < 0);     % positive to negative (last positive one)
            upIdx     = find(s > 0) + 1; % negative to positive (first positive one)
           
            
            t = diff(downIdx) / srate;
            event = find(t >= durCrit(1) & t <= durCrit(2));
            for boundary = ranges(1:end-1,2)'
                event = event(downIdx(event) <= boundary & downIdx(event+1) < boundary | downIdx(event) > boundary+1);
            end
            if ~isempty(event)
                %% Get properties for all candidate SOs
                
                for i = 1:length(event)
                    
                    [x(i),ix(i)]         = min(currentData(1,downIdx(event(i)):downIdx(event(i)+1)));              % negative peak amplitudes
                    [y(i),iy(i)]         = max(currentData(1,downIdx(event(i)):downIdx(event(i)+1)));              % positive peak amplitudes
                    tp(i)                = abs(y(i))+abs(x(i));                                                    % trough to peak amplitude
                    dur(i)               = t(event(i));                                                            % duration of SO in seconds
                    minIdx(i)            = ix(i) + downIdx(event(i)) -1;                                           % index [in samples] of SO min
                    maxIdx(i)            = iy(i) + downIdx(event(i)) -1;                                           % index [in samples] of SO max
                    data_phase(i)        = {angleData(downIdx(event(i)):downIdx(event(i)+1))};                   % phase infomation
                    
                end
                
                %% Store SO parameters in a struct
                
                soAll(chan_i).label       = chans{chan_i};                     % Channel label
                soAll(chan_i).count       = length(downIdx(event));            % Number of SO
                soAll(chan_i).minSleep    = size(data.trial{1},2)/(srate*60);           % Length of sleep
                soAll(chan_i).startSample = downIdx(event);                    % Start of SO (sample)
                soAll(chan_i).endSample   = downIdx(event + 1);                % End of SO (sample)
                soAll(chan_i).minIdx      = minIdx;                            % Index at minimum (sample)
                soAll(chan_i).maxIdx      = maxIdx;                            % Index at maximum (sample)
                soAll(chan_i).duration    = dur;                               % Duration of SO (seconds)
                soAll(chan_i).tpAmp       = tp;                                % SO trough-to-peak amplitude (uV)
                soAll(chan_i).negPeak     = x;                                 % SO minimum negative trough (uV)
                soAll(chan_i).posPeak     = y;                                 % SO maximum positive peak (uV)
                soAll(chan_i).phase     = data_phase;                          % SO phase between start and end
                %% Keep slow oscillations according to amplitude criteria
                            
                    % Number to be retained
                    percent = floor((ampCrit/100) * length(tp)); 
                    
                    % Find the location of the largest xxx percent
                    [~,thresIdx] = maxk(tp, percent);
                    
                    % Update structure
                    soAll(chan_i).startSample = soAll(chan_i).startSample(thresIdx);
                    soAll(chan_i).endSample  = soAll(chan_i).endSample(thresIdx);
                    soAll(chan_i).minIdx     = soAll(chan_i).minIdx(thresIdx);
                    soAll(chan_i).maxIdx     = soAll(chan_i).maxIdx(thresIdx);
                    soAll(chan_i).duration   = soAll(chan_i).duration(thresIdx);
                    soAll(chan_i).tpAmp      = soAll(chan_i).tpAmp(thresIdx);
                    soAll(chan_i).negPeak    = soAll(chan_i).negPeak(thresIdx);
                    soAll(chan_i).posPeak    = soAll(chan_i).posPeak(thresIdx);
                    soAll(chan_i).phase      = soAll(chan_i).phase(thresIdx);
                    
                    % Recount
                    soAll(chan_i).count = percent;
                    
                
            else
                
                soAll(chan_i).label       = chans{chan_i}; 
                soAll(chan_i).count       = 0;   
                soAll(chan_i).minSleep    = NaN; 
                soAll(chan_i).startSample = NaN; 
                soAll(chan_i).endSample   = NaN; 
                soAll(chan_i).minIdx      = NaN; 
                soAll(chan_i).maxIdx      = NaN; 
                soAll(chan_i).duration    = NaN; 
                soAll(chan_i).tpAmp       = NaN; 
                soAll(chan_i).negPeak     = NaN; 
                soAll(chan_i).posPeak     = NaN; 
                soAll(chan_i).phase     = NaN; 
            end
       
            
            %% Clear
            clear x ix y iy tp dur minIdx maxIdx data_phase
            
            detectTime = toc;
            
            disp([' Found ' num2str(soAll(chan_i).count) ' slow oscillations in ' num2str(detectTime) ' seconds'])
            pause(0.1);
            
        end % End loop for each channel
        
        
        %% step-02 the SO in particular stage
        
        % stage = sleep stage , 0-4 is WAKE, NREM1, NREM2, NREM3, REM 
        % Default = 3(NREM3)   
        % extract =SO trough +/- extract
        % Default = 2.5 (s)

        % load sleep stage files (a vector), the files in inputfolders and its named
        % subnum_stage_NREM.mat
%         stagePath = fullfile(inputfolder,[sub_ses '_stage_NREM.mat']);
        stage_names = {'NREM2','NREM3'};
        for chan_i = current_channel
            starts = soAll(chan_i).startSample;
            valid = isfinite(starts);
            epochs = ceil(starts(valid)/(30*sample_rate));
            soAll(chan_i).Stage = stage_names(-stage(epochs)-1);
        end
        save(fullfile(so_folder,sprintf('%s_so.mat',sub)),'soAll')
end
