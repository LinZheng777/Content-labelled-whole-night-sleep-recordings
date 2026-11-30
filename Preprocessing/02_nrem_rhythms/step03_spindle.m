function step03_spindle(current_file,path_all,spindle_type,sample_rate,stage,channels)

% Usage: this function aim to processing the spindles (fast spindles, 
% slow spindles and theta spindles), get each spindles counts, peak 
% amplitudes, duration, phase during NREM sleep.

% Inputs:
% 'current_file' [string] full path of EEG data 
%
% 'path_all' [struct] including the path to save results, generated from
% function analysis_bash
%
% 'spindle_type' [string] means current spindle type (fast,slow or theta),
% defined in script pipline
%
% 'sample_rate' [int] sample rate of the input data, defined in function 
% analysis_bash
% stage [matrix] the stage result, format is [0,1,0,0,0,1,1,2,2,2,2,2,3,3]
%
% channels [str or cell] the channel you want to analyse, such as 'C3' or 
% {'C3', 'Fz'}
%
% Outputs: the output of the function is struct spindleAll, including
% spindles counts, peak amplitudes, duration, phase of input NREM data.

%% Default settings
% 'peakFreq': The peak frequency of the wavelet (in Hz). Default = 14
%
% 'bWidth': The bandwidth of the wavelet, centered on the peak frequency
% (in Hz). Default = 2 (i.e. a bandwidth of 12-16Hz if the peak frequency
% is 14Hz, +/-2Hz)
%
% 'ampCrit': Events with the X percent largest amplitude to be considered as slow waves 
% Default = 25(>= 75% percentile)
%
% 'movTime': smoothed the signal with a x time moving average
% Default = 0.2 (200ms)
%
% 'durCrit': Duration criteria for candidates to be considered as spindle (seconds). 
% Default = [0.5 3]
%
% 'extract': extract +&- x s around the max meanAmplitude in every events

% we calculated three sleep rhythms: fast spindles, slow spindles, and
% theta ocsillations

%% setup parameters
spindle_para =struct;
if isequal(spindle_type,'slow')
    spindle_para.peakFreq   = 10;
elseif isequal(spindle_type,'fast')
    spindle_para.peakFreq   = 14;
elseif isequal(spindle_type,'theta')
    spindle_para.peakFreq = 6;
else
    error('please define the spindle_type, which is fast or slow.')
end 
spindle_para.bWidth     = 4;
spindle_para.movTime    = 0.2;  
spindle_para.ampCrit = 25; 
spindle_para.durCrit = [0.5 3];
spindle_para.extract = 2.5;

%% improtdata and preprocessing, same as SO
   
        [~,sub] = fileparts(current_file);  % the num of current subject

        so_folder =fullfile(path_all.prep,sub); 
        if ~ exist(so_folder,'dir')
            mkdir(so_folder)
        end

        spindle_folder = fullfile(path_all.prep,sub);

        cfg            = [];
        cfg.dataset    = current_file; % path!
        cfg.continuous = 'yes';
        cfg.channel    = {'all'};
        data           = ft_preprocessing(cfg);
        % data parameter
        srate = data.fsample;
        chans = data.label;
        nPoints   = size(data.trial{1}, 2);
        
        % high pass and low pass
        lowFreq  = spindle_para.peakFreq - spindle_para.bWidth/2;
        highFreq = spindle_para.peakFreq + spindle_para.bWidth/2;
        cfg = [];
        cfg.continuous = 'yes';
        cfg.channel    = 'all';
        cfg.bpfilter= 'yes';
        cfg.bpfilttype = 'but';
        cfg.bpfiltord = 2;
        cfg.bpfiltdir = 'twopass';
        cfg.bpfreq = [lowFreq highFreq];
        [data_bp,analytic,ranges] = filter_qc_runs(data,cfg,current_file,stage,sample_rate);
        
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
        
            currentData = data_bp.trial{1}(chan_i,:);
        
            %% get amplitude
            hilData=analytic(chan_i,:);
            angleData = angle(hilData);
            envelope = abs(hilData);
            rmsAmplitude = zeros(size(currentData));
            for k = 1:size(ranges,1)
                span = ranges(k,1):ranges(k,2);
                rmsAmplitude(span) = sqrt(movmean(currentData(span).^2,round(spindle_para.movTime*srate)));
            end
            above = rmsAmplitude > prctile(rmsAmplitude,100-spindle_para.ampCrit);
            startInd = [];
            endInd = [];
            for k = 1:size(ranges,1)
                span = ranges(k,1):ranges(k,2);
                edges = diff([false above(span) false]);
                startInd = [startInd, span(find(edges == 1))]; %#ok<AGROW>
                endInd = [endInd, span(find(edges == -1)-1)]; %#ok<AGROW>
            end
            t = (endInd-startInd+1)/srate;
            event = find(t > spindle_para.durCrit(1) & t < spindle_para.durCrit(2));
            if ~isempty(event)
                A = zeros(size(event)); iA = A; dur = A; ampInd = A; phase = cell(size(event));
                %% Get properties for all candidate spindles
        
                for i = 1:length(event)
                    [A(i), iA(i)]        = max(envelope(startInd(event(i)):endInd(event(i))));                      % max amplitude(mean)
                    dur(i)               = t(event(i));                                                            % duration of Spindle in seconds
                    ampInd(i)            = iA(i) + startInd(event(i)) -1;             
                    phase(i)             = {angleData(startInd(event(i)):endInd(event(i)))};       
                end
        
                %% Store spindle parameters in a struct
        
                spindleAll(chan_i).label       = chans{chan_i};                     % Channel label
                spindleAll(chan_i).count       = length(event);                     % Number of spindle
                spindleAll(chan_i).minSleep    = size(data.trial{1},2)/(srate*60);           % Length of sleep    
                spindleAll(chan_i).startSample = startInd(event);                   % Start of spindle (>75% amplitude and time for 0.5-3)
                spindleAll(chan_i).endSample   = endInd(event);                     % End of spindle (>75% amplitude and time for 0.5-3)
                spindleAll(chan_i).duration    = dur;                               % Duration of spindle (>75% amplitude and time for 0.5-3)
                spindleAll(chan_i).amp         = A;                                 % max Amplitude in event (with moving average)
                spindleAll(chan_i).ampInd      = ampInd;                                % index of max Amplitude
                spindleAll(chan_i).startA      = ampInd-(round(spindle_para.extract*srate));                % [index of max Amplitude] -extract
                spindleAll(chan_i).endA        = ampInd+(round(spindle_para.extract*srate));                % [index of max Amplitude] +extract
                spindleAll(chan_i).phase       = phase;                             % phase between startSample and endSample
        
                %% if first or last ampInd so submarginal that it can't extract,remove it
                
                shortEvenet=unique([find(spindleAll(chan_i).startA < 1) find(spindleAll(chan_i).endA > nPoints)]);
                for boundary = ranges(1:end-1,2)'
                    crossing = find(spindleAll(chan_i).startA <= boundary & spindleAll(chan_i).endA > boundary);
                    shortEvenet = union(shortEvenet,crossing);
                end
                if ~isempty(shortEvenet)
                    spindleAll(chan_i).count                    = spindleAll(chan_i).count - length(shortEvenet);            
                    spindleAll(chan_i).startSample(shortEvenet) = [];                   
                    spindleAll(chan_i).endSample(shortEvenet)   = [];                     
                    spindleAll(chan_i).duration(shortEvenet)    = [];                               
                    spindleAll(chan_i).amp(shortEvenet)         = [];                                
                    spindleAll(chan_i).ampInd(shortEvenet)      = [];                                
                    spindleAll(chan_i).startA(shortEvenet)      = [];                
                    spindleAll(chan_i).endA(shortEvenet)        = [];   
                    spindleAll(chan_i).phase(shortEvenet)       = []; 
                end
            else
        
                spindleAll(chan_i).label       = chans{chan_i}; 
                spindleAll(chan_i).count       = 0;   
                spindleAll(chan_i).minSleep    = NaN; 
                spindleAll(chan_i).startSample = NaN; 
                spindleAll(chan_i).endSample   = NaN; 
                spindleAll(chan_i).duration    = NaN; 
                spindleAll(chan_i).amp         = NaN; 
                spindleAll(chan_i).ampInd      = NaN; 
                spindleAll(chan_i).startA      = NaN; 
                spindleAll(chan_i).endA        = NaN; 
                spindleAll(chan_i).phase        = NaN; 
        
            end
        
        
            %% Clear
            clear A iA dur ampInd phase
    
            detectTime = toc;
    
            disp([' Found ' num2str(spindleAll(chan_i).count) ' sleep spindles in ' num2str(detectTime) ' seconds'])
            pause(0.1);
            
        end % End loop for each channel
        
        % Save spindle detection parameters
        params.movTime       = spindle_para.movTime;
        params.ampCrit       = spindle_para.ampCrit;
        params.durCrit       = spindle_para.durCrit;
        params.extract       = spindle_para.extract;
        params.srate         = srate;
        params.chans         = chans;
        params.peakFreq      = spindle_para.peakFreq;
        params.bandwidth     = [lowFreq,highFreq];
        params.samples  = nPoints;
        
        disp('The parameters are:')
        disp(params)
        disp('Finished detecting spindles.');
        disp('**************');
        
        %% step-02 the Spindle in particular stage
        
        % stage = sleep stage from yasa, 0-4 is WAKE, REM, NREM1, NREM2, NREM3 
        % Default = 3(NREM3)
        % extract =spindle Amp peak +/- extract
        % Default = 2.5 (s)
%         stage= 3;       
        % load sleep stage files (a vector), the files in inputfolders and its named
        % subnum_stage_NREM.mat, same as step02
        stage_names = {'NREM2','NREM3'};
        for chan_i = current_channel
            starts = spindleAll(chan_i).startSample;
            valid = isfinite(starts);
            epochs = ceil(starts(valid)/(30*sample_rate));
            spindleAll(chan_i).Stage = stage_names(-stage(epochs)-1);
        end
        if isequal(spindle_type,'slow')
            save(fullfile(spindle_folder,sprintf('%s_slowspindle.mat',sub)),'spindleAll');
        elseif isequal(spindle_type,'fast')
            save(fullfile(spindle_folder,sprintf('%s_fastspindle.mat',sub )),'spindleAll');
        elseif isequal(spindle_type,'theta')
            save(fullfile(spindle_folder,sprintf('%s_thetaspindle.mat',sub )),'spindleAll');    
        end
end
