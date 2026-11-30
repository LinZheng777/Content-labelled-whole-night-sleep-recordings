    function data = epoch_split(EEG,spindle_type,epoch_type,channel)
        %epoch_type is a cell format
%         global data
         EEG_out = pop_epoch( EEG, epoch_type, [-2  2], 'epochinfo', 'yes');
         if contains(epoch_type,'SO')
             filter_range = [0.16 1.25];
             EEG_out = pop_eegfiltnew(EEG_out, 'locutoff',filter_range(1),'hicutoff',filter_range(2));             
            data =squeeze(EEG_out.data(strcmp(channel,{EEG.chanlocs.labels}),:,:));   
         elseif contains(spindle_type,'fast')
             filter_range=[12 16];
             filter_range_2=[0.16 1.25];
             EEG_out_2 = pop_eegfiltnew(EEG_out, 'locutoff',filter_range_2(1),'hicutoff',filter_range_2(2));
             data =squeeze(EEG_out.data(strcmp(channel,{EEG.chanlocs.labels}),:,:)); 
             data_2=squeeze(EEG_out_2.data(strcmp(channel,{EEG.chanlocs.labels}),:,:));   
             data = {data,data_2};             
         elseif contains(spindle_type,'slow')
             filter_range=[8 12];
              filter_range_2=[0.16 1.25];
             EEG_out_2 = pop_eegfiltnew(EEG_out, 'locutoff',filter_range_2(1),'hicutoff',filter_range_2(2));     
             data =squeeze(EEG_out.data(strcmp(channel,{EEG.chanlocs.labels}),:,:)); 
             data_2=squeeze(EEG_out_2.data(strcmp(channel,{EEG.chanlocs.labels}),:,:));   
             data = {data,data_2};
          elseif contains(spindle_type,'theta')
             filter_range=[8 12];
              filter_range_2=[0.16 1.25];
             EEG_out_2 = pop_eegfiltnew(EEG_out, 'locutoff',filter_range_2(1),'hicutoff',filter_range_2(2));    
             data =squeeze(EEG_out.data(strcmp(channel,{EEG.chanlocs.labels}),:,:)); 
             data_2=squeeze(EEG_out_2.data(strcmp(channel,{EEG.chanlocs.labels}),:,:));   
             data = {data,data_2};
         end 

        
    end 