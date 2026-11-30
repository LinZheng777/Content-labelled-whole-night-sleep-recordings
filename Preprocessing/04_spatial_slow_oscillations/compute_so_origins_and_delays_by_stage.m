function [prop_data] = compute_so_origins_and_delays_by_stage(current_file, path_all, data_lphp, so_Classification)
% =========================================================================
% 慢波行波传播分析 (Traveling Wave Propagation) - 个体水平 (纯 FieldTrip 版)
% 修复：Origin 完美对齐头皮插值，Delay 算法修正为“全局均值归零法”
% 🌟 新增：自动拆分 N2 和 N3，并同时计算 Global 和 Local 慢波的传播特征
% =========================================================================
    
    [~, sub_filename] = fileparts(current_file);
    sub = regexp(sub_filename, 'sub-\d+', 'match', 'once');
    if isempty(sub); sub = sub_filename; end
    disp('===============================================================');
    disp(['🚀 开始计算慢波传播路径 (FieldTrip引擎)，被试: ', sub]);
    
    % 提取通道信息
    chans = data_lphp.label;
    non_eeg_labels = {'M1', 'M2', 'LEOG', 'REOG', 'LEMG', 'REMG', 'LECG', 'RECG', 'EMGREF'};
    [~, non_eeg_idx] = ismember(non_eeg_labels, chans); 
    non_eeg_idx(non_eeg_idx==0) = []; 
    eeg_channels_idx = setdiff(1:length(chans), non_eeg_idx); 
    eeg_channel_labels = chans(eeg_channels_idx); % 纯脑电通道名
    
    srate = data_lphp.fsample;
    
    % =====================================================================
    % 🌟 拆分 N2/N3 及 Global/Local 慢波时间戳 🌟
    % =====================================================================
    % Global SOs
    idx_Global_N2 = strcmp(so_Classification.type, 'Global') & strcmp(so_Classification.stage, 'NREM2');
    idx_Global_N3 = strcmp(so_Classification.type, 'Global') & strcmp(so_Classification.stage, 'NREM3');
    troughs_Global_N2 = so_Classification.trough_samples(idx_Global_N2);
    troughs_Global_N3 = so_Classification.trough_samples(idx_Global_N3);
    
    % Local SOs
    idx_Local_N2 = strcmp(so_Classification.type, 'Local') & strcmp(so_Classification.stage, 'NREM2');
    idx_Local_N3 = strcmp(so_Classification.type, 'Local') & strcmp(so_Classification.stage, 'NREM3');
    troughs_Local_N2 = so_Classification.trough_samples(idx_Local_N2);
    troughs_Local_N3 = so_Classification.trough_samples(idx_Local_N3);
    
    fprintf('发现 N2 Global 慢波: %d 个 | Local 慢波: %d 个\n', length(troughs_Global_N2), length(troughs_Local_N2));
    fprintf('发现 N3 Global 慢波: %d 个 | Local 慢波: %d 个\n', length(troughs_Global_N3), length(troughs_Local_N3));
    
    % =====================================================================
    % 核心计算：分别计算 N2/N3 以及 Global/Local 的 Origin 和 Delay
    % =====================================================================
    % 计算 Global
    [origin_Global_N2, delay_Global_N2] = calc_propagation_stats(troughs_Global_N2, data_lphp, eeg_channels_idx, srate);
    [origin_Global_N3, delay_Global_N3] = calc_propagation_stats(troughs_Global_N3, data_lphp, eeg_channels_idx, srate);
    
    % 计算 Local
    [origin_Local_N2, delay_Local_N2] = calc_propagation_stats(troughs_Local_N2, data_lphp, eeg_channels_idx, srate);
    [origin_Local_N3, delay_Local_N3] = calc_propagation_stats(troughs_Local_N3, data_lphp, eeg_channels_idx, srate);
    
    % =====================================================================
    % 保存数据
    % =====================================================================
    prop_data = struct();
    % 存储 Global 结果
    prop_data.origin_global_N2 = origin_Global_N2;
    prop_data.delay_global_N2  = delay_Global_N2;
    prop_data.origin_global_N3 = origin_Global_N3;
    prop_data.delay_global_N3  = delay_Global_N3;
    % 存储 Local 结果
    prop_data.origin_local_N2  = origin_Local_N2;
    prop_data.delay_local_N2   = delay_Local_N2;
    prop_data.origin_local_N3  = origin_Local_N3;
    prop_data.delay_local_N3   = delay_Local_N3;
    
    prop_data.eeg_channels_idx = eeg_channels_idx;
    prop_data.labels = eeg_channel_labels;
    
    save(fullfile(path_all.prep, sub, sprintf('%s_propagation_data_rel.mat', sub)), 'prop_data');
    
    % =====================================================================
    % 绘图模块：使用 EEGLAB 引擎绘制分离的地形图
    % =====================================================================
    disp('🎨 正在绘制 Global 与 Local 独立的传播地形图...');
    
    % 清洗通道名，构造 locs 结构体
    clean_labels = eeg_channel_labels;
    if iscolumn(clean_labels); clean_labels = clean_labels'; end 
    clean_labels = strrep(clean_labels, 'EEG ', '');
    clean_labels = strrep(clean_labels, '-REF', '');
    clean_labels = regexprep(clean_labels, 'FP', 'Fp');
    clean_labels = regexprep(clean_labels, 'Z', 'z');
    
    locs_to_plot = struct('labels', clean_labels);
    locs_to_plot = pop_chanedit(locs_to_plot, 'lookup', 'Standard-10-5-Cap385.sfp');
    
    % -------------------- Global N2 & N3 绘图 --------------------
    plot_topo_map(origin_Global_N2, locs_to_plot, ...
        sprintf('Global N2 Origin Density (N=%d)', length(troughs_Global_N2)), ...
        'Origin Frequency (Count)', fullfile(path_all.prep, sub, sprintf('%s_Origin_Map_Global_N2_rel.png', sub)));
    plot_topo_map(delay_Global_N2, locs_to_plot, ...
        sprintf('Global N2 Propagation Delay (N=%d)', length(troughs_Global_N2)), ...
        'Delay (ms)', fullfile(path_all.prep, sub, sprintf('%s_Delay_Map_Global_N2_rel.png', sub)));
        
    plot_topo_map(origin_Global_N3, locs_to_plot, ...
        sprintf('Global N3 Origin Density (N=%d)', length(troughs_Global_N3)), ...
        'Origin Frequency (Count)', fullfile(path_all.prep, sub, sprintf('%s_Origin_Map_Global_N3_rel.png', sub)));
    plot_topo_map(delay_Global_N3, locs_to_plot, ...
        sprintf('Global N3 Propagation Delay (N=%d)', length(troughs_Global_N3)), ...
        'Delay (ms)', fullfile(path_all.prep, sub, sprintf('%s_Delay_Map_Global_N3_rel.png', sub)));

    % -------------------- Local N2 & N3 绘图 --------------------
    plot_topo_map(origin_Local_N2, locs_to_plot, ...
        sprintf('Local N2 Origin Density (N=%d)', length(troughs_Local_N2)), ...
        'Origin Frequency (Count)', fullfile(path_all.prep, sub, sprintf('%s_Origin_Map_Local_N2_rel.png', sub)));
    plot_topo_map(delay_Local_N2, locs_to_plot, ...
        sprintf('Local N2 Propagation Delay (N=%d)', length(troughs_Local_N2)), ...
        'Delay (ms)', fullfile(path_all.prep, sub, sprintf('%s_Delay_Map_Local_N2_rel.png', sub)));
        
    plot_topo_map(origin_Local_N3, locs_to_plot, ...
        sprintf('Local N3 Origin Density (N=%d)', length(troughs_Local_N3)), ...
        'Origin Frequency (Count)', fullfile(path_all.prep, sub, sprintf('%s_Origin_Map_Local_N3_rel.png', sub)));
    plot_topo_map(delay_Local_N3, locs_to_plot, ...
        sprintf('Local N3 Propagation Delay (N=%d)', length(troughs_Local_N3)), ...
        'Delay (ms)', fullfile(path_all.prep, sub, sprintf('%s_Delay_Map_Local_N3_rel.png', sub)));
    
    disp('✅ Global 与 Local 的起源分布及传播延迟 Topo 图绘制完成！');
    disp('===============================================================');
end

% =========================================================================
% 辅助函数 1：计算传播统计量 (Origin & Delay)
% =========================================================================
function [origin_counts, mean_delays] = calc_propagation_stats(troughs, data_lphp, eeg_channels_idx, srate)
    valid_nChannels = length(eeg_channels_idx);
    num_waves = length(troughs);
    win_pts = round(0.4 * srate); 
    
    origin_counts = zeros(1, valid_nChannels); 
    all_trough_times = nan(valid_nChannels, num_waves);
    
    valid_wave_count = 0;
    for w = 1:num_waves
        ref_pt = troughs(w);
        start_pt = ref_pt - win_pts;
        end_pt = ref_pt + win_pts;
        
        if start_pt < 1 || end_pt > size(data_lphp.trial{1}, 2); continue; end
        
        valid_wave_count = valid_wave_count + 1;
        trough_times_current = nan(1, valid_nChannels);
        
        for c = 1:valid_nChannels
            ch = eeg_channels_idx(c);
            segment = data_lphp.trial{1}(ch, start_pt:end_pt);
            [min_val, min_idx] = min(segment);
            
            if min_val < -20 % 波幅底线阈值，防止把基线噪音当波谷
                trough_times_current(c) = min_idx; 
            end
        end
        
        % 确定起点 (Origin)
        [min_t, origin_idx] = min(trough_times_current);
        if ~isnan(min_t)
            origin_counts(origin_idx) = origin_counts(origin_idx) + 1;
        end
        all_trough_times(:, valid_wave_count) = trough_times_current;
    end
    
    % 全局均值归零法计算延迟
    if valid_wave_count > 0
        mean_trough_idx = mean(all_trough_times(:, 1:valid_wave_count), 2, 'omitnan');
        earliest_idx = min(mean_trough_idx);
        mean_delays = ((mean_trough_idx - earliest_idx) / srate) * 1000;
    else
        mean_delays = zeros(1, valid_nChannels); % 无有效波则全填0
    end
    
    origin_counts = origin_counts(:);
    mean_delays = mean_delays(:);
end

% =========================================================================
% 辅助函数 2：静默绘制 Topo 图并保存
% =========================================================================
function plot_topo_map(data_vec, locs_to_plot, title_str, cbar_label, out_path)
    % 容错处理：防止全为 0 或 NaN 导致 topoplot 报错
    data_vec(isnan(data_vec)) = 0;
    max_val = max(data_vec); 
    if max_val <= 0; max_val = 1; end
    
    fig = figure('Visible', 'off', 'Color', 'w', 'Position', [100, 100, 600, 500]); 
    topoplot(data_vec, locs_to_plot, ...
        'maplimits', [0, max_val], ...
        'colormap', parula(256), ...
        'numcontour', 8); 
    
    title(title_str, 'FontSize', 14, 'FontWeight', 'bold');
    h = colorbar; 
    ylabel(h, cbar_label, 'FontSize', 12, 'FontWeight', 'bold');
    
    saveas(fig, out_path);
    close(fig);
end