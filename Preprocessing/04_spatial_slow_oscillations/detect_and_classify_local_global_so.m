function [so_Classification, stats, data_lphp] = detect_and_classify_local_global_so(current_file, path_all, stage_file)
% =========================================================================
% 独立信道慢波提取与 Local/Global 分类算法 (🌟相对阈值百分位数版🌟)
%
% 核心更新：
% 采用通道专属的相对阈值 (Top 25% largest waves per channel)，
% 结合 -40 μV 的硬性生理学保底阈值，完美消除前后脑区电位差异偏差。
% 
% 保留功能：
% 1. Local SO 空间分布统计与 Topo 图绘制
% 2. N2/N3 独立统计
% 3. Global SO 平均波形 (ERP) 提取与 CSV 导出
% =========================================================================
    
    %% 0. 基础设置与文件路径处理
    [~, sub_filename] = fileparts(current_file);
    if iscell(stage_file); stage_file = stage_file{1}; end
    sub = regexp(sub_filename, 'sub-\d+', 'match', 'once');
    if isempty(sub); sub = sub_filename; end
    
    so_folder = fullfile(path_all.prep, sub); 
    if ~exist(so_folder, 'dir')
        mkdir(so_folder);
    end
    
    %% 0.1 读取分期文件
    if ischar(stage_file) || isstring(stage_file)
        try
            stage_data = readmatrix(stage_file);
        catch
            temp_data = importdata(stage_file);
            if isstruct(temp_data) && isfield(temp_data, 'data')
                stage_data = temp_data.data;
            else
                stage_data = temp_data;
            end
        end
        stage_data = stage_data(:);
        stage_data = stage_data(~isnan(stage_data)); 
        stage_data = stage_data(stage_data == 2 | stage_data == 3); 
    else
        stage_data = stage_file; 
        stage_data = stage_data(:);
        stage_data = stage_data(~isnan(stage_data));
        stage_data = stage_data(stage_data == 2 | stage_data == 3);
    end
    
    %% 0.2 数据预处理 (0.5 - 4 Hz 滤波)
    cfg = [];
    cfg.dataset    = current_file;
    cfg.continuous = 'yes';
    cfg.channel    = 'all';
    data = ft_preprocessing(cfg);
    
    cfg = [];
    cfg.hpfilter = 'yes'; cfg.hpfreq   = 0.5;
    cfg.lpfilter = 'yes'; cfg.lpfreq   = 4.0;
    data_lphp = ft_preprocessing(cfg, data);
    
    srate = data_lphp.fsample;
    chans = data_lphp.label; 
    
    % 剔除非脑电通道 
    non_eeg_labels = {'M1','M2','LEOG','REOG','LEMG','REMG','LECG','RECG','EMGREF'};
    [~, non_eeg_idx] = ismember(non_eeg_labels, chans);
    non_eeg_idx(non_eeg_idx == 0) = [];
    
    eeg_channels_idx = setdiff(1:length(chans), non_eeg_idx);
    eeg_channel_labels = chans(eeg_channels_idx);
    valid_nChannels = length(eeg_channels_idx);
    
    %% 🌟 第一步：逐通道扫描并基于【相对阈值】提取慢波 🌟
    disp('开始逐通道扫描并基于【相对百分位数阈值】提取慢波...');
    
    % 慢波筛选核心参数
    neg_durCrit = [0.25 1.0];
    artifact_threshold   = -300;  % 极端伪影剔除底线
    hard_bottom_thresh   = -40;   % 无论如何不能高于 -40 μV
    percentile_criterion = 75;    % 选取该通道前 25% 最大的波
    
    chan_SO_times = cell(valid_nChannels, 1);
    all_SO_times_pool = [];
    chan_valid_trough_count = zeros(valid_nChannels, 1);   
    chan_selected_so_count  = zeros(valid_nChannels, 1);   
    chan_applied_thresholds = zeros(valid_nChannels, 1);  % 记录每个通道最终用的阈值
    
    for c = 1:valid_nChannels
        ch = eeg_channels_idx(c);
        sig = data_lphp.trial{1}(ch, :);
        
        s = diff(sign(sig));
        s = fillmissing(s, 'constant', 0);
        
        downIdx = find(s < 0);
        upIdx   = find(s > 0) + 1;
        
        if isempty(downIdx) || isempty(upIdx); continue; end
        if upIdx(1) < downIdx(1); upIdx(1) = []; end
        if isempty(upIdx) || isempty(downIdx); continue; end
        if length(downIdx) > length(upIdx); downIdx(end) = []; end
        if isempty(upIdx) || isempty(downIdx); continue; end
        
        neg_phase_t = (upIdx - downIdx) / srate;
        valid_dur = find(neg_phase_t >= neg_durCrit(1) & neg_phase_t <= neg_durCrit(2));
        
        temp_troughs_idx = zeros(1, length(valid_dur));
        temp_troughs_amp = zeros(1, length(valid_dur));
        valid_count = 0;
        
        for i = 1:length(valid_dur)
            idx = valid_dur(i);
            [min_val, min_loc] = min(sig(downIdx(idx):upIdx(idx)));
            
            % 剔除大于 300 的极端伪影
            if min_val >= artifact_threshold
                valid_count = valid_count + 1;
                temp_troughs_idx(valid_count) = downIdx(idx) + min_loc - 1;
                temp_troughs_amp(valid_count) = min_val;
            end
        end
        
        troughs_idx = temp_troughs_idx(1:valid_count);
        troughs_amp = temp_troughs_amp(1:valid_count);
        chan_valid_trough_count(c) = numel(troughs_idx);
        
        % 🌟 核心提取逻辑：基于通道专属百分位数
        if ~isempty(troughs_amp)
            % 算出该通道负相波幅最大的前 25% 的界限
            adaptive_thresh = -prctile(abs(troughs_amp), percentile_criterion);
            % 与 -40 取小值 (越负越小)，作为最终门槛
            final_thresh = min(adaptive_thresh, hard_bottom_thresh);
            chan_applied_thresholds(c) = final_thresh;
            
            % 提取慢波
            valid_waves = troughs_amp <= final_thresh;
            chan_SO_times{c} = troughs_idx(valid_waves);
            chan_selected_so_count(c) = numel(chan_SO_times{c});
            all_SO_times_pool = [all_SO_times_pool, chan_SO_times{c}]; %#ok<AGROW>
        else
            chan_applied_thresholds(c) = NaN;
        end
    end
    
    %% 第二步：全脑时间戳融合去重
    all_SO_times_pool = sort(all_SO_times_pool);
    merge_window = 0.4 * srate;
    
    unique_troughs = [];
    if ~isempty(all_SO_times_pool)
        current_ref = all_SO_times_pool(1);
        for i = 2:length(all_SO_times_pool)
            if (all_SO_times_pool(i) - current_ref(end)) > merge_window
                unique_troughs = [unique_troughs, current_ref(end)]; %#ok<AGROW>
                current_ref = all_SO_times_pool(i);
            else
                current_ref = [current_ref, all_SO_times_pool(i)]; %#ok<AGROW>
            end
        end
        unique_troughs = [unique_troughs, current_ref(end)];
    end
    
    disp(['全脑融合完毕，共产生 ', num2str(length(unique_troughs)), ' 个独立慢波锚点。']);
    
    %% 第三步：计算 involvement 与分期
    so_Classification = struct();
    so_Classification.trough_samples  = unique_troughs;
    so_Classification.involvement_pct = zeros(1, length(unique_troughs));
    so_Classification.involved_count  = zeros(1, length(unique_troughs));
    so_Classification.type            = cell(1, length(unique_troughs));
    so_Classification.stage           = cell(1, length(unique_troughs));
    so_Classification.epoch_idx       = zeros(1, length(unique_troughs));
    
    channel_anchor_matrix = false(valid_nChannels, length(unique_troughs));
    scan_win = round(0.4 * srate);
    stage_str_map = {'Wake','NREM1','NREM2','NREM3','REM'};
    
    for i = 1:length(unique_troughs)
        ref_point = unique_troughs(i);
        start_pt = ref_point - scan_win;
        end_pt   = ref_point + scan_win;
        
        involved_count = 0;
        for c = 1:valid_nChannels
            ch_times = chan_SO_times{c};
            if any(ch_times >= start_pt & ch_times <= end_pt)
                involved_count = involved_count + 1;
                channel_anchor_matrix(c, i) = true;
            end
        end
        
        so_Classification.involved_count(i) = involved_count;
        inv_pct = (involved_count / valid_nChannels) * 100;
        so_Classification.involvement_pct(i) = inv_pct;
        
        if inv_pct <= 50; so_Classification.type{i} = 'Local'; else; so_Classification.type{i} = 'Global'; end
        
        epoch_idx = ceil(ref_point / (30 * srate));
        so_Classification.epoch_idx(i) = epoch_idx;
        
        if epoch_idx > 0 && epoch_idx <= length(stage_data)
            so_Classification.stage{i} = stage_str_map{stage_data(epoch_idx) + 1};
        else
            so_Classification.stage{i} = 'Unknown';
        end
    end
    
    %% 第四步：核心统计
    stats = struct();
    idx_N2_epochs = find(stage_data == 2);
    idx_N3_epochs = find(stage_data == 3);
    if ~isempty(idx_N2_epochs); n2_mid_epoch = idx_N2_epochs(round(length(idx_N2_epochs)/2)); else; n2_mid_epoch = 0; end
    if ~isempty(idx_N3_epochs); n3_mid_epoch = idx_N3_epochs(round(length(idx_N3_epochs)/2)); else; n3_mid_epoch = 0; end
    
    idx_N2 = strcmp(so_Classification.stage, 'NREM2');
    idx_N3 = strcmp(so_Classification.stage, 'NREM3');
    idx_Local  = strcmp(so_Classification.type, 'Local');
    idx_Global = strcmp(so_Classification.type, 'Global');
    
    stats.N2_Total  = sum(idx_N2); stats.N2_Local  = sum(idx_N2 & idx_Local); stats.N2_Global = sum(idx_N2 & idx_Global);
    if stats.N2_Total > 0; stats.N2_Local_Ratio = stats.N2_Local / stats.N2_Total * 100; else; stats.N2_Local_Ratio = NaN; end
    
    stats.N3_Total  = sum(idx_N3); stats.N3_Local  = sum(idx_N3 & idx_Local); stats.N3_Global = sum(idx_N3 & idx_Global);
    if stats.N3_Total > 0; stats.N3_Local_Ratio = stats.N3_Local / stats.N3_Total * 100; else; stats.N3_Local_Ratio = NaN; end
    
    %% 第五步：通道分布统计（包含 Local 和 Global 慢波）
    disp('正在统计每个通道参与【Local】与【Global】独立慢波锚点的分布...');
    
    % --- 1. Local 慢波的索引与统计 ---
    idx_All_Local = (idx_N2 | idx_N3) & idx_Local;
    idx_N2_Local  = idx_N2 & idx_Local;
    idx_N3_Local  = idx_N3 & idx_Local;
    
    nAnchors_Local_All = sum(idx_All_Local);
    nAnchors_Local_N2  = sum(idx_N2_Local);
    nAnchors_Local_N3  = sum(idx_N3_Local);
    
    channel_anchor_count_Local_all = sum(channel_anchor_matrix(:, idx_All_Local), 2);
    channel_anchor_count_Local_N2  = sum(channel_anchor_matrix(:, idx_N2_Local), 2);
    channel_anchor_count_Local_N3  = sum(channel_anchor_matrix(:, idx_N3_Local), 2);
    
    if nAnchors_Local_All > 0; channel_anchor_ratio_Local_all = channel_anchor_count_Local_all / nAnchors_Local_All * 100; else; channel_anchor_ratio_Local_all = zeros(valid_nChannels, 1); end
    if nAnchors_Local_N2 > 0;  channel_anchor_ratio_Local_N2 = channel_anchor_count_Local_N2 / nAnchors_Local_N2 * 100; else; channel_anchor_ratio_Local_N2 = zeros(valid_nChannels, 1); end
    if nAnchors_Local_N3 > 0;  channel_anchor_ratio_Local_N3 = channel_anchor_count_Local_N3 / nAnchors_Local_N3 * 100; else; channel_anchor_ratio_Local_N3 = zeros(valid_nChannels, 1); end

    % --- 2. Global 慢波的索引与统计 ---
    % 假设前面已经定义了 idx_Global，如果没有，请确保加上：idx_Global = strcmp(so_Classification.type, 'Global');
    idx_All_Global = (idx_N2 | idx_N3) & idx_Global;
    idx_N2_Global  = idx_N2 & idx_Global;
    idx_N3_Global  = idx_N3 & idx_Global;
    
    nAnchors_Global_All = sum(idx_All_Global);
    nAnchors_Global_N2  = sum(idx_N2_Global);
    nAnchors_Global_N3  = sum(idx_N3_Global);
    
    channel_anchor_count_Global_all = sum(channel_anchor_matrix(:, idx_All_Global), 2);
    channel_anchor_count_Global_N2  = sum(channel_anchor_matrix(:, idx_N2_Global), 2);
    channel_anchor_count_Global_N3  = sum(channel_anchor_matrix(:, idx_N3_Global), 2);
    
    if nAnchors_Global_All > 0; channel_anchor_ratio_Global_all = channel_anchor_count_Global_all / nAnchors_Global_All * 100; else; channel_anchor_ratio_Global_all = zeros(valid_nChannels, 1); end
    if nAnchors_Global_N2 > 0;  channel_anchor_ratio_Global_N2 = channel_anchor_count_Global_N2 / nAnchors_Global_N2 * 100; else; channel_anchor_ratio_Global_N2 = zeros(valid_nChannels, 1); end
    if nAnchors_Global_N3 > 0;  channel_anchor_ratio_Global_N3 = channel_anchor_count_Global_N3 / nAnchors_Global_N3 * 100; else; channel_anchor_ratio_Global_N3 = zeros(valid_nChannels, 1); end

    stats.channel_applied_thresholds = chan_applied_thresholds;
    
    % --- 3. 汇总合并输出表格 ---
    channel_table = table( ...
        eeg_channel_labels(:), chan_applied_thresholds(:), chan_valid_trough_count(:), chan_selected_so_count(:), ...
        ... % Local 统计列
        channel_anchor_count_Local_all(:), channel_anchor_ratio_Local_all(:), ...
        channel_anchor_count_Local_N2(:),  channel_anchor_ratio_Local_N2(:), ...
        channel_anchor_count_Local_N3(:),  channel_anchor_ratio_Local_N3(:), ...
        ... % Global 统计列
        channel_anchor_count_Global_all(:), channel_anchor_ratio_Global_all(:), ...
        channel_anchor_count_Global_N2(:),  channel_anchor_ratio_Global_N2(:), ...
        channel_anchor_count_Global_N3(:),  channel_anchor_ratio_Global_N3(:), ...
        'VariableNames', { 'Channel', 'Applied_Threshold_uV', 'Valid_Trough_Count', 'Selected_SO_Count_rel', ...
        'Anchor_Count_Local_All', 'Anchor_Ratio_Local_All_pct', 'Anchor_Count_Local_N2',  'Anchor_Ratio_Local_N2_pct', 'Anchor_Count_Local_N3',  'Anchor_Ratio_Local_N3_pct', ...
        'Anchor_Count_Global_All', 'Anchor_Ratio_Global_All_pct', 'Anchor_Count_Global_N2',  'Anchor_Ratio_Global_N2_pct', 'Anchor_Count_Global_N3',  'Anchor_Ratio_Global_N3_pct'} );
    
    % 更改输出文件名，涵盖全部 SO 类别
    csv_dist_name = fullfile(so_folder, sprintf('%s_Channel_SO_Distribution_rel.csv', sub));
    writetable(channel_table, csv_dist_name);
    
    %% 第六步：保存主结果 (.mat 后缀改为 _rel)
    save(fullfile(so_folder, sprintf('%s_local_global_so_single_rel.mat', sub)), ...
        'so_Classification', 'stats', 'channel_anchor_matrix');
    
    %% 第七步：波及范围直方图
    inv_N2  = so_Classification.involved_count(idx_N2);
    inv_N3  = so_Classification.involved_count(idx_N3);
    inv_All = so_Classification.involved_count(idx_N2 | idx_N3);
    
    edges = 0:5:ceil(valid_nChannels/5)*5;
    [N2_counts, ~]  = histcounts(inv_N2, edges);
    [N3_counts, ~]  = histcounts(inv_N3, edges);
    [All_counts, ~] = histcounts(inv_All, edges);
    
    hist_table = table(edges(1:end-1)', edges(2:end)', N2_counts', N3_counts', All_counts', ...
        'VariableNames', {'Bin_Start','Bin_End','Count_N2','Count_N3','Count_Combined'});
    writetable(hist_table, fullfile(so_folder, sprintf('%s_Histogram_Data_rel.csv', sub)));
    
    fig1 = figure('Visible', 'off', 'Position', [100, 100, 1500, 400]);
    subplot(1,3,1); histogram(inv_N2, edges, 'FaceColor', [0.3 0.7 0.4], 'EdgeColor', 'k', 'FaceAlpha', 0.8);
    hold on; xline(valid_nChannels * 0.5, 'r--', 'LineWidth', 2); title('NREM 2');
    subplot(1,3,2); histogram(inv_N3, edges, 'FaceColor', [0.8 0.4 0.3], 'EdgeColor', 'k', 'FaceAlpha', 0.8);
    hold on; xline(valid_nChannels * 0.5, 'r--', 'LineWidth', 2); title('NREM 3');
    subplot(1,3,3); histogram(inv_All, edges, 'FaceColor', [0.2 0.6 0.8], 'EdgeColor', 'k', 'FaceAlpha', 0.8);
    hold on; xline(valid_nChannels * 0.5, 'r--', 'LineWidth', 2); title('Combined');
    sgtitle(sprintf('Spatial Spread of Slow Waves (Relative Threshold) - Sub: %s', sub), 'FontSize', 16, 'FontWeight', 'bold');
    saveas(fig1, fullfile(so_folder, sprintf('%s_Involvement_Histogram_rel.png', sub))); close(fig1);
    
   %% 第八步：绘制 topo 图 (Local 和 Global 慢波占比)
    % --- 1. 准备 Local 慢波地形图数据 ---
    topo_local_all = []; topo_local_all.label = eeg_channel_labels(:); topo_local_all.time = 0; topo_local_all.dimord = 'chan_time';
    topo_local_all.avg = channel_anchor_ratio_Local_all(:); % 使用更新后的 Local 变量名
    
    topo_local_n2 = topo_local_all; topo_local_n2.avg = channel_anchor_ratio_Local_N2(:);
    topo_local_n3 = topo_local_all; topo_local_n3.avg = channel_anchor_ratio_Local_N3(:);

    % --- 2. 准备 Global 慢波地形图数据 ---
    topo_global_all = []; topo_global_all.label = eeg_channel_labels(:); topo_global_all.time = 0; topo_global_all.dimord = 'chan_time';
    topo_global_all.avg = channel_anchor_ratio_Global_all(:); % 使用更新后的 Global 变量名
    
    topo_global_n2 = topo_global_all; topo_global_n2.avg = channel_anchor_ratio_Global_N2(:);
    topo_global_n3 = topo_global_all; topo_global_n3.avg = channel_anchor_ratio_Global_N3(:);
    
    cfg_layout = []; cfg_layout.layout = 'standard_1020.elc'; 
    try lay = ft_prepare_layout(cfg_layout); catch; lay = []; end
    
    if ~isempty(lay)
        cfg_topo = []; cfg_topo.layout = lay; cfg_topo.parameter = 'avg'; cfg_topo.marker = 'on'; cfg_topo.comment = 'no'; cfg_topo.colorbar = 'yes'; cfg_topo.colormap = 'jet'; 
        
        % ================= 绘制 Local 慢波地形图 =================
        fig2 = figure('Visible', 'off', 'Position', [100 100 600 500], 'Color', 'w');
        cfg_topo.zlim = [min(topo_local_all.avg)-1e-3, max(topo_local_all.avg)+1e-3]; ft_topoplotER(cfg_topo, topo_local_all);
        title('Local SO Participation Ratio (All)', 'FontSize', 14); saveas(fig2, fullfile(so_folder, sprintf('%s_Channel_Local_SO_Topography_All_rel.png', sub))); close(fig2);
        
        fig3 = figure('Visible', 'off', 'Position', [100 100 600 500], 'Color', 'w');
        cfg_topo.zlim = [min(topo_local_n2.avg)-1e-3, max(topo_local_n2.avg)+1e-3]; ft_topoplotER(cfg_topo, topo_local_n2);
        title('Local SO Participation Ratio (N2)', 'FontSize', 14); saveas(fig3, fullfile(so_folder, sprintf('%s_Channel_Local_SO_Topography_N2_rel.png', sub))); close(fig3);
        
        fig4 = figure('Visible', 'off', 'Position', [100 100 600 500], 'Color', 'w');
        cfg_topo.zlim = [min(topo_local_n3.avg)-1e-3, max(topo_local_n3.avg)+1e-3]; ft_topoplotER(cfg_topo, topo_local_n3);
        title('Local SO Participation Ratio (N3)', 'FontSize', 14); saveas(fig4, fullfile(so_folder, sprintf('%s_Channel_Local_SO_Topography_N3_rel.png', sub))); close(fig4);

        % ================= 绘制 Global 慢波地形图 =================
        fig5 = figure('Visible', 'off', 'Position', [100 100 600 500], 'Color', 'w');
        cfg_topo.zlim = [min(topo_global_all.avg)-1e-3, max(topo_global_all.avg)+1e-3]; ft_topoplotER(cfg_topo, topo_global_all);
        title('Global SO Participation Ratio (All)', 'FontSize', 14); saveas(fig5, fullfile(so_folder, sprintf('%s_Channel_Global_SO_Topography_All_rel.png', sub))); close(fig5);
        
        fig6 = figure('Visible', 'off', 'Position', [100 100 600 500], 'Color', 'w');
        cfg_topo.zlim = [min(topo_global_n2.avg)-1e-3, max(topo_global_n2.avg)+1e-3]; ft_topoplotER(cfg_topo, topo_global_n2);
        title('Global SO Participation Ratio (N2)', 'FontSize', 14); saveas(fig6, fullfile(so_folder, sprintf('%s_Channel_Global_SO_Topography_N2_rel.png', sub))); close(fig6);
        
        fig7 = figure('Visible', 'off', 'Position', [100 100 600 500], 'Color', 'w');
        cfg_topo.zlim = [min(topo_global_n3.avg)-1e-3, max(topo_global_n3.avg)+1e-3]; ft_topoplotER(cfg_topo, topo_global_n3);
        title('Global SO Participation Ratio (N3)', 'FontSize', 14); saveas(fig7, fullfile(so_folder, sprintf('%s_Channel_Global_SO_Topography_N3_rel.png', sub))); close(fig7);
    end
    
    %% 第九步：提取各通道平均波形 (ERP) 并导出 CSV (全脑统一锚点 + 仅限Global版)
    disp('正在基于全脑统一锚点提取各通道 N2/N3 【Global】平均慢波波形 (ERP)...');
    epoch_win = [-1.5, 1.5];
    epoch_samps = round(epoch_win(1)*srate) : round(epoch_win(2)*srate);
    time_vec = (epoch_samps / srate) * 1000;
    
    erp_N2_mat = nan(valid_nChannels, length(epoch_samps));
    erp_N3_mat = nan(valid_nChannels, length(epoch_samps));
    
    t_N2 = so_Classification.trough_samples(idx_N2 & idx_Global);
    t_N3 = so_Classification.trough_samples(idx_N3 & idx_Global);
    
    for c = 1:valid_nChannels
        ch = eeg_channels_idx(c);
        sig = data_lphp.trial{1}(ch, :); 
        
        if ~isempty(t_N2)
            sum_N2 = zeros(1, length(epoch_samps)); valid_N2 = 0;
            for i = 1:length(t_N2)
                idx = t_N2(i) + epoch_samps;
                if idx(1) > 0 && idx(end) <= length(sig)
                    epoch_data = sig(idx); epoch_data = epoch_data - mean(epoch_data);
                    sum_N2 = sum_N2 + epoch_data; valid_N2 = valid_N2 + 1;
                end
            end
            if valid_N2 > 0; erp_N2_mat(c, :) = sum_N2 / valid_N2; end
        end
        
        if ~isempty(t_N3)
            sum_N3 = zeros(1, length(epoch_samps)); valid_N3 = 0;
            for i = 1:length(t_N3)
                idx = t_N3(i) + epoch_samps;
                if idx(1) > 0 && idx(end) <= length(sig)
                    epoch_data = sig(idx); epoch_data = epoch_data - mean(epoch_data);
                    sum_N3 = sum_N3 + epoch_data; valid_N3 = valid_N3 + 1;
                end
            end
            if valid_N3 > 0; erp_N3_mat(c, :) = sum_N3 / valid_N3; end
        end
    end
    
    safe_labels = matlab.lang.makeValidName(eeg_channel_labels);
    
    T_N2 = array2table(erp_N2_mat', 'VariableNames', safe_labels);
    T_N2 = [table(time_vec', 'VariableNames', {'Time_ms'}), T_N2];
    csv_name_N2 = fullfile(so_folder, sprintf('%s_Channel_Global_SO_ERP_N2_rel.csv', sub));
    writetable(T_N2, csv_name_N2);
    
    T_N3 = array2table(erp_N3_mat', 'VariableNames', safe_labels);
    T_N3 = [table(time_vec', 'VariableNames', {'Time_ms'}), T_N3];
    csv_name_N3 = fullfile(so_folder, sprintf('%s_Channel_Global_SO_ERP_N3_rel.csv', sub));
    writetable(T_N3, csv_name_N3);
    
    %% 控制台输出
    disp('===============================================================');
    fprintf('处理完成！被试: %s\n', sub);
    fprintf('采用【相对百分位数阈值 (Top 25%%)】结合 -40 μV 保底\n');
    fprintf('NREM2 -> 总数: %d | Local: %d (%.1f%%) | Global: %d\n', ...
        stats.N2_Total, stats.N2_Local, stats.N2_Local_Ratio, stats.N2_Global);
    fprintf('NREM3 -> 总数: %d | Local: %d (%.1f%%) | Global: %d\n', ...
        stats.N3_Total, stats.N3_Local, stats.N3_Local_Ratio, stats.N3_Global);
    disp('---------------------------------------------------------------');
    fprintf('分布CSV已保存: %s\n', csv_dist_name);
    fprintf('🌟 ERP数据 已保存: %s\n', csv_name_N2);
    disp('===============================================================');
end