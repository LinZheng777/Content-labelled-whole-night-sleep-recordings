function plot_global_so_stacked_channel_waveforms(current_file, path_all, data_lphp, so_Classification, target_chans)
% =========================================================================
% Global 慢波瀑布图 (Waterfall / Stacked ERP)
% 优化：剔除非脑电通道，且按 10-20 标准系统从前(Fp1)到后(O2)空间物理排序
% 展示窗口：波谷前后 0.5s (-500ms 到 500ms)
% =========================================================================
    
    % 如果没有指定，默认抓取所有通道
    if nargin < 5 || isempty(target_chans)
        target_chans = data_lphp.label; 
    end
    
    % 1. 自动剔除非脑电/参考通道
    exclude_chans = {'LEOG', 'REOG', 'LECG', 'RECG', 'LEMG', 'REMG', 'EMGREF'};
    [~, exclude_idx] = ismember(upper(target_chans), upper(exclude_chans));
    target_chans(exclude_idx > 0) = []; 
    
    % 0. 基础设置
    [~, sub_filename] = fileparts(current_file);
    sub = regexp(sub_filename, 'sub-\d+', 'match', 'once');
    if isempty(sub); sub = sub_filename; end
    
    so_folder = fullfile(path_all.prep, sub); 
    if ~exist(so_folder, 'dir'); mkdir(so_folder); end
    srate = data_lphp.fsample;
    chans = data_lphp.label;
    
    % 2. 匹配并校验通道
    [~, chan_idx] = ismember(target_chans, chans);
    valid_chans = chan_idx > 0;
    chan_idx = chan_idx(valid_chans);
    target_chans = target_chans(valid_chans);
    num_chans = length(target_chans);
    
    if num_chans == 0; error('剔除非脑电通道后，指定的通道不存在！'); end
    
    % =====================================================================
    % 3. 提取并切分 Epoch (-500ms 到 +500ms)
    % =====================================================================
    disp(['正在提取 ', sub, ' 的 Global 慢波 (前后 0.5s窗口)...']);
    idx_Global = strcmp(so_Classification.type, 'Global') & ...
                (strcmp(so_Classification.stage, 'NREM2') | strcmp(so_Classification.stage, 'NREM3'));
    global_troughs = so_Classification.trough_samples(idx_Global);
    num_waves = length(global_troughs);
    
    win_s = 0.5; 
    win_pts = round(win_s * srate);
    time_vec = linspace(-win_s, win_s, 2*win_pts + 1) * 1000; 
    
    erp_data = nan(num_chans, 2*win_pts + 1, num_waves);
    
    valid_wave_count = 0;
    for w = 1:num_waves
        ref_pt = global_troughs(w);
        start_pt = ref_pt - win_pts;
        end_pt = ref_pt + win_pts;
        if start_pt < 1 || end_pt > size(data_lphp.trial{1}, 2); continue; end
        valid_wave_count = valid_wave_count + 1;
        for c = 1:num_chans
            erp_data(c, :, valid_wave_count) = data_lphp.trial{1}(chan_idx(c), start_pt:end_pt);
        end
    end
    mean_erp = nanmean(erp_data(:, :, 1:valid_wave_count), 3);
    
    % 4. 计算每个通道的波谷时间 (红带连线需要)
    search_idx = find(time_vec >= -300 & time_vec <= 400); 
    trough_times = zeros(1, num_chans);
    for c = 1:num_chans
        [~, min_loc] = min(mean_erp(c, search_idx));
        trough_times(c) = time_vec(search_idx(min_loc));
    end
    
    % =====================================================================
    % 🌟 核心修改 1：内置 10-20 国际标准空间序列 (从前到后) 🌟
    % =====================================================================
standard_1020 = {'FP1','FPZ','FP2', ...                      % 极前额
                     'AF3','AFZ','AF4', ...          % 前额
                     'F7','F5','F3','F1','FZ','F2','F4','F6','F8', ... % 额叶
                     'FC5','FC3','FC1','FCZ','FC2','FC4','FC6', ... % 额中
                     'T3','C5','C3','C1','CZ','C2','C4','C6','T4', ... % 中央/颞
                     'CP5','CP3','CP1','CPZ','CP2','CP4','CP6', ... % 顶中
                     'T5','P7','P5','P3','P1','PZ','P2','P4','P6','P8','T6', ... % 顶叶
                     'PO3','POZ','PO4', ...          % 顶枕
                     'O1','OZ','O2'};
    % 寻找当前通道在标准字典中的位置索引
    [~, loc] = ismember(upper(target_chans), standard_1020);
    
    % 对于某些不在字典里的奇葩通道，统一排到最后
    max_loc = length(standard_1020) + 1;
    loc(loc == 0) = max_loc : (max_loc + sum(loc==0) - 1);
    
    % 按空间物理位置 (前 -> 后) 排序
    [~, sort_idx] = sort(loc, 'ascend');
    
    sorted_erp = mean_erp(sort_idx, :);
    sorted_chans = target_chans(sort_idx);
    sorted_times = trough_times(sort_idx); % 波谷时间也跟着重新排序
    
    % =====================================================================
    % 5. 绘制瀑布图
    % =====================================================================
    figure('Visible', 'off','Color', 'w', 'Position', [200, 100, 600, 900]); 
    hold on;
    
    offset_step = max(abs(mean_erp(:))) * 0.8; 
    
    % 🌟 核心修改 2：反转 Y 轴坐标，让第一名 (Fp1) 画在最上面，O2 画在最下面 🌟
    y_positions = (num_chans-1 : -1 : 0) * offset_step; 
    
    % 5.1 画红色高亮阴影带 (现在它会展示真实的传播路径)
    shade_width = 30; 
    left_bound = sorted_times - shade_width;
    right_bound = sorted_times + shade_width;
    
    poly_x = [left_bound, fliplr(right_bound)];
    poly_y = [y_positions, fliplr(y_positions)];
    
    patch(poly_x, poly_y, [0.95 0.6 0.5], 'FaceAlpha', 0.5, 'EdgeColor', 'none');
    plot(left_bound, y_positions, 'r--', 'LineWidth', 1.5, 'Color', [0.8 0.3 0.2]);
    plot(right_bound, y_positions, 'r--', 'LineWidth', 1.5, 'Color', [0.8 0.3 0.2]);
    
% 5.2 叠加绘制波形线条 与 通道标签
    for i = 1:num_chans
        y_data = sorted_erp(i, :) + y_positions(i); 
        plot(time_vec, y_data, 'k', 'LineWidth', 1.5);
        
        text(-480, y_positions(i), sorted_chans{i}, ...
            'HorizontalAlignment', 'right', ...
            'VerticalAlignment', 'middle', ...
            'FontSize', 9, 'FontWeight', 'bold');
    end
    
    % =====================================================================
    % 🌟 新增：画一条连接所有 Trough (波谷) 的黑色实线，并打上圆点标记 🌟
    % =====================================================================
    % 画黑色粗实线连线
    plot(sorted_times, y_positions, 'k-', 'LineWidth', 2.5);
    % 在每个通道的波谷位置画一个实心小黑点，看起来更具科研质感
    plot(sorted_times, y_positions, 'ko', 'MarkerSize', 4, 'MarkerFaceColor', 'k');
    % =====================================================================

    % 5.3 图表美化与比例尺
    axis off;
    
    % 5.3 图表美化与比例尺
    axis off; 
    
    % 修改侧边标签：明确提示这是按空间分布排序的
    text(-580, y_positions(round(num_chans/2)), 'Anterior \rightarrow Posterior', ...
        'Rotation', 90, 'HorizontalAlignment', 'center', 'FontSize', 14, 'FontWeight', 'bold');
    
    annotation('textarrow', [0.45 0.55], [0.1 0.1], 'String', 'Time', ...
        'FontSize', 12, 'FontWeight', 'bold', 'HeadStyle', 'plain');

    bar_x = 200; 
    bar_y = -offset_step * 3; 
    
% --- 比例尺绘制 ---
    time_len = 200; % 横向代表 200ms
    amp_len = 200;  % 🌟 强制将纵向电压比例尺设定为精确的 200 μV 🌟
    
    % 1. 画横向时间线 (200 ms)
    plot([bar_x, bar_x + time_len], [bar_y, bar_y], 'k', 'LineWidth', 2.5);
    text(bar_x + time_len/2, bar_y - offset_step*1.5, '200 ms', 'HorizontalAlignment', 'center', 'FontSize', 12);
    
    % 2. 画纵向电压线 (200 μV)
    plot([bar_x + time_len, bar_x + time_len], [bar_y, bar_y + amp_len], 'k', 'LineWidth', 2.5);
    % 直接写死 '200 \muV'
    text(bar_x + time_len + 50, bar_y + amp_len/2, '200 \muV', ...
        'Rotation', 90, 'HorizontalAlignment', 'center', 'FontSize', 12);
    
    xlim([-580 500]);
    ylim([bar_y - offset_step*2, y_positions(1) + offset_step*2]);
    
    title(sprintf('Anterior-to-Posterior Traveling SOs (Sub: %s, N=%d)', sub, valid_wave_count), ...
        'FontSize', 14, 'FontWeight', 'bold', 'Units', 'normalized', 'Position', [0.5, 1.02, 0]);
    
    % 保存图片
    save_path = fullfile(so_folder, sprintf('%s_Global_SO_Waterfall_AnteriorPosterior.png', sub));
    saveas(gcf, save_path);
    close(gcf);
    
    % 6. 保存全脑底层数据 (按空间排序后的输出)
    disp('正在保存空间排序后的 ERP 波形底层数据...');
    erp_table = table(time_vec', 'VariableNames', {'Time_ms'});
    for c = 1:num_chans
        col_name = matlab.lang.makeValidName(sorted_chans{c});
        erp_table.(col_name) = sorted_erp(c, :)';
    end
    save_csv_path = fullfile(so_folder, sprintf('%s_Global_SO_ERP_data.csv', sub));
    writetable(erp_table, save_csv_path);
    disp(['✅ 瀑布图绘制完毕，纯脑电波形数据已导出至 CSV: ', save_csv_path]);
end