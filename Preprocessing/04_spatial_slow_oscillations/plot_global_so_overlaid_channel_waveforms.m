function plot_global_so_overlaid_channel_waveforms(current_file, path_all, data_lphp, so_Classification, target_chans)
% =========================================================================
% Global 慢波波形叠加平均 (Grand Average ERP)
% 功能：提取所有 Global 慢波，在指定通道上叠加平均，直观展示行波的时间延迟
% =========================================================================

    % 如果没有指定通道，默认选取一条从前向后的经典中轴线
    if nargin < 5
        target_chans = {'Fpz', 'Fz', 'Cz', 'Pz', 'Oz'}; 
    end

    % 0. 基础设置
    [~, sub_filename] = fileparts(current_file);
    sub = regexp(sub_filename, 'sub-\d+', 'match', 'once');
    if isempty(sub); sub = sub_filename; end
    
    so_folder = fullfile(path_all.prep, sub); 
    if ~exist(so_folder, 'dir'); mkdir(so_folder); end

    srate = data_lphp.fsample;
    chans = data_lphp.label;

    % 1. 匹配并校验通道
    [~, chan_idx] = ismember(target_chans, chans);
    valid_chans = chan_idx > 0;
    chan_idx = chan_idx(valid_chans);
    target_chans = target_chans(valid_chans);
    num_chans = length(target_chans);

    if num_chans == 0
        error('指定的通道在数据中都不存在，请检查通道名称！');
    end

    % 2. 提取所有 Global 慢波的样本点
    disp(['正在提取被试 ', sub, ' 的 Global 慢波并切分 Epoch...']);
    idx_Global = strcmp(so_Classification.type, 'Global') & ...
                (strcmp(so_Classification.stage, 'NREM2') | strcmp(so_Classification.stage, 'NREM3'));
    global_troughs = so_Classification.trough_samples(idx_Global);
    num_waves = length(global_troughs);

    % 定义截取窗口 (-1 秒 到 +1 秒)
    win_s = 1.0;
    win_pts = round(win_s * srate);
    time_vec = linspace(-win_s, win_s, 2*win_pts + 1) * 1000; % 转换为毫秒

    % 初始化 ERP 矩阵 (通道数 x 时间点数 x 慢波个数)
    erp_data = nan(num_chans, 2*win_pts + 1, num_waves);

    % 3. 逐个慢波切片
    valid_wave_count = 0;
    for w = 1:num_waves
        ref_pt = global_troughs(w);
        start_pt = ref_pt - win_pts;
        end_pt = ref_pt + win_pts;

        if start_pt < 1 || end_pt > size(data_lphp.trial{1}, 2)
            continue; % 越界跳过
        end

        valid_wave_count = valid_wave_count + 1;
        for c = 1:num_chans
            erp_data(c, :, valid_wave_count) = data_lphp.trial{1}(chan_idx(c), start_pt:end_pt);
        end
    end

    % 4. 计算叠加平均 (沿着第三个维度 '慢波个数' 求平均)
    mean_erp = nanmean(erp_data(:, :, 1:valid_wave_count), 3);

    % =====================================================================
    % 5. 绘制超高颜值的叠加平均波形图
% =====================================================================
    % 5. 绘制超高颜值的叠加平均波形图
    % =====================================================================
    figure('Color', 'w', 'Position', [150, 150, 900, 600]);
    
    % 为了体现“从前向后”，我们用渐变色：蓝(前额)->青->绿->黄->红(后枕)
    colors = jet(num_chans); 
    
    hold on;
    trough_times = zeros(1, num_chans);
    
    % 🌟 核心修复 1：创建一个数组，专门用来存放“线”的句柄
    h_lines = gobjects(1, num_chans); 
    
    for c = 1:num_chans
        % 画出平滑的 ERP 曲线，并将句柄存入 h_lines
        h_lines(c) = plot(time_vec, mean_erp(c, :), 'LineWidth', 2.5, 'Color', colors(c,:));
        
        % ⭐️ 自动寻找中心区域 (-200 到 +200ms) 的真实波谷，打上星星标记
        search_idx = find(time_vec >= -200 & time_vec <= 200);
        [min_amp, min_loc] = min(mean_erp(c, search_idx));
        actual_min_time = time_vec(search_idx(min_loc));
        trough_times(c) = actual_min_time;
        
        % 在波谷处画一个大星星 (不需要存句柄，图例就不会抓它)
        plot(actual_min_time, min_amp, 'p', 'MarkerSize', 12, 'MarkerFaceColor', colors(c,:), 'MarkerEdgeColor', 'k');
    end

    % 辅助参考线
    xline(0, 'k--', 'LineWidth', 1.5, 'Alpha', 0.5); % 对齐的 0ms 基准线
    yline(0, 'k-', 'LineWidth', 1, 'Alpha', 0.5);    % 0 μV 基线

    title(sprintf('Traveling Slow Waves: Grand Average ERP (Sub: %s, N=%d)', sub, valid_wave_count), 'FontSize', 16, 'FontWeight', 'bold');
    xlabel('Time (ms)', 'FontSize', 14, 'FontWeight', 'bold');
    ylabel('Amplitude (\muV)', 'FontSize', 14, 'FontWeight', 'bold');
    
    % 🌟 核心修复 2：把存好的句柄 h_lines 传给 legend，强制只显示线条！
    legend(h_lines, target_chans, 'Location', 'northeast', 'FontSize', 12);
    
    set(gca, 'FontSize', 12, 'TickDir', 'out', 'Box', 'off', 'YDir', 'normal'); 
    xlim([-800 800]); % 放大核心区域展示

    % 提示：如果你的实验室习惯把负向波画在上面，可以把 'YDir', 'normal' 改成 'YDir', 'reverse'
    
    xlim([-800 800]); % 放大核心区域展示

    % 保存图片
    save_path = fullfile(so_folder, sprintf('%s_Global_SO_ERP_Delay.png', sub));
    saveas(gcf, save_path);
    close(gcf);
    
    % =====================================================================
    % 控制台打印硬核延迟数据
    % =====================================================================
    disp('===============================================================');
    fprintf('✅ 波形叠加完毕！共叠加了 %d 个 Global 慢波。\n', valid_wave_count);
    disp('【各通道到达波谷的精准时间】(越小的数值代表发生越早)：');
    
    % 以最早发生的通道为 0ms 基准，计算相对延迟
    [~, earliest_idx] = min(trough_times);
    base_time = trough_times(earliest_idx);
    
    for c = 1:num_chans
        delay_ms = trough_times(c) - base_time;
        fprintf('  - %-4s: 绝对时间 %6.1f ms  |  相对延迟: +%.1f ms\n', target_chans{c}, trough_times(c), delay_ms);
    end
    disp('===============================================================');
    disp(['图片已保存至: ', save_path]);
    % 6. 保存波形底层数据 (供组水平平均和 GraphPad 画图使用)
    % =====================================================================
    disp('正在保存 ERP 波形底层数据...');

    % 导出为 CSV 格式，极其方便直出给 GraphPad / Origin
    % 构建 Table，第一列是时间轴
    erp_table = table(time_vec', 'VariableNames', {'Time_ms'});
    
    % 动态添加每个通道的波形数据作为新列
    for c = 1:num_chans
        % 确保列名合法 (如 'Fp1', 'Fz')
        col_name = matlab.lang.makeValidName(target_chans{c});
        erp_table.(col_name) = mean_erp(c, :)';
    end

    save_csv_path = fullfile(so_folder, sprintf('%s_Global_SO_ERP_data.csv', sub));
    writetable(erp_table, save_csv_path);

    disp(['✅ ERP 波形数据已导出至 CSV: ', save_csv_path]);

end