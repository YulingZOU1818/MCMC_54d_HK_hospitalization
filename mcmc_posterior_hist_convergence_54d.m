function [hFig] = mcmc_posterior_hist_convergence_54d(PosteriorSamples, CI_table, convergence_metrics, llh_data, trace_data, plot_config, ...
    PosteriorSamples_converged, CI_table_converged, convergence_metrics_converged, llh_data_converged)


%% ====================== 1. 初始化与文件夹创建（核心：统一存储路径） ======================
% 基础路径配置（可在initial_model中修改，无需改此文件）
if ~exist('plot_config', 'var') || isempty(plot_config)
    plot_config = struct();
    plot_config.n_params = length(PosteriorSamples.Properties.VariableNames) - 1; % 排除LLH列
    plot_config.est_range_ids = 1; % 默认区间ID
    plot_config.est_range = [1, plot_config.n_params]; % 默认参数区间
end
n_params = height(CI_table);
vars = PosteriorSamples.Properties.VariableNames(1:end-1); % 排除LLH列
burnIn = trace_data.burnIn;

% 判断是否收敛（核心标记）
is_converged = ~isempty(PosteriorSamples_converged) && ~isempty(convergence_metrics_converged) && ~isempty(llh_data_converged);
if is_converged
    converge_step = llh_data_converged.converge_step;
    fprintf('✅ 检测到收敛后样本，将绘制全样本+收敛后样本两类图（收敛步：%d）\n', converge_step);
else
    fprintf('ℹ️  未检测到有效收敛后样本，仅绘制全样本图\n');
end

% 1.1 创建统一存储文件夹（日期+编码）
folderPath = 'D:/hospitalization_MCMC_project_20260829/result';
if ~exist(folderPath, 'dir')
    mkdir(folderPath);
end
datePrefix = datestr(now(),'yyyymmdd');

% 扫描同日期前缀文件夹，生成3位编码
existingFolders = dir(fullfile(folderPath, [datePrefix, '_*']));
existingFolders = existingFolders([existingFolders.isdir]);
maxNum = 0;
if ~isempty(existingFolders)
    for i = 1:length(existingFolders)
        folderName = existingFolders(i).name;
        numStr = strrep(folderName, [datePrefix, '_'], '');
        if ~isempty(numStr) && ~isnan(str2double(numStr))
            maxNum = max(maxNum, str2double(numStr));
        end
    end
end
nextNum = maxNum + 1;
numCode = sprintf('%03d', nextNum);
saveFolder = fullfile(folderPath, [datePrefix, '_', numCode]);
if ~exist(saveFolder,'dir')
    mkdir(saveFolder);
    disp(['✅ 成功创建结果文件夹：', saveFolder]);
else
    disp(['ℹ️  文件夹已存在：', saveFolder]);
end
timeStamp = datestr(now(), 'HHMMSS');

%% ====================== 2. 保存核心数据文件 ======================
% 2.1 保存全样本CI_table
ciMatFileName = ['CI_table_全样本_', datePrefix, '_', numCode, '_', timeStamp, '.mat'];
ciExcelFileName = ['CI_table_全样本_', datePrefix, '_', numCode, '_', timeStamp, '.xlsx'];
save(fullfile(saveFolder, ciMatFileName), 'CI_table');
writetable(CI_table, fullfile(saveFolder, ciExcelFileName));
fprintf('✅ 全样本CI_table已保存：%s\n', fullfile(saveFolder, ciMatFileName));

% 2.2 保存全样本PosteriorSamples（大文件优化）
postMatFileName = ['PosteriorSamples_全样本_', datePrefix, '_', numCode, '_', timeStamp, '.mat'];
postExcelFileName = ['PosteriorSamples_全样本_', datePrefix, '_', numCode, '_', timeStamp, '.xlsx'];
save(fullfile(saveFolder, postMatFileName), 'PosteriorSamples', '-v7');

% Excel降采样（避免卡顿）
postSamplesExport = PosteriorSamples;
% sampleSize = height(postSamplesExport);
% if sampleSize > 100000
%     idx = randi(sampleSize, 100000, 1);
%     postSamplesExport = postSamplesExport(idx, :);
%     fprintf('⚠️  全样本PosteriorSamples降采样到10万行保存至Excel\n');
% end
writetable(postSamplesExport, fullfile(saveFolder, postExcelFileName));
fprintf('✅ 全样本PosteriorSamples已保存：%s\n', fullfile(saveFolder, postMatFileName));


% 2.3 保存收敛后样本数据（仅当收敛时）
if is_converged
    % 保存收敛后CI_table
    ciMatFileName_conv = ['CI_table_收敛后_', datePrefix, '_', numCode, '_', timeStamp, '.mat'];
    ciExcelFileName_conv = ['CI_table_收敛后_', datePrefix, '_', numCode, '_', timeStamp, '.xlsx'];
    save(fullfile(saveFolder, ciMatFileName_conv), 'CI_table_converged');
    writetable(CI_table_converged, fullfile(saveFolder, ciExcelFileName_conv));
    fprintf('✅ 收敛后CI_table已保存：%s\n', fullfile(saveFolder, ciMatFileName_conv));

    % 保存收敛后PosteriorSamples
    postMatFileName_conv = ['PosteriorSamples_收敛后_', datePrefix, '_', numCode, '_', timeStamp, '.mat'];
    postExcelFileName_conv = ['PosteriorSamples_收敛后_', datePrefix, '_', numCode, '_', timeStamp, '.xlsx'];
    save(fullfile(saveFolder, postMatFileName_conv), 'PosteriorSamples_converged', '-v7');

    % Excel降采样
    postSamplesExport_conv = PosteriorSamples_converged;
    % sampleSize_conv = height(postSamplesExport_conv);
    % if sampleSize_conv > 100000
    %     idx_conv = randi(sampleSize_conv, 100000, 1);
    %     postSamplesExport_conv = postSamplesExport_conv(idx_conv, :);
    %     fprintf('⚠️  收敛后PosteriorSamples降采样到10万行保存至Excel\n');
    % end
    writetable(postSamplesExport_conv, fullfile(saveFolder, postExcelFileName_conv));
    fprintf('✅ 收敛后PosteriorSamples已保存：%s\n', fullfile(saveFolder, postMatFileName_conv));
end



% 2.4 单独保存收敛性指标、LLH数据、轨迹数据（每个结构体独立文件）
% -------------------- 1. 保存 convergence_metrics (全样本收敛性指标) --------------------
if exist('convergence_metrics', 'var') && ~isempty(convergence_metrics)
    convMetricsFileName = ['convergence_metrics_全样本_', datePrefix, '_', numCode, '_', timeStamp, '.mat'];
    convMetricsPath = fullfile(saveFolder, convMetricsFileName);
    save(convMetricsPath, 'convergence_metrics', '-v7.3');
    fprintf('✅ 全样本收敛性指标已保存：%s\n', convMetricsPath);
else
    fprintf('ℹ️  convergence_metrics不存在或为空，跳过保存\n');
end

% -------------------- 2. 保存 convergence_metrics_converged (收敛后收敛性指标) --------------------
if exist('convergence_metrics_converged', 'var') && ~isempty(convergence_metrics_converged)
    convMetricsConvFileName = ['convergence_metrics_收敛后_', datePrefix, '_', numCode, '_', timeStamp, '.mat'];
    convMetricsConvPath = fullfile(saveFolder, convMetricsConvFileName);
    save(convMetricsConvPath, 'convergence_metrics_converged', '-v7.3');
    fprintf('✅ 收敛后收敛性指标已保存：%s\n', convMetricsConvPath);
else
    fprintf('ℹ️  convergence_metrics_converged不存在或为空，跳过保存\n');
end

% -------------------- 3. 保存 llh_data (全样本LLH数据) --------------------
if exist('llh_data', 'var') && ~isempty(llh_data)
    llhDataFileName = ['llh_data_全样本_', datePrefix, '_', numCode, '_', timeStamp, '.mat'];
    llhDataPath = fullfile(saveFolder, llhDataFileName);
    save(llhDataPath, 'llh_data', '-v7.3');
    fprintf('✅ 全样本LLH数据已保存：%s\n', llhDataPath);
else
    fprintf('ℹ️  llh_data不存在或为空，跳过保存\n');
end

% -------------------- 4. 保存 llh_data_converged (收敛后LLH数据) --------------------
if exist('llh_data_converged', 'var') && ~isempty(llh_data_converged)
    llhDataConvFileName = ['llh_data_收敛后_', datePrefix, '_', numCode, '_', timeStamp, '.mat'];
    llhDataConvPath = fullfile(saveFolder, llhDataConvFileName);
    save(llhDataConvPath, 'llh_data_converged', '-v7.3');
    fprintf('✅ 收敛后LLH数据已保存：%s\n', llhDataConvPath);
else
    fprintf('ℹ️  llh_data_converged不存在或为空，跳过保存\n');
end

% -------------------- 5. 保存 trace_data (轨迹数据) --------------------
if exist('trace_data', 'var') && ~isempty(trace_data)
    traceDataFileName = ['trace_data_全样本_', datePrefix, '_', numCode, '_', timeStamp, '.mat'];
    traceDataPath = fullfile(saveFolder, traceDataFileName);
    save(traceDataPath, 'trace_data', '-v7.3');
    fprintf('✅ 轨迹数据已保存：%s\n', traceDataPath);
else
    fprintf('ℹ️  trace_data不存在或为空，跳过保存\n');
end

% -------------------- 6. 保存 变量名称--------------------

if exist('vars', 'var') && ~isempty(vars)
   varsFileName = ['估计参数名称_', datePrefix, '_', numCode, '_', timeStamp, '.mat'];
    varsPath = fullfile(saveFolder, varsFileName);
    save(varsPath, 'vars', '-v7.3');
    fprintf('✅ 估计参数名称已保存：%s\n', varsPath);
else
    fprintf('ℹ️  估计参数名称不存在或为空，跳过保存\n');
end






%% ====================== 3. 绘制并保存所有图片（全样本+收敛后） ======================


%% 3.1 图1：LLH趋势+标准差

% 绘制全样本LLH图
if exist('llh_data', 'var') && ~isempty(llh_data)
   hFigLLH = figure('Position', [100, 100, 1200, 800], 'Name', ['LLH分析 - 维度', num2str(n_params)]);
fontsize = 18;
 
    % 上子图：LLH趋势
    subplot(2,1,1);
   
    plot(1:length(llh_data.llh_smooth), llh_data.llh_smooth(1,:),'b-', 'LineWidth', 1.5); 
    hold on;
    plot(1:length(llh_data.llh_smooth), llh_data.llh_smooth(2,:),'r-', 'LineWidth', 1.5); 
    hold on;
    plot(1:length(llh_data.llh_smooth), llh_data.llh_smooth(3,:),'y-', 'LineWidth', 1.5); 
    hold on;
    plot(1:length(llh_data.llh_smooth), llh_data.llh_smooth(4,:),'g-', 'LineWidth', 1.5); 
    hold on;

    line([burnIn, burnIn], [min(llh_data.llh_smooth(:))-50, max(llh_data.llh_smooth(:))+100], ...
        'Color', 'c', 'LineStyle', '--','LineWidth', 1.5);   %预烧期结束

    line([llh_data.global_converge_step,llh_data.global_converge_step], ...
        [min(llh_data.llh_smooth(:))-50, max(llh_data.llh_smooth(:))+100], ...
        'Color', 'k', 'LineStyle', '--','LineWidth', 1.5)     %开始收敛

    xlabel('Number of iterations','FontSize',18);
    ylabel('Values of LLH','FontSize',fontsize);
    ylim([min(llh_data.llh_smooth(:))-50, max(llh_data.llh_smooth(:))+100]);

    legend('Chain 1','Chain 2','Chain 3','Chain 4','Burn-in','Convergence','Location', 'Northeast','NumColumns',6,'FontSize',fontsize);
    set(gca, 'FontSize', fontsize); 
   
   
    % 下子图：LLH标准差
    subplot(2,1,2);
   
    plot(1:length(llh_data.llh_std), llh_data.llh_std(1,:),'b-', 'LineWidth', 1.5); 
    hold on;
    plot(1:length(llh_data.llh_std), llh_data.llh_std(2,:),'r-', 'LineWidth', 1.5); 
    hold on;
    plot(1:length(llh_data.llh_std), llh_data.llh_std(3,:),'y-', 'LineWidth', 1.5); 
     hold on;
    plot(1:length(llh_data.llh_std), llh_data.llh_std(4,:),'g-', 'LineWidth', 1.5); 
    hold on;
   
    
   line([burnIn, burnIn], [0, max(llh_data.llh_std(:))+30], ...
        'Color', 'c', 'LineStyle', '--','LineWidth', 1.5);    %  预烧期结束
   line([llh_data.global_converge_step,llh_data.global_converge_step], ...
        [0, max(llh_data.llh_std(:))+30], 'Color', 'k', 'LineStyle', '--','LineWidth', 1.5) % 开始收敛
   % line([0, length(llh_data.llh_std)], [llh_data.llh_converge_threshold,llh_data.llh_converge_threshold], ...
   %      'Color', [0.5059 0.2353 0.5216], 'LineStyle', '--', 'LineWidth', 1.5);  %收敛标准
    

    xlabel('Number of iterations','FontSize',fontsize);
    ylabel('The standard deviations of LLH','FontSize',fontsize);
   
    legend('Chain 1','Chain 2','Chain 3','Chain 4','Burn-in','Convergence',...
        'Convergence threshold','Location', 'Northeast','FontSize',fontsize,'NumColumns',7);
    ylim([0 max(llh_data.llh_std(:))+30])
     set(gca, 'FontSize', fontsize); 

    % 保存LLH图（fig格式）
    llhFigPath = fullfile(saveFolder, ['LLH分析_维度', num2str(n_params), '_', datePrefix, '_', numCode, '.fig']);
    saveas(hFigLLH, llhFigPath);
    fprintf('✅ LLH分析图已保存：%s\n', llhFigPath);  
end



% 绘制收敛后LLH图（仅当收敛时）
if is_converged && exist('llh_data_converged', 'var') && ~isempty(llh_data_converged)
    hFigLLH = figure('Position', [100, 100, 1200, 800], 'Name', ['LLH分析 - 维度', num2str(n_params)]);
fontsize = 18;
 
    % 上子图：LLH趋势
    subplot(2,1,1);
    plot(1:length(llh_data_converged.llh_smooth), llh_data_converged.llh_smooth(1,:),'b-', 'LineWidth', 1.5); 
    hold on;
    plot(1:length(llh_data_converged.llh_smooth), llh_data_converged.llh_smooth(2,:),'r-', 'LineWidth', 1.5); 
    hold on;
    plot(1:length(llh_data_converged.llh_smooth), llh_data_converged.llh_smooth(3,:),'y-', 'LineWidth', 1.5); 
    hold on;
    % plot(1:length(llh_data_converged.llh_smooth), llh_data_converged.llh_smooth(4,:),'g-', 'LineWidth', 1.5); 
    % hold on;

    xlabel('Number of converged iterations','FontSize',18);
    ylabel('Values of LLH','FontSize',fontsize);
    ylim([min(llh_data_converged.llh_smooth(:))-50, max(llh_data_converged.llh_smooth(:))+100]);
    xlim([1,length(llh_data_converged.llh_smooth)]);

    legend('Chain 1','Chain 2','Chain 3','Location', 'Northeast','NumColumns',4,'FontSize',fontsize);
    set(gca, 'FontSize', fontsize); 
   
    
    % 下子图：LLH标准差
    subplot(2,1,2);
   
    plot(1:length(llh_data_converged.llh_std), llh_data_converged.llh_std(1,:),'b-', 'LineWidth', 1.5); 
    hold on;
    plot(1:length(llh_data_converged.llh_std), llh_data_converged.llh_std(2,:),'r-', 'LineWidth', 1.5); 
    hold on;
    plot(1:length(llh_data_converged.llh_std), llh_data_converged.llh_std(3,:),'y-', 'LineWidth', 1.5); 
    hold on;
    % plot(1:length(llh_data_converged.llh_std), llh_data_converged.llh_std(4,:),'g-', 'LineWidth', 1.5); 
    % hold on;
   
   line([0, length(llh_data_converged.llh_std)], ...
       [llh_data_converged.llh_converge_threshold,llh_data_converged.llh_converge_threshold], ...
        'Color', [0.5059 0.2353 0.5216], 'LineStyle', '--', 'LineWidth', 1.5);  %收敛标准
    

    xlabel('Number of converged iterations','FontSize',fontsize);
    ylabel('The standard deviations of LLH','FontSize',fontsize);
   
    legend('Chain 1','Chain 2','Chain 3','Convergence threshold', ...
        'Location', 'Northeast','FontSize',fontsize,'NumColumns',5);
    ylim([0 max(llh_data_converged.llh_std(:))+30]);
    xlim([1,length(llh_data_converged.llh_smooth)]);
     set(gca, 'FontSize', fontsize); 

    % 保存LLH图（fig格式）
    llhFigPath = fullfile(saveFolder, ['LLH分析（已收敛样本）_维度', num2str(n_params), '_', datePrefix, '_', numCode, '.fig']);
    saveas(hFigLLH, llhFigPath);
    fprintf('✅ LLH分析图（已收敛样本）已保存：%s\n', llhFigPath);  
end



%% 3.2 图2：R-hat
% 绘制全样本R-hat图  R-hat只和预烧期后的样本有关，与收敛样本无关
if exist('convergence_metrics', 'var') && ~isempty(convergence_metrics)
    hFigDiag = figure('Position', [400, 100, 1200, 600]);
   
    fontsize = 18;
    bar(1:n_params, convergence_metrics.R_hat, 'FaceColor', '#ADD8E6', 'EdgeColor', 'black');
    hold on;
    line([0, n_params+1], [convergence_metrics.R_hat_threshold, convergence_metrics.R_hat_threshold], ...
        'Color', 'r', 'LineStyle', '--','LineWidth', 1.5);
    xlabel('Variables','FontSize',fontsize);
    
    ylabel('Values of R-hat','FontSize',fontsize);
    % title('R-hat收敛诊断');
    legend('Values of R-hat','Threshold','Location', 'northeast','FontSize',fontsize); 
    set(gca, 'XTick', 1:n_params, 'XTickLabel', vars,'FontSize',fontsize);
   

    xlim([0, n_params+1]);
    ylim([0.8, 1.12]);

    diagFigPath = fullfile(saveFolder, ['收敛诊断R-hat(全样本采样)_维度', num2str(n_params), '_', datePrefix, '_', numCode, '.fig']);
    saveas(hFigDiag, diagFigPath);
    fprintf('✅ 收敛诊断R-hat(全样本采样)已保存：%s\n', diagFigPath);
end





% %% 3.3 图3：ACF衰减
% % 绘制全样本ACF图
% 
% fontsize = 18;
% acf_threshold = 0.05;
% n_lags = height(convergence_metrics.ACF{1,1});  
% lags = 0:(n_lags-1);  % 滞后阶数
% params_per_fig = 6;   % 每张图展示6个参数
% n_figs = ceil(n_params / params_per_fig);  % 总需要的图数
% 
% %  循环生成每张图
% for fig_idx = 1:n_figs
%     % 计算当前图要展示的参数范围
%     param_start = (fig_idx - 1) * params_per_fig + 1;
%     param_end = min(fig_idx * params_per_fig, n_params);  
%     current_params = param_start:param_end;
%     n_current_params = length(current_params);  
% 
%     % 创建新图窗
%     hFigDiag = figure('Position', [100 + (fig_idx-1)*50, 100, 1200, 900]);
% 
%     %  绘制当前图的所有参数ACF（2行3列子图）
%     for subplot_idx = 1:n_current_params
%         param_id = current_params(subplot_idx);  % 当前参数编号（如7）
%         subplot(2, 3, subplot_idx);
%         hold on;
%         line([lags(1), lags(end)], [0, 0], 'Color', 'g', 'LineStyle', '--', 'LineWidth', 1.5);
%         line([lags(1), lags(end)], [acf_threshold, acf_threshold], 'Color','r', ...
%          'LineStyle', '--', 'LineWidth', 1.5);
%         % 绘制该参数的ACF曲线
%         plot(lags, cell2mat(convergence_metrics.ACF(1,param_id)), 'b-', 'LineWidth', 1.5);
%         % 绘制0值参考线
% 
%         % legend(vars{param_id}, 'Location', 'northeast', 'FontSize', fontsize);
% 
%         % 设置子图格式
%         xlabel('Lag', 'FontSize', fontsize);
%         ylabel('ACF', 'FontSize', fontsize);
%         legend('Zero','ACF threshold',vars{param_id},'FontSize',fontsize);
%         set(gca, 'FontSize', fontsize);  
%         ylim([-0.1, 1.1]);  
%     end
% 
%     % 保存收敛诊断图（fig格式）
%     diagFigPath = fullfile(saveFolder, ['收敛诊断ACF(全样本)_维度', num2str(n_params), '_', datePrefix, '_', numCode, '_图', num2str(fig_idx), '.fig']);
%     saveas(hFigDiag, diagFigPath);
%     fprintf('✅ 收敛诊断ACF(全样本)已保存：%s\n', diagFigPath);
% end
% 
% 
% 
% % 绘制收敛后ACF图（仅当收敛时）
% if is_converged && exist('convergence_metrics_converged', 'var') && ~isempty(convergence_metrics_converged) && ~isempty(convergence_metrics_converged.ACF)
%     fontsize = 18;
% acf_threshold = 0.05;
% n_lags = height(convergence_metrics_converged.ACF{1,1});  
% lags = 0:(n_lags-1);  % 滞后阶数
% params_per_fig = 6;   % 每张图展示6个参数
% n_figs = ceil(n_params / params_per_fig);  % 总需要的图数
% 
% %  循环生成每张图
% for fig_idx = 1:n_figs
%     % 计算当前图要展示的参数范围
%     param_start = (fig_idx - 1) * params_per_fig + 1;
%     param_end = min(fig_idx * params_per_fig, n_params);  
%     current_params = param_start:param_end;
%     n_current_params = length(current_params);  
% 
%     % 创建新图窗
%     hFigDiag = figure('Position', [100 + (fig_idx-1)*50, 100, 1200, 900]);
% 
%     %  绘制当前图的所有参数ACF（2行3列子图）
%     for subplot_idx = 1:n_current_params
%         param_id = current_params(subplot_idx);  % 当前参数编号（如7）
%         subplot(2, 3, subplot_idx);
%         hold on;
%         line([lags(1), lags(end)], [0, 0], 'Color', 'g', 'LineStyle', '--', 'LineWidth', 1.5);
%         line([lags(1), lags(end)], [acf_threshold, acf_threshold], 'Color','r', ...
%          'LineStyle', '--', 'LineWidth', 1.5);
%         % 绘制该参数的ACF曲线
%         plot(lags, cell2mat(convergence_metrics_converged.ACF(1,param_id)), 'b-', 'LineWidth', 1.5);
%         % 绘制0值参考线
% 
%         % 设置子图格式
%         xlabel('Lag', 'FontSize', fontsize);
%         ylabel('ACF', 'FontSize', fontsize);
%         legend('Zero','ACF threshold',vars{param_id},'FontSize',fontsize);
%         set(gca, 'FontSize', fontsize);  
%         ylim([-0.1, 1.1]);  
%         xlim([lags(1), lags(end)]);
%     end
% 
%     % 保存收敛诊断图（fig格式）
%     diagFigPath = fullfile(saveFolder, ['收敛诊断ACF(仅收敛样本)_维度', num2str(n_params), '_', datePrefix, '_', numCode, '_图', num2str(fig_idx), '.fig']);
%     saveas(hFigDiag, diagFigPath);
%     fprintf('✅ 收敛诊断ACF(仅收敛样本)已保存：%s\n', diagFigPath);
% end
% 
% end




%% 3.4 图4：参数采样迹图
% 绘制全样本迹图
if exist('trace_data', 'var') && ~isempty(trace_data)
   
 fontsize = 18;
    % 将24条链垂直堆叠
n_chains = size(trace_data.param_traces, 1);
n_steps = size(trace_data.param_traces, 2);

trace_data_plot = [];
for c = 1:n_chains
    trace_data_plot = [trace_data_plot; squeeze(trace_data.param_traces(c,:,:))];
end

    params_per_page = 6;
    n_pages = ceil(n_params / params_per_page);
    colors = jet(n_params); 
    
    for page = 1:n_pages
        hFigTrace = figure('Position', [700, 100, 1200, 800]);
        start_param = (page - 1) * params_per_page + 1;
        end_param = min(page * params_per_page, n_params);
        plot_idx = 1;
        
        % 绘制当前页参数迹图
        for d = start_param:end_param
            subplot(2,3,plot_idx);
            plot(1:size(trace_data_plot, 1), trace_data_plot(:, d), 'LineWidth', 1.5, 'Color', colors(d,:));
            hold on;
            legend(vars{d}, 'Location', 'northeast', 'FontSize', fontsize);
            xlabel('Number of iterations','FontSize',fontsize);
            ylabel('Sampled values','FontSize',fontsize);
            ylim([min(trace_data_plot(:, d))*0.3, max(trace_data_plot(:, d))*1.6]);
            xlim([0,size(trace_data_plot, 1)]);
            set(gca, 'FontSize', fontsize);  
            plot_idx = plot_idx + 1;
        end
       
        % 补全空的子图
        while plot_idx <= 6
            subplot(2,3,plot_idx);
            axis off;
            plot_idx = plot_idx + 1;
        end
        
        traceFigPath = fullfile(saveFolder, ['参数迹图（全部样本）_维度', num2str(n_params), '_第', num2str(page), '页_', datePrefix, '_', numCode, '.fig']);
        saveas(hFigTrace, traceFigPath);
        fprintf('✅ 参数迹图（全部样本）第%d页已保存：%s\n', page, traceFigPath);
    end
end




% 绘制收敛后迹图（仅当收敛时）
if is_converged && exist('trace_data', 'var') && ~isempty(trace_data)
    % 构造收敛后迹图数据（仅保留收敛步后的轨迹）
    fontsize = 18;
    % 将24条链垂直堆叠
n_chains = size(trace_data.param_traces, 1);
n_steps = size(trace_data.param_traces, 2);
trace_data_plot = [];
for c = 1:n_chains
    trace_data_plot = [trace_data_plot; squeeze(trace_data.param_traces(c,:,:))];
end
    params_per_page = 6;
    n_pages = ceil(n_params / params_per_page);
    colors = jet(n_params);
    
    for page = 1:n_pages
        hFigTrace = figure('Position', [700, 100, 1200, 800]);
        start_param = (page - 1) * params_per_page + 1;
        end_param = min(page * params_per_page, n_params);
        plot_idx = 1;
        
        % 绘制当前页参数迹图
        for d = start_param:end_param
            subplot(2,3,plot_idx);
            plot(1:(size(trace_data_plot, 1)-llh_data.global_converge_step), trace_data_plot(llh_data.global_converge_step+1:end, d), 'LineWidth', 1.5, 'Color', colors(d,:));
            hold on;
            legend(vars{d}, 'Location', 'northeast', 'FontSize', fontsize);
            xlabel('Number of converged iterations','FontSize',fontsize);
            ylabel('Sampled values','FontSize',fontsize);
            ylim([min(trace_data_plot(:, d))*0.3, max(trace_data_plot(:, d))*1.6]);
            xlim([1,size(trace_data_plot, 1)-llh_data.global_converge_step]);
            set(gca, 'FontSize', fontsize);  
            plot_idx = plot_idx + 1;
        end
       
        % 补全空的子图
        while plot_idx <= 6
            subplot(2,3,plot_idx);
            axis off;
            plot_idx = plot_idx + 1;
        end
        
        % 总标题
        % sgtitle(['参数迹图（维度', num2str(n_params), '，第', num2str(page), '/', num2str(n_pages), '页）'], 'FontSize', 12);
        
        % 保存迹图（fig格式）
        traceFigPath = fullfile(saveFolder, ['参数迹图（仅收敛样本）_维度', num2str(n_params), '_第', num2str(page), '页_', datePrefix, '_', numCode, '.fig']);
        saveas(hFigTrace, traceFigPath);
        fprintf('✅ 参数迹图（仅收敛样本）第%d页已保存：%s\n', page, traceFigPath);
    end
end






%% 3.5 图5：参数后验直方图
% 绘制全样本（Brun-in之后的）直方图

% posterior = table2array(PosteriorSamples(:, 1:n_params)); % 排除LLH列
% params_per_page = 6;
% 
% n_pages = ceil(n_params / params_per_page);
% 
% for page = 1:n_pages
%     fontsize = 18;
%     % 新建直方图窗口（每页一个窗口）
%     hFigHist = figure('Position', [400, 200, 1200, 800]);
%     start_param = (page - 1) * params_per_page + 1;
%     end_param = min(page * params_per_page, n_params);
%     plot_idx = 1;
%     nBins = 61;
% 
%     % 绘制当前页直方图
%     for d = start_param:end_param
%         subplot(2,3,plot_idx);
%         data = posterior(:, d);
%         minn = min(data);
%         maxx = max(data);
%         sampleBins = linspace(minn, maxx, nBins);
%         counts = histcounts(data, sampleBins);
%         bar(sampleBins(1:end-1), counts/sum(counts), 'k'); % 归一化直方图
%         legend(vars{d},"FontSize",fontsize)
%         xlabel('Values of variable',"FontSize",fontsize);
%         ylabel('The probability density',"FontSize",fontsize);
%         ylim([0,min(1,max(counts/sum(counts)))*1.4]);
%         set(gca, 'FontSize', fontsize);
%         % title(['参数', num2str(d), ' 后验分布']);
%         grid on;
%         plot_idx = plot_idx + 1;
%     end
% 
%     % 补全空的子图
%     while plot_idx <= 6
%         subplot(2,3,plot_idx);
%         axis off;
%         plot_idx = plot_idx + 1;
%     end
% 
%     % 总标题
%     % sgtitle(['参数后验直方图（维度', num2str(n_params), '，第', num2str(page), '/', num2str(n_pages), '页）'], 'FontSize', 12);
% 
%     % 保存直方图（fig格式）
%     % 先确保关键变量为标量且非空（防错）
% if ~isscalar(n_params) || ~isscalar(page) || isempty(datePrefix) || isempty(numCode)
%     warning('文件名变量格式错误（非标量/空值），无法保存！');
% else
%     % 统一用strcat拼接字符串（避免vertcat报错）
%     histFigPath = fullfile(saveFolder, strcat('参数直方图（Brun-in之后）_维度', num2str(n_params), '_第', num2str(page), '页_', datePrefix, '_', numCode, '.fig'));
%     saveas(hFigHist, histFigPath);
%     fprintf('✅ 参数直方图（Brun-in之后）第%d页已保存：%s\n', page, histFigPath);
% end
% end 

%% 3.5 图5：参数后验直方图（学术规范版）
posterior = table2array(PosteriorSamples(:, 1:n_params)); % 排除LLH列
params_per_page = 6;
n_pages = ceil(n_params / params_per_page);
colors = jet(n_params);
for page = 1:n_pages
    fontsize = 18;
    hFigHist = figure('Position', [400, 200, 1200, 800]);
    start_param = (page - 1) * params_per_page + 1;
    end_param = min(page * params_per_page, n_params);
    plot_idx = 1;
    nBins = 61;

    % 绘制当前页直方图
    for d = start_param:end_param
        
        subplot(2,3,plot_idx);
        data = posterior(:, d);
        minn = min(data);
        maxx = max(data);
        sampleBins = linspace(minn, maxx, nBins);
        counts = histcounts(data, sampleBins);
        
        % ===== 核心修改：计算概率密度（PDF）=====
        bin_width = sampleBins(2) - sampleBins(1); % 区间宽度
        pdf_values = counts / sum(counts) / bin_width; % 密度 = 概率 / 宽度
        
            % 方式1：仅填充色用jet配色，边框黑色（推荐，对比清晰）
            hBar = bar(sampleBins(1:end-1), pdf_values, 'BarWidth', 0.8);
            hBar.FaceColor = colors(d,:); % 填充色：当前参数对应的jet颜色
            hBar.EdgeColor = colors(d,:); % 边框色：黑色（可选，增强轮廓）
            hBar.FaceAlpha = 0.8; % 透明度

        % bar(sampleBins(1:end-1), pdf_values, 'k', 'BarWidth', 0.8, 'FaceAlpha', 0.8,'FaceColor', colors(d,:)); % 绘制PDF直方图
        legend(vars{d},"FontSize",fontsize)
        xlabel('Sampled values',"FontSize",fontsize);
        ylabel('Probability Density',"FontSize",fontsize); % 标注匹配PDF
        ylim([0, max(pdf_values)*1.4]); 
        set(gca, 'FontSize', fontsize);

        plot_idx = plot_idx + 1;
    end

    % 补全空的子图
    while plot_idx <= 6
        subplot(2,3,plot_idx);
        axis off;
        plot_idx = plot_idx + 1;
    end

    % 保存直方图（防错逻辑保留）
    if ~isscalar(n_params) || ~isscalar(page) || isempty(datePrefix) || isempty(numCode)
        warning('文件名变量格式错误（非标量/空值），无法保存！');
    else
        histFigPath = fullfile(saveFolder, strcat('参数直方图（Brun-in之后）_维度', num2str(n_params), '_第', num2str(page), '页_', datePrefix, '_', numCode, '.fig'));
        saveas(hFigHist, histFigPath);
        fprintf('✅ 参数直方图（Brun-in之后）第%d页已保存：%s\n', page, histFigPath);
    end
end 


% 绘制收敛后直方图（仅当收敛时）
if is_converged
    posterior_convergence = table2array(PosteriorSamples_converged(:, 1:n_params)); % 排除LLH列
    params_per_page = 6;
    n_pages = ceil(n_params / params_per_page);
    colors = jet(n_params);
    for page = 1:n_pages
        fontsize = 18;
        % 新建直方图窗口（每页一个窗口）
        hFigHist = figure('Position', [400, 200, 1200, 800]);
        start_param = (page - 1) * params_per_page + 1;
        end_param = min(page * params_per_page, n_params);
        plot_idx = 1;
        nBins = 61;

        % 绘制当前页直方图
        for d = start_param:end_param
            subplot(2,3,plot_idx);
            data = posterior_convergence(:, d);
            minn = min(data);
            maxx = max(data);
            sampleBins = linspace(minn, maxx, nBins);
            counts = histcounts(data, sampleBins);
            
            % ===== 核心修改：计算概率密度（PDF）=====

     

            bin_width = sampleBins(2) - sampleBins(1); % 计算每个区间的宽度
            pdf_values = counts / sum(counts) / bin_width; % PDF = 归一化频率 / 区间宽度
            
            
            % 方式1：仅填充色用jet配色，边框黑色（推荐，对比清晰）
            hBar = bar(sampleBins(1:end-1), pdf_values, 'BarWidth', 0.8);
            hBar.FaceColor = colors(d,:); % 填充色：当前参数对应的jet颜色
            hBar.EdgeColor = colors(d,:); % 边框色：黑色（可选，增强轮廓）
            hBar.FaceAlpha = 0.8; % 透明度
            % 绘制PDF直方图（黑色，可根据需求调整颜色/透明度）
            % bar(sampleBins(1:end-1), pdf_values, 'k', 'BarWidth', 0.8, 'FaceAlpha', 0.8); 
            
            % 标注与格式优化
            legend(vars{d},"FontSize",fontsize);
            xlabel('Sampled values',"FontSize",fontsize);
            ylabel('Probability Density',"FontSize",fontsize); % 修正标注（英文更适配论文）
            % 取消Y轴强制≤1的限制，保留PDF真实取值
            ylim([0, max(pdf_values)*1.4]); 
            set(gca, 'FontSize', fontsize);

            plot_idx = plot_idx + 1;
        end

        % 补全空的子图
        while plot_idx <= 6
            subplot(2,3,plot_idx);
            axis off;
            plot_idx = plot_idx + 1;
        end

        % 保存直方图（fig格式）
        % 先确保关键变量为标量且非空（防错）
        if ~isscalar(n_params) || ~isscalar(page) || isempty(datePrefix) || isempty(numCode)
            warning('文件名变量格式错误（非标量/空值），无法保存！');
        else
            % 统一用strcat拼接字符串（避免vertcat报错）
            histFigPath = fullfile(saveFolder, strcat('参数直方图（收敛之后）_维度', num2str(n_params), '_第', num2str(page), '页_', datePrefix, '_', numCode, '.fig'));
            saveas(hFigHist, histFigPath);
            fprintf('✅ 参数直方图（收敛之后）第%d页已保存：%s\n', page, histFigPath);
        end
    end 
end


end