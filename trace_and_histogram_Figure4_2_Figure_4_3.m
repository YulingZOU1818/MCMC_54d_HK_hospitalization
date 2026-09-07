% clear all;
% clc; close all;
% 
% % ========== 加载数据 ==========
% load result\20260831_001\PosteriorSamples_全样本_20260831_001_143331.mat
% 
% 
% vars = {'\alpha^{\ity,non}',    '\alpha^{\itm,non}',     '\alpha^{\ite,non}',...
%         '\alpha^{\ity,cr}',    '\alpha^{\itm,cr}',     '\alpha^{\ite,cr}', ...
%         '\tau^{\ity,non}_0', '\tau^{\itm,non}_0',  '\tau^{\ite,non}_0',...
%         '\tau^{\ity,cr}_0', '\tau^{\itm,cr}_0',  '\tau^{\ite,cr}_0', ...
%         '\it{hp}^{\ity,non}_2',  '\it{hp}^{\itm,non}_2',   '\it{hp}^{\ite,non}_2',...
%         '\it{hp}^{\ity,cr}_2',  '\it{hp}^{\itm,cr}_2',   '\it{hp}^{\ite,cr}_2', ...
%         '\tau^{\ity,non}_2', '\tau^{\itm,non}_2',  '\tau^{\ite,non}_2',...
%         '\tau^{\ity,cr}_2', '\tau^{\itm,cr}_2',  '\tau^{\ite,cr}_2', ...
%         '\it{hp}^{\ity,non}_3',  '\it{hp}^{\itm,non}_3',   '\it{hp}^{\ite,non}_3',...
%         '\it{hp}^{\ity,cr}_3',  '\it{hp}^{\itm,cr}_3',   '\it{hp}^{\ite,cr}_3', ...
%         '\tau^{\ity,non}_3', '\tau^{\itm,non}_3',  '\tau^{\ite,non}_3',...
%         '\tau^{\ity,cr}_3', '\tau^{\itm,cr}_3',  '\tau^{\ite,cr}_3',...
%         '\omega^{\ity,non}_2', '\omega^{\itm,non}_2',  '\omega^{\ite,non}_2',...
%         '\omega^{\ity,cr}_2', '\omega^{\itm,cr}_2',  '\omega^{\ite,cr}_2',...
%         '\omega^{\ity,non}_3', '\omega^{\itm,non}_3',  '\omega^{\ite,non}_3',...
%         '\omega^{\ity,cr}_3', '\omega^{\itm,cr}_3',  '\omega^{\ite,cr}_3',...
%         '\it{ad}^{\ity,non}',  '\it{ad}^{\itm,non}',   '\it{ad}^{\ite,non}',...
%         '\it{ad}^{\ity,cr}',  '\it{ad}^{\itm,cr}',   '\it{ad}^{\ite,cr}'};
% 
% 
% % ========== 绘图配置 ==========
% fontsize = 30;
% label_offset = -0.225;    
% abcd_offset  = -0.265;
% colors = jet(12);
% 
% param_names = vars;  % 你的 1x48 参数名称
% samples_all = table2array(PosteriorSamples(:, 1:54));
% 
% % ========== 4行×3列 子图位置 ==========
% % 子图位置参数（归一化单位，[左 下 宽 高]）
% 
% pos1  = [0.10, 0.817, 0.22, 0.18];
% pos2  = [0.40, 0.817, 0.22, 0.18];
% pos3  = [0.70, 0.817, 0.22, 0.18];
% 
% pos4  = [0.10, 0.562, 0.22, 0.18];
% pos5  = [0.40, 0.562, 0.22, 0.18];
% pos6  = [0.70, 0.562, 0.22, 0.18];
% 
% pos7  = [0.10, 0.307, 0.22, 0.18];
% pos8  = [0.40, 0.307, 0.22, 0.18];
% pos9  = [0.70, 0.307, 0.22, 0.18];
% 
% pos10 = [0.10, 0.052, 0.22, 0.18];
% pos11 = [0.40, 0.052, 0.22, 0.18];
% pos12 = [0.70, 0.052, 0.22, 0.18];
% 
% label_names = {'A','B','C','D','E','F','G','H','I','J','K','L'};
% 
% %%  ========== 采样迹图 ==========
% 
% fig_handles = [];
% % ========== 绘制 4 张图，每张 12 个参数 ==========
% for fig_idx = 1:4
%     fig = figure('Position', [100, 50, 2000, 3000], 'Units', 'pixels');
%     fig_handles = [fig_handles, fig];  % 保存句柄
% 
%     start_param = (fig_idx-1)*12 + 1;
%     end_param   = fig_idx*12;
% 
%     for d = 1:12
%         param_idx = start_param + d - 1;
% 
%         ax = axes('Position', eval(['pos' num2str(d)]));
% 
%         % 轨迹图
%         plot(1:size(samples_all,1), samples_all(:,param_idx),'LineWidth',1, 'Color', colors(d,:));
%         hold on;
% 
% 
% 
% 
%         % 图例
%         legend(param_names{param_idx}, 'Interpreter','tex','Location','northeast', ...
%                'FontSize',fontsize,'FontName','Times New Roman');
% 
%         % 坐标轴标签
%         xlabel('Converged iterations', ...
%                'FontSize',fontsize,'FontName','Times New Roman');
% 
%         ylabel('Sampled values','FontSize',fontsize, 'FontName','Times New Roman', ...
%                'Units','normalized','Position', [label_offset, 0.5, 0]);
% 
%         % 范围
%         xlim([1, size(samples_all,1)]);
%         ylim([min(samples_all(:,param_idx))*0.7, max(samples_all(:,param_idx))*1.3]);
%         set(gca,'FontSize',fontsize,'FontName','Times New Roman');
% 
%         % X 轴刻度（你要的 10 20 30 40 万）
%         xticks([200000, 400000, 600000]);
%         xticklabels({'20','40','60'});
% 
%         % X 轴单位
%         text(1.18, -0.03, '\times10^4','Units','normalized', ...
%              'HorizontalAlignment','right','VerticalAlignment','middle', ...
%              'FontSize',fontsize, 'FontName','Times New Roman');
% 
%         % ABCD 标号
%         text(abcd_offset, 1, label_names{d},'Units','normalized', ...
%             'FontSize',fontsize,'FontWeight','bold','FontName','Times New Roman', ...
%              'HorizontalAlignment','center','VerticalAlignment','top');
%     end
% end
% 
% % ========== 自动保存 4 张图 ==========
% output_folder = 'Thesis_figure';
% 
% for i = 1:4
%     % 拼接完整路径
%     filename_fig = fullfile(output_folder, sprintf('Figure4.2_trace_%d.fig', i));
%     filename_png = fullfile(output_folder, sprintf('Figure4.2_trace_%d.png', i));
% 
%     % 保存
%     savefig(fig_handles(i), filename_fig);
%     exportgraphics(fig_handles(i), filename_png,'Resolution', 800, 'BackgroundColor','white');
%     fprintf('✅ 已保存到文件夹：%s\n', filename_png);
% end
% 
% fprintf('\n🎉 全部 4 张图绘制完成！\n');
% 
% 
% 
% %%  ========== 采样直方图 ==========
% 
% fig_handles = [];
% % ========== 绘制 4 张图，每张 12 个参数 ==========
% for fig_idx = 1:4
%     fig = figure('Position', [100, 50, 2000, 3000], 'Units', 'pixels');
%     fig_handles = [fig_handles, fig];  % 保存句柄
% 
%     start_param = (fig_idx-1)*12 + 1;
%     end_param   = fig_idx*12;
% 
%     for d = 1:12
%         param_idx = start_param + d - 1;
% 
%         ax = axes('Position', eval(['pos' num2str(d)]));
%         current_label = label_names{d}; 
% 
%    if ismember(current_label, {'G','H','I','J','K','L'}) && (fig_idx == 1 || fig_idx == 2 || fig_idx == 3)
%     bin_count = 1000;
%    else
%     bin_count = 100;
%    end
% 
%         % 直方图
%         h = histogram(samples_all(:,param_idx),'FaceColor', colors(d,:), 'NumBins',bin_count, ...
%             'EdgeColor', colors(d,:),'LineWidth', 0.6,'FaceAlpha', 0.8,'Normalization', 'pdf');
% 
%         hold on;
% 
%         % 图例
%         legend(param_names{param_idx}, 'Interpreter','tex','Location','northeast', ...
%                'FontSize',fontsize,'FontName','Times New Roman');
% 
%         % 坐标轴标签
%         xlabel('Sampled values', 'FontSize',fontsize,'FontName','Times New Roman');
%         ylabel('Density','FontSize',fontsize,'FontName','Times New Roman', ...
%                'Units','normalized','Position', [label_offset, 0.5, 0]);
% 
%         ylim([0, max(h.Values) * 1.4]);  
%         xlim([min(samples_all(:,param_idx)), max(samples_all(:,param_idx))]);
% 
%         xl = xlim;
%         x_min = xl(1);
%         x_max = xl(2);
%         range = x_max - x_min;
% 
%         % ========== 针对图A、D、E、F的固定美化，保证刻度显示 ==========
%         if fig_idx == 1 && d == 1 % 图A
%             xticks([0.011, 0.014, 0.017]);
%             xticklabels({'1.1','1.4','1.7'});
%             text(1.25, 0.03, '\times10^{-2}','Units','normalized', ...
%                  'HorizontalAlignment','right','VerticalAlignment','middle', ...
%                  'FontSize',fontsize, 'FontName','Times New Roman');
% 
% 
%       elseif fig_idx == 1 && d == 2 % 图B
%             xticks([0.02, 0.025, 0.03]);
%             xticklabels({'2','2.5','3'});
%             text(1.25, 0.03, '\times10^{-2}','Units','normalized', ...
%                  'HorizontalAlignment','right','VerticalAlignment','middle', ...
%                  'FontSize',fontsize, 'FontName','Times New Roman');
% 
%       elseif fig_idx == 1 && d == 3 % 图C
%             xticks([0.07, 0.1, 0.13]);
%             xticklabels({'0.07','0.1','0.13'});
% 
% 
%     elseif fig_idx == 1 && d == 4 % 图D
%             xticks([4e-4, 5e-4, 6e-4, 7e-4]);
%             xticklabels({'4','5','6','7'});
%             text(1.25, 0.03, '\times10^{-4}','Units','normalized', ...
%                  'HorizontalAlignment','right','VerticalAlignment','middle', ...
%                  'FontSize',fontsize, 'FontName','Times New Roman');
% 
% 
%         elseif fig_idx == 1 && d == 5 % 图E
%             xticks([1e-3, 1.5e-3, 2e-3, 2.5e-3]);
%             xticklabels({'1','1.5','2','2.5'});
%             text(1.25, 0.03, '\times10^{-3}','Units','normalized', ...
%                  'HorizontalAlignment','right','VerticalAlignment','middle', ...
%                  'FontSize',fontsize, 'FontName','Times New Roman');
% 
% 
%         elseif fig_idx == 1 && d == 6 % 图F
%             xticks([3e-3, 4e-3, 5e-3]);
%             xticklabels({'3','4','5'});
%             text(1.25, 0.03, '\times10^{-3}','Units','normalized', ...
%                  'HorizontalAlignment','right','VerticalAlignment','middle', ...
%                  'FontSize',fontsize, 'FontName','Times New Roman');
%         else
%             % 其他图继续用你原来的规则
%             if range < 0.0008
%                 step = 0.0002;
%             elseif range < 0.008
%                 step = 0.002;
%             elseif range < 0.02
%                 step = 0.004;
%             elseif range < 0.08
%                 step = 0.01;
%             elseif range < 0.2
%                 step = 0.04;
%             elseif range < 0.5
%                 step = 0.1;
%             elseif range < 1
%                 step = 0.2;
%             elseif range < 2.5
%                 step = 0.5;
%             elseif range < 5
%                 step = 1;
%             elseif range < 10
%                 step = 2;
%             else
%                 step = 4;
%             end
% 
%             xticks(floor(x_min/step)*step : step : floor(x_max/step)*step);
% 
%             if step < 0.001
%                 xticklabels(compose('%.4e', xticks));   
%             elseif step < 0.01
%                 xticklabels(compose('%.3e', xticks));   
%             elseif step < 0.1
%                 xticklabels(compose('%.2f', xticks));   
%             elseif step < 1
%                 xticklabels(compose('%.1f', xticks));
%             else
%                 xticklabels(compose('%.0f', xticks));
%             end
%         end
% 
%         set(gca,'FontSize',fontsize,'FontName','Times New Roman');
% 
%         % ABCD 标号
%         text(abcd_offset, 1, label_names{d},'Units','normalized', ...
%             'FontSize',fontsize,'FontWeight','bold','FontName','Times New Roman', ...
%              'HorizontalAlignment','center','VerticalAlignment','top');
%     end
% end
% 
% % ========== 自动保存 4 张图到 Thesis_figure ==========
% output_folder = 'Thesis_figure';
% for i = 1:4
%     filename_fig = fullfile(output_folder, sprintf('Figure4.3_Histogram_%d.fig', i));
%     filename_png = fullfile(output_folder, sprintf('Figure4.3_Histogram_%d.png', i));
% 
%     savefig(fig_handles(i), filename_fig);
%     exportgraphics(fig_handles(i), filename_png,'Resolution', 800, 'BackgroundColor','white');
%     fprintf('✅ 直方图 %d 已保存：%s\n', i, filename_png);
% end
% 
% fprintf('\n🎉 全部 4 张直方图绘制完成！\n');









clear all;
clc; close all;
% ========== 加载数据 ==========
load result\20260831_001\PosteriorSamples_全样本_20260831_001_143331.mat



vars = {'\alpha^{\ity,non}',    '\alpha^{\itm,non}',     '\alpha^{\ite,non}',...
'\alpha^{\ity,cr}',    '\alpha^{\itm,cr}',     '\alpha^{\ite,cr}', ...
'\tau^{\ity,non}_0', '\tau^{\itm,non}_0',  '\tau^{\ite,non}_0',...
'\tau^{\ity,cr}_0', '\tau^{\itm,cr}_0',  '\tau^{\ite,cr}_0', ...
'\it{hp}^{\ity,non}_2',  '\it{hp}^{\itm,non}_2',   '\it{hp}^{\ite,non}_2',...
'\it{hp}^{\ity,cr}_2',  '\it{hp}^{\itm,cr}_2',   '\it{hp}^{\ite,cr}_2', ...
'\tau^{\ity,non}_2', '\tau^{\itm,non}_2',  '\tau^{\ite,non}_2',...
'\tau^{\ity,cr}_2', '\tau^{\itm,cr}_2',  '\tau^{\ite,cr}_2', ...
'\it{hp}^{\ity,non}_3',  '\it{hp}^{\itm,non}_3',   '\it{hp}^{\ite,non}_3',...
'\it{hp}^{\ity,cr}_3',  '\it{hp}^{\itm,cr}_3',   '\it{hp}^{\ite,cr}_3', ...
'\tau^{\ity,non}_3', '\tau^{\itm,non}_3',  '\tau^{\ite,non}_3',...
'\tau^{\ity,cr}_3', '\tau^{\itm,cr}_3',  '\tau^{\ite,cr}_3',...
'\omega^{\ity,non}_2', '\omega^{\itm,non}_2',  '\omega^{\ite,non}_2',...
'\omega^{\ity,cr}_2', '\omega^{\itm,cr}_2',  '\omega^{\ite,cr}_2',...
'\omega^{\ity,non}_3', '\omega^{\itm,non}_3',  '\omega^{\ite,non}_3',...
'\omega^{\ity,cr}_3', '\omega^{\itm,cr}_3',  '\omega^{\ite,cr}_3',...
'\it{ad}^{\ity,non}',  '\it{ad}^{\itm,non}',   '\it{ad}^{\ite,non}',...
'\it{ad}^{\ity,cr}',  '\it{ad}^{\itm,cr}',   '\it{ad}^{\ite,cr}'};



% ========== 绘图配置 ==========
fontsize = 30;
label_offset = -0.225;
abcd_offset  = -0.265;
colors = jet(12);
param_names = vars;
samples_all = table2array(PosteriorSamples(:, 1:54));
% ==========子图坐标数组，取消eval，更加稳定==========
pos_all = {
[0.10, 0.817, 0.22, 0.18],...
[0.40, 0.817, 0.22, 0.18],...
[0.70, 0.817, 0.22, 0.18],...
[0.10, 0.562, 0.22, 0.18],...
[0.40, 0.562, 0.22, 0.18],...
[0.70, 0.562, 0.22, 0.18],...
[0.10, 0.307, 0.22, 0.18],...
[0.40, 0.307, 0.22, 0.18],...
[0.70, 0.307, 0.22, 0.18],...
[0.10, 0.052, 0.22, 0.18],...
[0.40, 0.052, 0.22, 0.18],...
[0.70, 0.052, 0.22, 0.18]};


pos_6sub = {
[0.10,0.70,0.22,0.24],...
[0.40,0.70,0.22,0.24],...
[0.70,0.70,0.22,0.24],...
[0.10,0.30,0.22,0.24],...
[0.40,0.30,0.22,0.24],...
[0.70,0.30,0.22,0.24]};


label12 = {'A','B','C','D','E','F','G','H','I','J','K','L'};
label6  = {'A','B','C','D','E','F'};




%%  ========== 采样迹图 ==========
fig_handles = [];
for fig_idx = 1:5
    if fig_idx <=4
        % 前4张保持原图窗口大小
        fig = figure('Position', [100, 50, 2000, 3000], 'Units', 'pixels');
    else
        %========第5张(49–54参数)更换更小画布========
        fig = figure('Position', [120,80,2000,1200], 'Units','pixels');
    end
    fig_handles = [fig_handles, fig];
    if fig_idx<=4
        start_param=(fig_idx-1)*12+1;
        end_param=fig_idx*12;
        n_sub=12;
        pos_set=pos_all;
        lab_set=label12;
    else
        start_param=49;
        end_param=54;
        n_sub=6;
        % 重新优化6个子图坐标，适配新高度2000×1600画布
        pos_6sub = {
[0.10,0.60,0.22,0.35],...
[0.40,0.60,0.22,0.35],...
[0.70,0.60,0.22,0.35],...
[0.10,0.13,0.22,0.35],...
[0.40,0.13,0.22,0.35],...
[0.70,0.13,0.22,0.35]};

        pos_set=pos_6sub;
        lab_set=label6;
    end
    for d=1:n_sub
        param_idx=start_param+d-1;
        ax=axes('Position',pos_set{d});
        plot(1:size(samples_all,1), samples_all(:,param_idx),'LineWidth',1, 'Color', colors(d,:));
        hold on;
        legend(param_names{param_idx}, 'Interpreter','tex','Location','northeast', ...
            'FontSize',fontsize,'FontName','Times New Roman');
        xlabel('Converged iterations', ...
            'FontSize',fontsize,'FontName','Times New Roman');
        ylabel('Sampled values','FontSize',fontsize, 'FontName','Times New Roman', ...
            'Units','normalized','Position', [label_offset, 0.5, 0]);
        xlim([1, size(samples_all,1)]);
        ylim([min(samples_all(:,param_idx))*0.7, max(samples_all(:,param_idx))*1.3]);
        set(gca,'FontSize',fontsize,'FontName','Times New Roman');
        xticks([200000, 400000, 600000]);
        xticklabels({'20','40','60'});
        text(1.18, -0.03, '\times10^4','Units','normalized', ...
            'HorizontalAlignment','right','VerticalAlignment','middle', ...
            'FontSize',fontsize, 'FontName','Times New Roman');
        text(abcd_offset, 1, lab_set{d},'Units','normalized', ...
            'FontSize',fontsize,'FontWeight','bold','FontName','Times New Roman', ...
            'HorizontalAlignment','center','VerticalAlignment','top');
    end
end

% ========== 保存迹图5张 ==========
output_folder = 'Thesis_figure';
for i = 1:5
    filename_fig = fullfile(output_folder, sprintf('Figure4.2_trace_%d.fig', i));
    filename_png = fullfile(output_folder, sprintf('Figure4.2_trace_%d.png', i));
    savefig(fig_handles(i), filename_fig);
    exportgraphics(fig_handles(i), filename_png,'Resolution', 800, 'BackgroundColor','white');
    fprintf('✅ Trace %d saved：%s\n', i, filename_png);
end
fprintf('\n🎉全部迹图绘制完成！\n');





%%  ========== 采样直方图 ==========
fig_handles = [];
for fig_idx = 1:5
    if fig_idx <=4
        fig = figure('Position', [100, 50, 2000, 3000], 'Units', 'pixels');
    else
        %第5张单独缩小画布高度
        fig = figure('Position', [120,80,2000,1200], 'Units','pixels');
    end
    fig_handles = [fig_handles, fig];
    if fig_idx<=4
        start_param=(fig_idx-1)*12+1;
        end_param=fig_idx*12;
        n_sub=12;
        pos_set=pos_all;
        lab_set=label12;
    else
        start_param=49;
        end_param=54;
        n_sub=6;
        %适配2000×1200画布的6个子图坐标
         pos_6sub = {
[0.10,0.60,0.22,0.35],...
[0.40,0.60,0.22,0.35],...
[0.70,0.60,0.22,0.35],...
[0.10,0.13,0.22,0.35],...
[0.40,0.13,0.22,0.35],...
[0.70,0.13,0.22,0.35]};
        pos_set=pos_6sub;
        lab_set=label6;
    end
    for d=1:n_sub
        param_idx=start_param+d-1;
        ax=axes('Position',pos_set{d});
        current_label = lab_set{d};
        if ismember(current_label, {'G','H','I','J','K','L'}) && (fig_idx == 1 || fig_idx == 2 || fig_idx == 3)
            bin_count = 1000;
        else
            bin_count = 100;
        end
        h = histogram(samples_all(:,param_idx),'FaceColor', colors(d,:), 'NumBins',bin_count, ...
            'EdgeColor', colors(d,:),'LineWidth', 0.6,'FaceAlpha', 0.8,'Normalization', 'pdf');
        hold on;
        legend(param_names{param_idx}, 'Interpreter','tex','Location','northeast', ...
            'FontSize',fontsize,'FontName','Times New Roman');
        xlabel('Sampled values', 'FontSize',fontsize,'FontName','Times New Roman');
        ylabel('Density','FontSize',fontsize,'FontName','Times New Roman', ...
            'Units','normalized','Position', [label_offset, 0.5, 0]);
        ylim([0, max(h.Values) * 1.4]);
        xlim([min(samples_all(:,param_idx)), max(samples_all(:,param_idx))]);
        xl = xlim;
        x_min = xl(1);
        x_max = xl(2);
        range = x_max - x_min;
%====保留原来第1幅图A~F手动刻度====
        if fig_idx == 1 && d == 1
            xticks([0.011, 0.014, 0.017]);
            xticklabels({'1.1','1.4','1.7'});
            text(1.25, 0.03, '\times10^{-2}','Units','normalized', ...
                'HorizontalAlignment','right','VerticalAlignment','middle', ...
                'FontSize',fontsize, 'FontName','Times New Roman');
        elseif fig_idx == 1 && d == 2
            xticks([0.02, 0.025, 0.03]);
            xticklabels({'2','2.5','3'});
            text(1.25, 0.03, '\times10^{-2}','Units','normalized', ...
                'HorizontalAlignment','right','VerticalAlignment','middle', ...
                'FontSize',fontsize, 'FontName','Times New Roman');
        elseif fig_idx == 1 && d == 3
            xticks([0.07, 0.1, 0.13]);
            xticklabels({'0.07','0.1','0.13'});
        elseif fig_idx == 1 && d == 4
            xticks([4e-4, 5e-4, 6e-4, 7e-4]);
            xticklabels({'4','5','6','7'});
            text(1.25, 0.03, '\times10^{-4}','Units','normalized', ...
                'HorizontalAlignment','right','VerticalAlignment','middle', ...
                'FontSize',fontsize, 'FontName','Times New Roman');
        elseif fig_idx == 1 && d == 5
            xticks([1e-3, 1.5e-3, 2e-3, 2.5e-3]);
            xticklabels({'1','1.5','2','2.5'});
            text(1.25, 0.03, '\times10^{-3}','Units','normalized', ...
                'HorizontalAlignment','right','VerticalAlignment','middle', ...
                'FontSize',fontsize, 'FontName','Times New Roman');
        elseif fig_idx == 1 && d == 6
            xticks([3e-3, 4e-3, 5e-3]);
            xticklabels({'3','4','5'});
            text(1.25, 0.03, '\times10^{-3}','Units','normalized', ...
                'HorizontalAlignment','right','VerticalAlignment','middle', ...
                'FontSize',fontsize, 'FontName','Times New Roman');
        else
            if range < 0.0008
                step = 0.0002;
            elseif range < 0.008
                step = 0.002;
            elseif range < 0.02
                step = 0.004;
            elseif range < 0.08
                step = 0.01;
            elseif range < 0.2
                step = 0.04;
            elseif range < 0.5
                step = 0.1;
            elseif range < 1
                step = 0.2;
            elseif range < 2.5
                step = 0.5;
            elseif range < 5
                step = 1;
            elseif range < 10
                step = 2;
            else
                step = 4;
            end
            xticks(floor(x_min/step)*step : step : floor(x_max/step)*step);
            if step < 0.001
                xticklabels(compose('%.4e', xticks));
            elseif step < 0.01
                xticklabels(compose('%.3e', xticks));
            elseif step < 0.1
                xticklabels(compose('%.2f', xticks));
            elseif step < 1
                xticklabels(compose('%.1f', xticks));
            else
                xticklabels(compose('%.0f', xticks));
            end
        end
        set(gca,'FontSize',fontsize,'FontName','Times New Roman');
        text(abcd_offset, 1, lab_set{d},'Units','normalized', ...
            'FontSize',fontsize,'FontWeight','bold','FontName','Times New Roman', ...
            'HorizontalAlignment','center','VerticalAlignment','top');
    end
end


% % ==========保存直方图5张 ==========
for i = 1:5
    filename_fig = fullfile(output_folder, sprintf('Figure4.3_Histogram_%d.fig', i));
    filename_png = fullfile(output_folder, sprintf('Figure4.3_Histogram_%d.png', i));
    savefig(fig_handles(i), filename_fig);
    exportgraphics(fig_handles(i), filename_png,'Resolution', 800, 'BackgroundColor','white');
    fprintf('✅ Histogram %d saved：%s\n', i, filename_png);
end
fprintf('\n🎉全部直方图绘制完成！\n');













