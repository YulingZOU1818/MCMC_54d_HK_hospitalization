

clear all

% load('D:\hospitalization_MCMC_project_20260829\result\20260831_001\PosteriorSamples_全样本_20260831_001_143331.mat');
% n_draw = 50;
% x=1:1:200;
% n_time = x;
% idx = randperm(size(PosteriorSamples,1),n_draw);
% sample_selected = PosteriorSamples(idx,:);

n_draw = 500;
x=1:1:200;
load('D:\hospitalization_MCMC_project_20260829\vaccine_strategy_95CI_260831\S9_data\sample_selected.mat') 


label_offset = -0.22;    
abcd_offset  = -0.265;
abcd_offset1 = -0.34;
linesize = 4;

fontsize2 = 23;
fig2 = figure('Position', [100, 50, 2000, 3000], 'Units', 'pixels'); 
set(fig2, 'DefaultAxesLooseInset', [0.1, 0.2, 0.05, 0.05]);
% 子图位置参数（归一化单位，[左 下 宽 高]）

pos1  = [0.110, 0.795, 0.24, 0.195];
pos2  = [0.425, 0.795, 0.24, 0.195];
pos3  = [0.740, 0.795, 0.24, 0.195];

pos4  = [0.110, 0.547, 0.24, 0.195];
pos5  = [0.425, 0.547, 0.24, 0.195];
pos6  = [0.740, 0.547, 0.24, 0.195];

pos7  = [0.110, 0.299, 0.24, 0.195];
pos8  = [0.425, 0.299, 0.24, 0.195];
pos9  = [0.740, 0.299, 0.24, 0.195];

pos10 = [0.110, 0.051, 0.24, 0.195];
pos11 = [0.425, 0.051, 0.24, 0.195];
pos12 = [0.740, 0.051, 0.24, 0.195];


%% ===============3. 两针疫苗整体保护力 ====================

boosting =1-exp((log(1/50)/6)*(x-1));

ax1 = axes('Position', pos1); 
axes(ax1)

protection_hos_2nd_mo_y_all =zeros(n_draw , length(x));
for i = 1:n_draw
kappa_2nd_mo_y = sample_selected{i,13};    
omega_2nd_mo_y = sample_selected {i,37};
protection_hos_2nd_mo_y = kappa_2nd_mo_y.*boosting.*exp(log(omega_2nd_mo_y)*((x-1)/89).^0.8);
protection_hos_2nd_mo_y_all(i,:) = protection_hos_2nd_mo_y';
end

protection_hos_2nd_mo_y_mean = mean(protection_hos_2nd_mo_y_all,1);
protection_hos_2nd_mo_y_upper  = prctile (protection_hos_2nd_mo_y_all,97.5,1);
protection_hos_2nd_mo_y_lower  = prctile (protection_hos_2nd_mo_y_all,2.5,1);


plot(x,protection_hos_2nd_mo_y_mean,'LineWidth',linesize,'Color',[1 0.7882 0.0471]);
hold on;

yline(0.8,'--','Color',[0.75 0.75 0.75],'LineWidth',1.5);
yline(0.6,'--','Color',[0.75 0.75 0.75],'LineWidth',1.5);
yline(0.4,'--','Color',[0.75 0.75 0.75],'LineWidth',1.5);
yline(0.2,'--','Color',[0.75 0.75 0.75],'LineWidth',1.5);

patch([x,flip(x)],[protection_hos_2nd_mo_y_lower,flip(protection_hos_2nd_mo_y_upper)],...
    [1 0.7882 0.0471],'EdgeColor','None','FaceAlpha',0.1);
hold on;

% xlabel('Days');
ylabel({'2-dose protection against';'non-critical hospitalization'},'Units','normalized',...,
    'Position',[label_offset,0.5,0],'FontName','Times New Roman','FontSize',fontsize2)
set(gca,'FontName','Times New Roman','FontSize',fontsize2);
ylim([0,1]);
yticks([0.2, 0.4, 0.6, 0.8, 1]);
yticklabels({'20%','40%','60%','80%','100%'});
legend('aged 0-49 years','Box', 'off',...,
    'FontName','Times New Roman','FontSize',fontsize2);
uistack(legend, 'bottom');
text(abcd_offset1,1,{'A'},'Units','normalized','FontSize',fontsize2,'FontWeight','bold',...,
    'HorizontalAlignment','center','VerticalAlignment','top','FontName','Times New Roman');
box on 


[n_draw, ~] = size(protection_hos_2nd_mo_y_all);
peak_vals_2nd_mo_y  = zeros(n_draw,1);
val_x90_2nd_mo_y    = zeros(n_draw,1);
val_x200_2nd_mo_y   = zeros(n_draw,1);
peak_day_2nd_mo_y   = zeros(n_draw,1);  % 记录峰值对应的天数

for i = 1:n_draw
    trace = protection_hos_2nd_mo_y_all(i,:);
    [peak_vals_2nd_mo_y(i), idx_max] = max(trace);
    peak_day_2nd_mo_y(i) = x(idx_max);    % 峰值发生在哪一天
    val_x90_2nd_mo_y(i)  = trace(90);     % x=90
    val_x200_2nd_mo_y(i) = trace(200);    % x=200
end

% 计算均值 + 95% CrI
peak_mean_2nd_mo_y    = mean(peak_vals_2nd_mo_y);
peak_lower_2nd_mo_y   = prctile(peak_vals_2nd_mo_y, 2.5);
peak_upper_2nd_mo_y   = prctile(peak_vals_2nd_mo_y, 97.5);

peakday_mean_2nd_mo_y = mean(peak_day_2nd_mo_y);
peakday_low_2nd_mo_y  = prctile(peak_day_2nd_mo_y, 2.5);
peakday_up_2nd_mo_y   = prctile(peak_day_2nd_mo_y, 97.5);

x90_mean_2nd_mo_y     = mean(val_x90_2nd_mo_y);
x90_lower_2nd_mo_y    = prctile(val_x90_2nd_mo_y, 2.5);
x90_upper_2nd_mo_y    = prctile(val_x90_2nd_mo_y, 97.5);

x200_mean_2nd_mo_y    = mean(val_x200_2nd_mo_y);
x200_lower_2nd_mo_y   = prctile(val_x200_2nd_mo_y, 2.5);
x200_upper_2nd_mo_y   = prctile(val_x200_2nd_mo_y, 97.5);

% 命令窗口打印结果
fprintf('\n========== A. 2剂疫苗 non-critical protection (年轻人 0-49y) ==========\n');
fprintf('保护力峰值: %.4f (95%%CrI: %.4f, %.4f)\n',peak_mean_2nd_mo_y,peak_lower_2nd_mo_y,peak_upper_2nd_mo_y);
fprintf('峰值时间: %.1f (95%%CrI: %.1f, %.1f)\n',peakday_mean_2nd_mo_y,peakday_low_2nd_mo_y,peakday_up_2nd_mo_y);
fprintf('第90天保护力: %.4f (95%%CrI: %.4f, %.4f)\n',x90_mean_2nd_mo_y,x90_lower_2nd_mo_y,x90_upper_2nd_mo_y);
fprintf('第200天保护力: %.4f (95%%CrI: %.4f, %.4f)\n',x200_mean_2nd_mo_y,x200_lower_2nd_mo_y,x200_upper_2nd_mo_y);




ax2 = axes('Position', pos2); 
axes(ax2)

protection_hos_2nd_mo_m_all =zeros(n_draw , length(x));
for i = 1:n_draw
kappa_2nd_mo_m = sample_selected{i,14};  
omega_2nd_mo_m = sample_selected {i,38};
protection_hos_2nd_mo_m = kappa_2nd_mo_m.*boosting.* exp(log(omega_2nd_mo_m)*((x-1)/89).^0.8);
protection_hos_2nd_mo_m_all(i,:) = protection_hos_2nd_mo_m';
end

protection_hos_2nd_mo_m_mean = mean(protection_hos_2nd_mo_m_all,1);
protection_hos_2nd_mo_m_upper  = prctile (protection_hos_2nd_mo_m_all,97.5,1);
protection_hos_2nd_mo_m_lower  = prctile (protection_hos_2nd_mo_m_all,2.5,1);

plot(x,protection_hos_2nd_mo_m_mean,'LineWidth',linesize,'Color',[0.3804 0.6039 0.9647]);
hold on;

patch([x,flip(x)],[protection_hos_2nd_mo_m_lower,flip(protection_hos_2nd_mo_m_upper)],...
    [0.3804 0.6039 0.9647],'EdgeColor','None','FaceAlpha',0.1);
hold on;

yline(0.8,'--','Color',[0.75 0.75 0.75],'LineWidth',1.5);
yline(0.6,'--','Color',[0.75 0.75 0.75],'LineWidth',1.5);
yline(0.4,'--','Color',[0.75 0.75 0.75],'LineWidth',1.5);
yline(0.2,'--','Color',[0.75 0.75 0.75],'LineWidth',1.5);


% xlabel('Days');
% ylabel({'2-dose protection';' for moderate occupancy'},'Units','normalized',...,
%     'Position',[label_offset,0.5,0])
set(gca,'FontName','Times New Roman','FontSize',fontsize2);
ylim([0,1]);
yticks([0.2, 0.4, 0.6, 0.8, 1]);
yticklabels({'20%','40%','60%','80%','100%'});
legend('aged 50-79 years','Box', 'off',...,
    'FontName','Times New Roman','FontSize',fontsize2);
% uistack(legend, 'bottom');
text(abcd_offset,1,{'B'},'Units','normalized','FontSize',fontsize2,'FontWeight','bold',...,
    'HorizontalAlignment','center','VerticalAlignment','top','FontName','Times New Roman');
box on 

%% ================== 新增：提取每条轨迹峰值、x=90、x=200 统计 ==================
[n_draw, ~] = size(protection_hos_2nd_mo_m_all);
peak_vals_2nd_mo_m  = zeros(n_draw,1);
val_x90_2nd_mo_m    = zeros(n_draw,1);
val_x200_2nd_mo_m   = zeros(n_draw,1);
peak_day_2nd_mo_m   = zeros(n_draw,1);  % 记录峰值对应的天数

for i = 1:n_draw
    trace = protection_hos_2nd_mo_m_all(i,:);
    [peak_vals_2nd_mo_m(i), idx_max] = max(trace);
    peak_day_2nd_mo_m(i) = x(idx_max);    % 峰值发生在哪一天
    val_x90_2nd_mo_m(i)  = trace(90);     % x=90
    val_x200_2nd_mo_m(i) = trace(200);    % x=200
end

% 计算均值 + 95% CrI
peak_mean_2nd_mo_m    = mean(peak_vals_2nd_mo_m);
peak_lower_2nd_mo_m   = prctile(peak_vals_2nd_mo_m, 2.5);
peak_upper_2nd_mo_m   = prctile(peak_vals_2nd_mo_m, 97.5);

peakday_mean_2nd_mo_m = mean(peak_day_2nd_mo_m);
peakday_low_2nd_mo_m  = prctile(peak_day_2nd_mo_m, 2.5);
peakday_up_2nd_mo_m   = prctile(peak_day_2nd_mo_m, 97.5);

x90_mean_2nd_mo_m     = mean(val_x90_2nd_mo_m);
x90_lower_2nd_mo_m    = prctile(val_x90_2nd_mo_m, 2.5);
x90_upper_2nd_mo_m    = prctile(val_x90_2nd_mo_m, 97.5);

x200_mean_2nd_mo_m    = mean(val_x200_2nd_mo_m);
x200_lower_2nd_mo_m   = prctile(val_x200_2nd_mo_m, 2.5);
x200_upper_2nd_mo_m   = prctile(val_x200_2nd_mo_m, 97.5);

% 命令窗口打印结果
fprintf('\n========== B. 2剂疫苗 non-critical protection (中年人50-79岁) ==========\n');
fprintf('保护力峰值: %.4f (95%%CrI: %.4f, %.4f)\n',peak_mean_2nd_mo_m,peak_lower_2nd_mo_m,peak_upper_2nd_mo_m);
fprintf('峰值时间: %.1f (95%%CrI: %.1f, %.1f)\n',peakday_mean_2nd_mo_m,peakday_low_2nd_mo_m,peakday_up_2nd_mo_m);
fprintf('第90天保护力: %.4f (95%%CrI: %.4f, %.4f)\n',x90_mean_2nd_mo_m,x90_lower_2nd_mo_m,x90_upper_2nd_mo_m);
fprintf('第200天保护力: %.4f (95%%CrI: %.4f, %.4f)\n',x200_mean_2nd_mo_m,x200_lower_2nd_mo_m,x200_upper_2nd_mo_m);




ax3 = axes('Position', pos3); 
axes(ax3)

protection_hos_2nd_mo_e_all =zeros(n_draw , length(x));

for i = 1:n_draw
kappa_2nd_mo_e = sample_selected{i,15};    
omega_2nd_mo_e = sample_selected {i,39};
protection_hos_2nd_mo_e = kappa_2nd_mo_e.*boosting.*exp(log(omega_2nd_mo_e)*((x-1)/89).^0.8);
protection_hos_2nd_mo_e_all(i,:) = protection_hos_2nd_mo_e';
end

protection_hos_2nd_mo_e_mean = mean(protection_hos_2nd_mo_e_all,1);
protection_hos_2nd_mo_e_upper  = prctile (protection_hos_2nd_mo_e_all,97.5,1);
protection_hos_2nd_mo_e_lower  = prctile (protection_hos_2nd_mo_e_all,2.5,1);


plot(x,protection_hos_2nd_mo_e_mean,'LineWidth',linesize,'Color',[0.9255 0.1686 0.1412]);
hold on;

yline(0.8,'--','Color',[0.75 0.75 0.75],'LineWidth',1.5);
yline(0.6,'--','Color',[0.75 0.75 0.75],'LineWidth',1.5);
yline(0.4,'--','Color',[0.75 0.75 0.75],'LineWidth',1.5);
yline(0.2,'--','Color',[0.75 0.75 0.75],'LineWidth',1.5);


patch([x,flip(x)],[protection_hos_2nd_mo_e_lower,flip(protection_hos_2nd_mo_e_upper)],...
    [0.9255 0.1686 0.1412],'EdgeColor','None','FaceAlpha',0.1);
hold on;

% xlabel('Days');
% ylabel('Vaccine protection','Units','normalized','Position',[label_offset,0.5,0])

set(gca,'FontName','Times New Roman','FontSize',fontsize2);
ylim([0,1]);
yticks([0.2, 0.4, 0.6, 0.8, 1]);
yticklabels({'20%','40%','60%','80%','100%'});
legend('aged \geq 80 years','Interpreter','tex',...,
    'Box', 'off','FontName','Times New Roman','FontSize',fontsize2);
% uistack(legend, 'bottom');
text(abcd_offset,1,{'C'},'Units','normalized','FontSize',fontsize2,'FontWeight','bold',...,
    'HorizontalAlignment','center','VerticalAlignment','top','FontName','Times New Roman');
box on 


%% ================== 新增：提取每条轨迹峰值、x=90、x=200 统计 ==================
[n_draw, ~] = size(protection_hos_2nd_mo_e_all);
peak_vals_2nd_mo_e  = zeros(n_draw,1);
val_x90_2nd_mo_e    = zeros(n_draw,1);
val_x200_2nd_mo_e   = zeros(n_draw,1);
peak_day_2nd_mo_e   = zeros(n_draw,1);  % 记录峰值对应的天数

for i = 1:n_draw
    trace = protection_hos_2nd_mo_e_all(i,:);
    [peak_vals_2nd_mo_e(i), idx_max] = max(trace);
    peak_day_2nd_mo_e(i) = x(idx_max);    % 峰值发生在哪一天
    val_x90_2nd_mo_e(i)  = trace(90);     % x=90
    val_x200_2nd_mo_e(i) = trace(200);    % x=200
end

% 计算均值 + 95% CrI
peak_mean_2nd_mo_e    = mean(peak_vals_2nd_mo_e);
peak_lower_2nd_mo_e   = prctile(peak_vals_2nd_mo_e, 2.5);
peak_upper_2nd_mo_e   = prctile(peak_vals_2nd_mo_e, 97.5);

peakday_mean_2nd_mo_e = mean(peak_day_2nd_mo_e);
peakday_low_2nd_mo_e  = prctile(peak_day_2nd_mo_e, 2.5);
peakday_up_2nd_mo_e   = prctile(peak_day_2nd_mo_e, 97.5);

x90_mean_2nd_mo_e     = mean(val_x90_2nd_mo_e);
x90_lower_2nd_mo_e    = prctile(val_x90_2nd_mo_e, 2.5);
x90_upper_2nd_mo_e    = prctile(val_x90_2nd_mo_e, 97.5);

x200_mean_2nd_mo_e    = mean(val_x200_2nd_mo_e);
x200_lower_2nd_mo_e   = prctile(val_x200_2nd_mo_e, 2.5);
x200_upper_2nd_mo_e   = prctile(val_x200_2nd_mo_e, 97.5);

% 命令窗口打印结果
fprintf('\n========== C. 2剂疫苗 non-critical protection (老年80+) ==========\n');
fprintf('保护力峰值: %.4f (95%%CrI: %.4f, %.4f)\n',peak_mean_2nd_mo_e,peak_lower_2nd_mo_e,peak_upper_2nd_mo_e);
fprintf('峰值时间: %.1f (95%%CrI: %.1f, %.1f)\n',peakday_mean_2nd_mo_e,peakday_low_2nd_mo_e,peakday_up_2nd_mo_e);
fprintf('第90天保护力: %.4f (95%%CrI: %.4f, %.4f)\n',x90_mean_2nd_mo_e,x90_lower_2nd_mo_e,x90_upper_2nd_mo_e);
fprintf('第200天保护力Day 200 efficacy: %.4f (95%%CrI: %.4f, %.4f)\n',x200_mean_2nd_mo_e,x200_lower_2nd_mo_e,x200_upper_2nd_mo_e);




ax4 = axes('Position', pos4); 
axes(ax4)

protection_hos_2nd_cr_y_all =zeros(n_draw , length(x));
for i = 1:n_draw
kappa_2nd_cr_y = sample_selected{i,16};     
omega_2nd_cr_y = sample_selected {i,40};
protection_hos_2nd_cr_y =  kappa_2nd_cr_y.*boosting.*exp(log(omega_2nd_cr_y)*((x-1)/89).^0.8);
protection_hos_2nd_cr_y_all(i,:) = protection_hos_2nd_cr_y';
end

protection_hos_2nd_cr_y_mean = mean(protection_hos_2nd_cr_y_all,1);
protection_hos_2nd_cr_y_upper  = prctile (protection_hos_2nd_cr_y_all,97.5,1);
protection_hos_2nd_cr_y_lower  = prctile (protection_hos_2nd_cr_y_all,2.5,1);

plot(x,protection_hos_2nd_cr_y_mean,'LineWidth',linesize,'Color',[1 0.7882 0.0471]);
hold on;

yline(0.8,'--','Color',[0.75 0.75 0.75],'LineWidth',1.5);
yline(0.6,'--','Color',[0.75 0.75 0.75],'LineWidth',1.5);
yline(0.4,'--','Color',[0.75 0.75 0.75],'LineWidth',1.5);
yline(0.2,'--','Color',[0.75 0.75 0.75],'LineWidth',1.5);

patch([x,flip(x)],[protection_hos_2nd_cr_y_lower,flip(protection_hos_2nd_cr_y_upper)],...
    [1 0.7882 0.0471],'EdgeColor','None','FaceAlpha',0.1);
hold on;


% xlabel('Days');
ylabel({'2-dose protection against';'critical hospitalization'},'Units','normalized',...,
    'Position',[label_offset,0.5,0],'FontName','Times New Roman','FontSize',fontsize2)
set(gca,'FontName','Times New Roman','FontSize',fontsize2);
ylim([0,1]);
yticks([0.2, 0.4, 0.6, 0.8, 1]);
yticklabels({'20%','40%','60%','80%','100%'});
% legend('young (0-49 years)','Location','southwest','Box', 'off',...,
%     'FontName','Times New Roman','FontSize',fontsize2);
% uistack(legend, 'bottom');
text(abcd_offset1,1,{'D'},'Units','normalized','FontSize',fontsize2,'FontWeight','bold',...,
    'HorizontalAlignment','center','VerticalAlignment','top','FontName','Times New Roman');
box on 


%% ================== 新增：提取每条轨迹峰值、x=90、x=200 统计 ==================
[n_draw, ~] = size(protection_hos_2nd_cr_y_all);
peak_vals_2nd_cr_y  = zeros(n_draw,1);
val_x90_2nd_cr_y    = zeros(n_draw,1);
val_x200_2nd_cr_y   = zeros(n_draw,1);
peak_day_2nd_cr_y   = zeros(n_draw,1);  % 记录峰值对应的天数

for i = 1:n_draw
    trace = protection_hos_2nd_cr_y_all(i,:);
    [peak_vals_2nd_cr_y(i), idx_max] = max(trace);
    peak_day_2nd_cr_y(i) = x(idx_max);    % 峰值发生在哪一天
    val_x90_2nd_cr_y(i)  = trace(90);     % x=90
    val_x200_2nd_cr_y(i) = trace(200);    % x=200
end

% 计算均值 + 95% CrI
peak_mean_2nd_cr_y    = mean(peak_vals_2nd_cr_y);
peak_lower_2nd_cr_y   = prctile(peak_vals_2nd_cr_y, 2.5);
peak_upper_2nd_cr_y   = prctile(peak_vals_2nd_cr_y, 97.5);

peakday_mean_2nd_cr_y = mean(peak_day_2nd_cr_y);
peakday_low_2nd_cr_y  = prctile(peak_day_2nd_cr_y, 2.5);
peakday_up_2nd_cr_y   = prctile(peak_day_2nd_cr_y, 97.5);

x90_mean_2nd_cr_y     = mean(val_x90_2nd_cr_y);
x90_lower_2nd_cr_y    = prctile(val_x90_2nd_cr_y, 2.5);
x90_upper_2nd_cr_y    = prctile(val_x90_2nd_cr_y, 97.5);

x200_mean_2nd_cr_y    = mean(val_x200_2nd_cr_y);
x200_lower_2nd_cr_y   = prctile(val_x200_2nd_cr_y, 2.5);
x200_upper_2nd_cr_y   = prctile(val_x200_2nd_cr_y, 97.5);

% 命令窗口打印结果
fprintf('\n==========D. 2剂疫苗 critical protection (0-49y年轻人) ==========\n');
fprintf('保护力峰值: %.4f (95%%CrI: %.4f, %.4f)\n',peak_mean_2nd_cr_y,peak_lower_2nd_cr_y,peak_upper_2nd_cr_y);
fprintf('峰值时间: %.1f (95%%CrI: %.1f, %.1f)\n',peakday_mean_2nd_cr_y,peakday_low_2nd_cr_y,peakday_up_2nd_cr_y);
fprintf('第90天保护力: %.4f (95%%CrI: %.4f, %.4f)\n',x90_mean_2nd_cr_y,x90_lower_2nd_cr_y,x90_upper_2nd_cr_y);
fprintf('第200天保护力: %.4f (95%%CrI: %.4f, %.4f)\n',x200_mean_2nd_cr_y,x200_lower_2nd_cr_y,x200_upper_2nd_cr_y);






ax5 = axes('Position', pos5); 
axes(ax5)

protection_hos_2nd_cr_m_all =zeros(n_draw , length(x));

for i = 1:n_draw
kappa_2nd_cr_m = sample_selected{i,17};         
omega_2nd_cr_m = sample_selected {i,41};
protection_hos_2nd_cr_m = kappa_2nd_cr_m.*boosting.*exp(log(omega_2nd_cr_m)*((x-1)/89).^0.8);
protection_hos_2nd_cr_m_all(i,:) = protection_hos_2nd_cr_m';
end

protection_hos_2nd_cr_m_mean = mean(protection_hos_2nd_cr_m_all,1);
protection_hos_2nd_cr_m_upper  = prctile (protection_hos_2nd_cr_m_all,97.5,1);
protection_hos_2nd_cr_m_lower  = prctile (protection_hos_2nd_cr_m_all,2.5,1);

plot(x,protection_hos_2nd_cr_m_mean,'LineWidth',linesize,'Color',[0.3804 0.6039 0.9647]);
hold on;

yline(0.8,'--','Color',[0.75 0.75 0.75],'LineWidth',1.5);
yline(0.6,'--','Color',[0.75 0.75 0.75],'LineWidth',1.5);
yline(0.4,'--','Color',[0.75 0.75 0.75],'LineWidth',1.5);
yline(0.2,'--','Color',[0.75 0.75 0.75],'LineWidth',1.5);



patch([x,flip(x)],[protection_hos_2nd_cr_m_lower,flip(protection_hos_2nd_cr_m_upper)],...
    [0.3804 0.6039 0.9647],'EdgeColor','None','FaceAlpha',0.1);
hold on;


% xlabel('Days');
% ylabel('Vaccine protection','Units','normalized','Position',[label_offset,0.5,0])
set(gca,'FontName','Times New Roman','FontSize',fontsize2);
ylim([0,1]);
yticks([0.2, 0.4, 0.6, 0.8, 1]);
yticklabels({'20%','40%','60%','80%','100%'});
% legend('middle-aged (50-79 years)','Location','southwest','Box', 'off',...,
%     'FontName','Times New Roman','FontSize',fontsize2);
% uistack(legend, 'bottom');
text(abcd_offset,1,{'E'},'Units','normalized','FontSize',fontsize2,'FontWeight','bold',...,
    'HorizontalAlignment','center','VerticalAlignment','top','FontName','Times New Roman');
box on 


%% ================== 新增：提取每条轨迹峰值、x=90、x=200 统计 ==================
[n_draw, ~] = size(protection_hos_2nd_cr_m_all);
peak_vals_2nd_cr_m  = zeros(n_draw,1);
val_x90_2nd_cr_m    = zeros(n_draw,1);
val_x200_2nd_cr_m   = zeros(n_draw,1);
peak_day_2nd_cr_m   = zeros(n_draw,1);  % 记录峰值对应的天数

for i = 1:n_draw
    trace = protection_hos_2nd_cr_m_all(i,:);
    [peak_vals_2nd_cr_m(i), idx_max] = max(trace);
    peak_day_2nd_cr_m(i) = x(idx_max);    % 峰值发生在哪一天
    val_x90_2nd_cr_m(i)  = trace(90);     % x=90
    val_x200_2nd_cr_m(i) = trace(200);    % x=200
end

% 计算均值 + 95% CrI
peak_mean_2nd_cr_m    = mean(peak_vals_2nd_cr_m);
peak_lower_2nd_cr_m   = prctile(peak_vals_2nd_cr_m, 2.5);
peak_upper_2nd_cr_m   = prctile(peak_vals_2nd_cr_m, 97.5);

peakday_mean_2nd_cr_m = mean(peak_day_2nd_cr_m);
peakday_low_2nd_cr_m  = prctile(peak_day_2nd_cr_m, 2.5);
peakday_up_2nd_cr_m   = prctile(peak_day_2nd_cr_m, 97.5);

x90_mean_2nd_cr_m     = mean(val_x90_2nd_cr_m);
x90_lower_2nd_cr_m    = prctile(val_x90_2nd_cr_m, 2.5);
x90_upper_2nd_cr_m    = prctile(val_x90_2nd_cr_m, 97.5);

x200_mean_2nd_cr_m    = mean(val_x200_2nd_cr_m);
x200_lower_2nd_cr_m   = prctile(val_x200_2nd_cr_m, 2.5);
x200_upper_2nd_cr_m   = prctile(val_x200_2nd_cr_m, 97.5);

% 命令窗口打印结果
fprintf('\n==========E. 2剂疫苗 critical protection (50-79 中年人) ==========\n');
fprintf('保护力峰值: %.4f (95%%CrI: %.4f, %.4f)\n',peak_mean_2nd_cr_m,peak_lower_2nd_cr_m,peak_upper_2nd_cr_m);
fprintf('峰值时间: %.1f (95%%CrI: %.1f, %.1f)\n',peakday_mean_2nd_cr_m,peakday_low_2nd_cr_m,peakday_up_2nd_cr_m);
fprintf('第90天保护力: %.4f (95%%CrI: %.4f, %.4f)\n',x90_mean_2nd_cr_m,x90_lower_2nd_cr_m,x90_upper_2nd_cr_m);
fprintf('第200天保护力: %.4f (95%%CrI: %.4f, %.4f)\n',x200_mean_2nd_cr_m,x200_lower_2nd_cr_m,x200_upper_2nd_cr_m);



ax6 = axes('Position', pos6); 
axes(ax6)

protection_hos_2nd_cr_e_all =zeros(n_draw , length(x));

for i = 1:n_draw
kappa_2nd_cr_e = sample_selected{i,18};      
omega_2nd_cr_e = sample_selected {i,42};
protection_hos_2nd_cr_e = kappa_2nd_cr_e.*boosting.*exp(log(omega_2nd_cr_e)*((x-1)/89).^0.8);
protection_hos_2nd_cr_e_all(i,:) = protection_hos_2nd_cr_e';
end

protection_hos_2nd_cr_e_mean = mean(protection_hos_2nd_cr_e_all,1);
protection_hos_2nd_cr_e_upper  = prctile (protection_hos_2nd_cr_e_all,97.5,1);
protection_hos_2nd_cr_e_lower  = prctile (protection_hos_2nd_cr_e_all,2.5,1);


plot(x,protection_hos_2nd_cr_e_mean,'LineWidth',linesize,'Color',[0.9255 0.1686 0.1412]);
hold on;

yline(0.8,'--','Color',[0.75 0.75 0.75],'LineWidth',1.5);
yline(0.6,'--','Color',[0.75 0.75 0.75],'LineWidth',1.5);
yline(0.4,'--','Color',[0.75 0.75 0.75],'LineWidth',1.5);
yline(0.2,'--','Color',[0.75 0.75 0.75],'LineWidth',1.5);

patch([x,flip(x)],[protection_hos_2nd_cr_e_lower,flip(protection_hos_2nd_cr_e_upper)],...
    [0.9255 0.1686 0.1412],'EdgeColor','None','FaceAlpha',0.1);
hold on;


% xlabel('Days');
% ylabel('Vaccine protection','Units','normalized','Position',[label_offset,0.5,0])
set(gca,'FontName','Times New Roman','FontSize',fontsize2);
ylim([0,1]);
yticks([0.2, 0.4, 0.6, 0.8, 1]);
yticklabels({'20%','40%','60%','80%','100%'});
% legend('elderly (\geq 80 years)','Interpreter','tex',...,
%     'Box', 'off','FontName','Times New Roman','FontSize',fontsize2,'Location','SouthWest');
% uistack(legend, 'bottom');
text(abcd_offset,1,{'F'},'Units','normalized','FontSize',fontsize2,'FontWeight','bold',...,
    'HorizontalAlignment','center','VerticalAlignment','top','FontName','Times New Roman');
box on 


%% ================== 新增：提取每条轨迹峰值、x=90、x=200 统计 ==================
[n_draw, ~] = size(protection_hos_2nd_cr_e_all);
peak_vals_2nd_cr_e  = zeros(n_draw,1);
val_x90_2nd_cr_e    = zeros(n_draw,1);
val_x200_2nd_cr_e   = zeros(n_draw,1);
peak_day_2nd_cr_e   = zeros(n_draw,1);  % 记录峰值对应的天数

for i = 1:n_draw
    trace = protection_hos_2nd_cr_e_all(i,:);
    [peak_vals_2nd_cr_e(i), idx_max] = max(trace);
    peak_day_2nd_cr_e(i) = x(idx_max);    % 峰值发生在哪一天
    val_x90_2nd_cr_e(i)  = trace(90);     % x=90
    val_x200_2nd_cr_e(i) = trace(200);    % x=200
end

% 计算均值 + 95% CrI
peak_mean_2nd_cr_e    = mean(peak_vals_2nd_cr_e);
peak_lower_2nd_cr_e   = prctile(peak_vals_2nd_cr_e, 2.5);
peak_upper_2nd_cr_e   = prctile(peak_vals_2nd_cr_e, 97.5);

peakday_mean_2nd_cr_e = mean(peak_day_2nd_cr_e);
peakday_low_2nd_cr_e  = prctile(peak_day_2nd_cr_e, 2.5);
peakday_up_2nd_cr_e   = prctile(peak_day_2nd_cr_e, 97.5);

x90_mean_2nd_cr_e     = mean(val_x90_2nd_cr_e);
x90_lower_2nd_cr_e    = prctile(val_x90_2nd_cr_e, 2.5);
x90_upper_2nd_cr_e    = prctile(val_x90_2nd_cr_e, 97.5);

x200_mean_2nd_cr_e    = mean(val_x200_2nd_cr_e);
x200_lower_2nd_cr_e   = prctile(val_x200_2nd_cr_e, 2.5);
x200_upper_2nd_cr_e   = prctile(val_x200_2nd_cr_e, 97.5);

% 命令窗口打印结果
fprintf('\n==========F. 2剂疫苗 critical protection (80+老年人) ==========\n');
fprintf('保护力峰值: %.4f (95%%CrI: %.4f, %.4f)\n',peak_mean_2nd_cr_e,peak_lower_2nd_cr_e,peak_upper_2nd_cr_e);
fprintf('峰值时间: %.1f (95%%CrI: %.1f, %.1f)\n',peakday_mean_2nd_cr_e,peakday_low_2nd_cr_e,peakday_up_2nd_cr_e);
fprintf('第90天保护力: %.4f (95%%CrI: %.4f, %.4f)\n',x90_mean_2nd_cr_e,x90_lower_2nd_cr_e,x90_upper_2nd_cr_e);
fprintf('第200天保护力: %.4f (95%%CrI: %.4f, %.4f)\n',x200_mean_2nd_cr_e,x200_lower_2nd_cr_e,x200_upper_2nd_cr_e);



%% =============== 4. 三针疫苗整体保护力 ==================

ax7 = axes('Position', pos7); 
axes(ax7)

protection_hos_3rd_mo_y_all =zeros(n_draw , length(x));

for i = 1:n_draw
kappa_2nd_mo_y = sample_selected{i,13};
    omega_2nd_mo_y = sample_selected{i,37};
    % step1: compute 2‑dose protection at day‑200 post‑second‑dose
    boosting_2_200 = 1-exp((log(1/50)/6)*(200-1));
    hp2_mo_y_200 = kappa_2nd_mo_y .* boosting_2_200 .* exp(log(omega_2nd_mo_y)*((200-1)/89).^0.8);
kappa_3rd_mo_y = sample_selected{i,25};    
omega_3rd_mo_y = sample_selected {i,43};

% compute per‑sample B_init
    B_init = min( max( hp2_mo_y_200 ./ kappa_3rd_mo_y , 0 ), 1 );
    boosting_3 = B_init + (1-B_init)*( 1-exp((log(1/50)/6)*(x-1)) );

    protection_hos_3rd_mo_y = kappa_3rd_mo_y.*boosting_3.*exp(log(omega_3rd_mo_y)*((x-1)/89).^0.8);
    protection_hos_3rd_mo_y_all(i,:) = protection_hos_3rd_mo_y';
end

protection_hos_3rd_mo_y_mean = mean(protection_hos_3rd_mo_y_all,1);
protection_hos_3rd_mo_y_upper  = prctile (protection_hos_3rd_mo_y_all,97.5,1);
protection_hos_3rd_mo_y_lower  = prctile (protection_hos_3rd_mo_y_all,2.5,1);


plot(x,protection_hos_3rd_mo_y_mean,'LineWidth',linesize,'Color',[1 0.7882 0.0471]);
hold on;

yline(0.8,'--','Color',[0.75 0.75 0.75],'LineWidth',1.5);
yline(0.6,'--','Color',[0.75 0.75 0.75],'LineWidth',1.5);
yline(0.4,'--','Color',[0.75 0.75 0.75],'LineWidth',1.5);
yline(0.2,'--','Color',[0.75 0.75 0.75],'LineWidth',1.5);

patch([x,flip(x)],[protection_hos_3rd_mo_y_lower,flip(protection_hos_3rd_mo_y_upper)],...
    [1 0.7882 0.0471],'EdgeColor','None','FaceAlpha',0.1);
hold on;


% xlabel('Days');
ylabel({'3-dose protection against';'non-critical hospitalization'},'Units','normalized',...,
    'Position',[label_offset,0.5,0],'FontName','Times New Roman','FontSize',fontsize2)
set(gca,'FontName','Times New Roman','FontSize',fontsize2);
ylim([0,1]);
yticks([0.2, 0.4, 0.6, 0.8, 1]);
yticklabels({'20%','40%','60%','80%','100%'});
% legend('young (0-49 years)','Location','southwest','Box', 'off',...,
%     'FontName','Times New Roman','FontSize',fontsize2);
% uistack(legend, 'bottom');
text(abcd_offset1,1,{'G'},'Units','normalized','FontSize',fontsize2,'FontWeight','bold',...,
    'HorizontalAlignment','center','VerticalAlignment','top','FontName','Times New Roman');
box on 


%% ================== 新增：提取每条轨迹峰值、x=90、x=200 统计 ==================
[n_draw, ~] = size(protection_hos_3rd_mo_y_all);
peak_vals_3rd_mo_y  = zeros(n_draw,1);
val_x90_3rd_mo_y    = zeros(n_draw,1);
val_x200_3rd_mo_y   = zeros(n_draw,1);
peak_day_3rd_mo_y   = zeros(n_draw,1);  % 记录峰值对应的天数

for i = 1:n_draw
    trace = protection_hos_3rd_mo_y_all(i,:);
    [peak_vals_3rd_mo_y(i), idx_max] = max(trace);
    peak_day_3rd_mo_y(i) = x(idx_max);    % 峰值发生在哪一天
    val_x90_3rd_mo_y(i)  = trace(90);     % x=90
    val_x200_3rd_mo_y(i) = trace(200);    % x=200
end

% 计算均值 + 95% CrI
peak_mean_3rd_mo_y    = mean(peak_vals_3rd_mo_y);
peak_lower_3rd_mo_y   = prctile(peak_vals_3rd_mo_y, 2.5);
peak_upper_3rd_mo_y   = prctile(peak_vals_3rd_mo_y, 97.5);

peakday_mean_3rd_mo_y = mean(peak_day_3rd_mo_y);
peakday_low_3rd_mo_y  = prctile(peak_day_3rd_mo_y, 2.5);
peakday_up_3rd_mo_y   = prctile(peak_day_3rd_mo_y, 97.5);

x90_mean_3rd_mo_y     = mean(val_x90_3rd_mo_y);
x90_lower_3rd_mo_y    = prctile(val_x90_3rd_mo_y, 2.5);
x90_upper_3rd_mo_y    = prctile(val_x90_3rd_mo_y, 97.5);

x200_mean_3rd_mo_y    = mean(val_x200_3rd_mo_y);
x200_lower_3rd_mo_y   = prctile(val_x200_3rd_mo_y, 2.5);
x200_upper_3rd_mo_y   = prctile(val_x200_3rd_mo_y, 97.5);

% 命令窗口打印结果
fprintf('\n==========G. 3针疫苗 non-critical protection (0-49y年轻人) ==========\n');
fprintf('保护力峰值: %.4f (95%%CrI: %.4f, %.4f)\n',peak_mean_3rd_mo_y,peak_lower_3rd_mo_y,peak_upper_3rd_mo_y);
fprintf('峰值时间: %.1f (95%%CrI: %.1f, %.1f)\n',peakday_mean_3rd_mo_y,peakday_low_3rd_mo_y,peakday_up_3rd_mo_y);
fprintf('第90天保护力: %.4f (95%%CrI: %.4f, %.4f)\n',x90_mean_3rd_mo_y,x90_lower_3rd_mo_y,x90_upper_3rd_mo_y);
fprintf('第200天保护力: %.4f (95%%CrI: %.4f, %.4f)\n',x200_mean_3rd_mo_y,x200_lower_3rd_mo_y,x200_upper_3rd_mo_y);




ax8 = axes('Position', pos8); 
axes(ax8)

protection_hos_3rd_mo_m_all =zeros(n_draw , length(x));

for i = 1:n_draw
kappa_2nd_mo_m = sample_selected{i,14};
    omega_2nd_mo_m = sample_selected{i,38};
    boosting_2_200 = 1-exp((log(1/50)/6)*(200-1));
    hp2_mo_m_200 = kappa_2nd_mo_m .* boosting_2_200 .* exp(log(omega_2nd_mo_m)*((200-1)/89).^0.8);

    kappa_3rd_mo_m = sample_selected{i,26};
    omega_3rd_mo_m = sample_selected{i,44};
    B_init = min( max( hp2_mo_m_200 ./ kappa_3rd_mo_m , 0 ), 1 );
    boosting_3 = B_init + (1-B_init)*( 1-exp((log(1/50)/6)*(x-1)) );

    protection_hos_3rd_mo_m = kappa_3rd_mo_m.*boosting_3.* exp(log(omega_3rd_mo_m)*((x-1)/89).^0.8);
    protection_hos_3rd_mo_m_all(i,:) = protection_hos_3rd_mo_m';
end

protection_hos_3rd_mo_m_mean = mean(protection_hos_3rd_mo_m_all,1);
protection_hos_3rd_mo_m_upper  = prctile (protection_hos_3rd_mo_m_all,97.5,1);
protection_hos_3rd_mo_m_lower  = prctile (protection_hos_3rd_mo_m_all,2.5,1);

plot(x,protection_hos_3rd_mo_m_mean,'LineWidth',linesize,'Color',[0.3804 0.6039 0.9647]);
hold on;

yline(0.8,'--','Color',[0.75 0.75 0.75],'LineWidth',1.5);
yline(0.6,'--','Color',[0.75 0.75 0.75],'LineWidth',1.5);
yline(0.4,'--','Color',[0.75 0.75 0.75],'LineWidth',1.5);
yline(0.2,'--','Color',[0.75 0.75 0.75],'LineWidth',1.5);


patch([x,flip(x)],[protection_hos_3rd_mo_m_lower,flip(protection_hos_3rd_mo_m_upper)],...
    [0.3804 0.6039 0.9647],'EdgeColor','None','FaceAlpha',0.1);
hold on;

% xlabel('Days');
% ylabel('Vaccine protection','Units','normalized','Position',[label_offset,0.5,0])
set(gca,'FontName','Times New Roman','FontSize',fontsize2);
ylim([0,1]);
yticks([0.2, 0.4, 0.6, 0.8, 1]);
yticklabels({'20%','40%','60%','80%','100%'});
% legend('middle-aged (50-79 years)','Location','southwest','Box', 'off',...,
%     'FontName','Times New Roman','FontSize',fontsize2);
% uistack(legend, 'bottom');
text(abcd_offset,1,{'H'},'Units','normalized','FontSize',fontsize2,'FontWeight','bold',...,
    'HorizontalAlignment','center','VerticalAlignment','top','FontName','Times New Roman');
box on 


%% ================== 新增：提取每条轨迹峰值、x=90、x=200 统计 ==================
[n_draw, ~] = size(protection_hos_3rd_mo_m_all);
peak_vals_3rd_mo_m  = zeros(n_draw,1);
val_x90_3rd_mo_m    = zeros(n_draw,1);
val_x200_3rd_mo_m   = zeros(n_draw,1);
peak_day_3rd_mo_m   = zeros(n_draw,1);  % 记录峰值对应的天数

for i = 1:n_draw
    trace = protection_hos_3rd_mo_m_all(i,:);
    [peak_vals_3rd_mo_m(i), idx_max] = max(trace);
    peak_day_3rd_mo_m(i) = x(idx_max);    % 峰值发生在哪一天
    val_x90_3rd_mo_m(i)  = trace(90);     % x=90
    val_x200_3rd_mo_m(i) = trace(200);    % x=200
end

% 计算均值 + 95% CrI
peak_mean_3rd_mo_m    = mean(peak_vals_3rd_mo_m);
peak_lower_3rd_mo_m   = prctile(peak_vals_3rd_mo_m, 2.5);
peak_upper_3rd_mo_m   = prctile(peak_vals_3rd_mo_m, 97.5);

peakday_mean_3rd_mo_m = mean(peak_day_3rd_mo_m);
peakday_low_3rd_mo_m  = prctile(peak_day_3rd_mo_m, 2.5);
peakday_up_3rd_mo_m   = prctile(peak_day_3rd_mo_m, 97.5);

x90_mean_3rd_mo_m     = mean(val_x90_3rd_mo_m);
x90_lower_3rd_mo_m    = prctile(val_x90_3rd_mo_m, 2.5);
x90_upper_3rd_mo_m    = prctile(val_x90_3rd_mo_m, 97.5);

x200_mean_3rd_mo_m    = mean(val_x200_3rd_mo_m);
x200_lower_3rd_mo_m   = prctile(val_x200_3rd_mo_m, 2.5);
x200_upper_3rd_mo_m   = prctile(val_x200_3rd_mo_m, 97.5);

% 命令窗口打印结果
fprintf('\n==========H. 3剂疫苗 non-critical protection (50-79中年人) ==========\n');
fprintf('保护力峰值: %.4f (95%%CrI: %.4f, %.4f)\n',peak_mean_3rd_mo_m,peak_lower_3rd_mo_m,peak_upper_3rd_mo_m);
fprintf('峰值时间: %.1f (95%%CrI: %.1f, %.1f)\n',peakday_mean_3rd_mo_m,peakday_low_3rd_mo_m,peakday_up_3rd_mo_m);
fprintf('第90天保护力: %.4f (95%%CrI: %.4f, %.4f)\n',x90_mean_3rd_mo_m,x90_lower_3rd_mo_m,x90_upper_3rd_mo_m);
fprintf('第200天保护力: %.4f (95%%CrI: %.4f, %.4f)\n',x200_mean_3rd_mo_m,x200_lower_3rd_mo_m,x200_upper_3rd_mo_m);




ax9 = axes('Position', pos9); 
axes(ax9)

protection_hos_3rd_mo_e_all =zeros(n_draw , length(x));

for i = 1:n_draw
kappa_2nd_mo_e = sample_selected{i,15};
    omega_2nd_mo_e = sample_selected{i,39};
    boosting_2_200 = 1-exp((log(1/50)/6)*(200-1));
    hp2_mo_e_200 = kappa_2nd_mo_e .* boosting_2_200 .* exp(log(omega_2nd_mo_e)*((200-1)/89).^0.8);

    kappa_3rd_mo_e = sample_selected{i,27};
    omega_3rd_mo_e = sample_selected{i,45};
    B_init = min( max( hp2_mo_e_200 ./ kappa_3rd_mo_e , 0 ), 1 );
    boosting_3 = B_init + (1-B_init)*( 1-exp((log(1/50)/6)*(x-1)) );

    protection_hos_3rd_mo_e = kappa_3rd_mo_e.*boosting_3.*exp(log(omega_3rd_mo_e)*((x-1)/89).^0.8);
    protection_hos_3rd_mo_e_all(i,:) = protection_hos_3rd_mo_e';
end

protection_hos_3rd_mo_e_mean = mean(protection_hos_3rd_mo_e_all,1);
protection_hos_3rd_mo_e_upper  = prctile (protection_hos_3rd_mo_e_all,97.5,1);
protection_hos_3rd_mo_e_lower  = prctile (protection_hos_3rd_mo_e_all,2.5,1);


plot(x,protection_hos_3rd_mo_e_mean,'LineWidth',linesize,'Color',[0.9255 0.1686 0.1412]);
hold on;

patch([x,flip(x)],[protection_hos_3rd_mo_e_lower,flip(protection_hos_3rd_mo_e_upper)],...
    [0.9255 0.1686 0.1412],'EdgeColor','None','FaceAlpha',0.1);
hold on;

yline(0.8,'--','Color',[0.75 0.75 0.75],'LineWidth',1.5);
yline(0.6,'--','Color',[0.75 0.75 0.75],'LineWidth',1.5);
yline(0.4,'--','Color',[0.75 0.75 0.75],'LineWidth',1.5);
yline(0.2,'--','Color',[0.75 0.75 0.75],'LineWidth',1.5);


% xlabel('Days');
% ylabel('Vaccine protection','Units','normalized','Position',[label_offset,0.5,0])
set(gca,'FontName','Times New Roman','FontSize',fontsize2);
ylim([0,1]);
yticks([0.2, 0.4, 0.6, 0.8, 1]);
yticklabels({'20%','40%','60%','80%','100%'});
% legend('elderly (\geq 80 years)','Interpreter','tex',...,
%     'Location','southwest','Box', 'off','FontName','Times New Roman','FontSize',fontsize2);
% uistack(legend, 'bottom');
text(abcd_offset,1,{'I'},'Units','normalized','FontSize',fontsize2,'FontWeight','bold',...,
    'HorizontalAlignment','center','VerticalAlignment','top','FontName','Times New Roman');
box on 

%% ================== 新增：提取每条轨迹峰值、x=90、x=200 统计 ==================
[n_draw, ~] = size(protection_hos_3rd_mo_e_all);
peak_vals_3rd_mo_e  = zeros(n_draw,1);
val_x90_3rd_mo_e    = zeros(n_draw,1);
val_x200_3rd_mo_e   = zeros(n_draw,1);
peak_day_3rd_mo_e   = zeros(n_draw,1);  % 记录峰值对应的天数

for i = 1:n_draw
    trace = protection_hos_3rd_mo_e_all(i,:);
    [peak_vals_3rd_mo_e(i), idx_max] = max(trace);
    peak_day_3rd_mo_e(i) = x(idx_max);    % 峰值发生在哪一天
    val_x90_3rd_mo_e(i)  = trace(90);     % x=90
    val_x200_3rd_mo_e(i) = trace(200);    % x=200
end

% 计算均值 + 95% CrI
peak_mean_3rd_mo_e    = mean(peak_vals_3rd_mo_e);
peak_lower_3rd_mo_e   = prctile(peak_vals_3rd_mo_e, 2.5);
peak_upper_3rd_mo_e   = prctile(peak_vals_3rd_mo_e, 97.5);

peakday_mean_3rd_mo_e = mean(peak_day_3rd_mo_e);
peakday_low_3rd_mo_e  = prctile(peak_day_3rd_mo_e, 2.5);
peakday_up_3rd_mo_e   = prctile(peak_day_3rd_mo_e, 97.5);

x90_mean_3rd_mo_e     = mean(val_x90_3rd_mo_e);
x90_lower_3rd_mo_e    = prctile(val_x90_3rd_mo_e, 2.5);
x90_upper_3rd_mo_e    = prctile(val_x90_3rd_mo_e, 97.5);

x200_mean_3rd_mo_e    = mean(val_x200_3rd_mo_e);
x200_lower_3rd_mo_e   = prctile(val_x200_3rd_mo_e, 2.5);
x200_upper_3rd_mo_e   = prctile(val_x200_3rd_mo_e, 97.5);

% 命令窗口打印结果
fprintf('\n==========I. 3剂疫苗 non-critical protection (80+老年人) ==========\n');
fprintf('保护力峰值: %.4f (95%%CrI: %.4f, %.4f)\n',peak_mean_3rd_mo_e,peak_lower_3rd_mo_e,peak_upper_3rd_mo_e);
fprintf('峰值时间: %.1f (95%%CrI: %.1f, %.1f)\n',peakday_mean_3rd_mo_e,peakday_low_3rd_mo_e,peakday_up_3rd_mo_e);
fprintf('第90天保护力: %.4f (95%%CrI: %.4f, %.4f)\n',x90_mean_3rd_mo_e,x90_lower_3rd_mo_e,x90_upper_3rd_mo_e);
fprintf('第200天保护力: %.4f (95%%CrI: %.4f, %.4f)\n',x200_mean_3rd_mo_e,x200_lower_3rd_mo_e,x200_upper_3rd_mo_e);




ax10 = axes('Position', pos10); 
axes(ax10)

protection_hos_3rd_cr_y_all =zeros(n_draw , length(x));

for i = 1:n_draw
kappa_2nd_cr_y = sample_selected{i,16};
    omega_2nd_cr_y = sample_selected{i,40};
    boosting_2_200 = 1-exp((log(1/50)/6)*(200-1));
    hp2_cr_y_200 = kappa_2nd_cr_y .* boosting_2_200 .* exp(log(omega_2nd_cr_y)*((200-1)/89).^0.8);

    kappa_3rd_cr_y = sample_selected {i,28};
    omega_3rd_cr_y = sample_selected {i,46};
    B_init = min( max( hp2_cr_y_200 ./ kappa_3rd_cr_y , 0 ), 1 );
    boosting_3 = B_init + (1-B_init)*( 1-exp((log(1/50)/6)*(x-1)) );

    protection_hos_3rd_cr_y =  kappa_3rd_cr_y.*boosting_3.*exp(log(omega_3rd_cr_y)*((x-1)/89).^0.8);
    protection_hos_3rd_cr_y_all(i,:) = protection_hos_3rd_cr_y';
end

protection_hos_3rd_cr_y_mean = mean(protection_hos_3rd_cr_y_all,1);
protection_hos_3rd_cr_y_upper  = prctile (protection_hos_3rd_cr_y_all,97.5,1);
protection_hos_3rd_cr_y_lower  = prctile (protection_hos_3rd_cr_y_all,2.5,1);


plot(x,protection_hos_3rd_cr_y_mean,'LineWidth',linesize,'Color',[1 0.7882 0.0471]);
hold on;

patch([x,flip(x)],[protection_hos_3rd_cr_y_lower,flip(protection_hos_3rd_cr_y_upper)],...
    [1 0.7882 0.0471],'EdgeColor','None','FaceAlpha',0.1);
hold on;

yline(0.8,'--','Color',[0.75 0.75 0.75],'LineWidth',1.5);
yline(0.6,'--','Color',[0.75 0.75 0.75],'LineWidth',1.5);
yline(0.4,'--','Color',[0.75 0.75 0.75],'LineWidth',1.5);
yline(0.2,'--','Color',[0.75 0.75 0.75],'LineWidth',1.5);

xlabel('Days');
ylabel({'3-dose protection against';'critical hospitalization'},'Units','normalized','Position',...,
    [label_offset,0.5,0],'FontName','Times New Roman','FontSize',fontsize2)
set(gca,'FontName','Times New Roman','FontSize',fontsize2);
ylim([0,1]);
yticks([0.2, 0.4, 0.6, 0.8, 1]);
yticklabels({'20%','40%','60%','80%','100%'});
% legend('young (0-49 years)','Location','southwest','Box', 'off',...,
%     'FontName','Times New Roman','FontSize',fontsize2);
% uistack(legend, 'bottom');
text(abcd_offset1,1,{'J'},'Units','normalized','FontSize',fontsize2,'FontWeight','bold',...,
    'HorizontalAlignment','center','VerticalAlignment','top','FontName','Times New Roman');
box on 

%% ================== 新增：提取每条轨迹峰值、x=90、x=200 统计 ==================
[n_draw, ~] = size(protection_hos_3rd_cr_y_all);
peak_vals_3rd_cr_y  = zeros(n_draw,1);
val_x90_3rd_cr_y    = zeros(n_draw,1);
val_x200_3rd_cr_y   = zeros(n_draw,1);
peak_day_3rd_cr_y   = zeros(n_draw,1);  % 记录峰值对应的天数

for i = 1:n_draw
    trace = protection_hos_3rd_cr_y_all(i,:);
    [peak_vals_3rd_cr_y(i), idx_max] = max(trace);
    peak_day_3rd_cr_y(i) = x(idx_max);    % 峰值发生在哪一天
    val_x90_3rd_cr_y(i)  = trace(90);     % x=90
    val_x200_3rd_cr_y(i) = trace(200);    % x=200
end

% 计算均值 + 95% CrI
peak_mean_3rd_cr_y    = mean(peak_vals_3rd_cr_y);
peak_lower_3rd_cr_y   = prctile(peak_vals_3rd_cr_y, 2.5);
peak_upper_3rd_cr_y   = prctile(peak_vals_3rd_cr_y, 97.5);

peakday_mean_3rd_cr_y = mean(peak_day_3rd_cr_y);
peakday_low_3rd_cr_y  = prctile(peak_day_3rd_cr_y, 2.5);
peakday_up_3rd_cr_y   = prctile(peak_day_3rd_cr_y, 97.5);

x90_mean_3rd_cr_y     = mean(val_x90_3rd_cr_y);
x90_lower_3rd_cr_y    = prctile(val_x90_3rd_cr_y, 2.5);
x90_upper_3rd_cr_y    = prctile(val_x90_3rd_cr_y, 97.5);

x200_mean_3rd_cr_y    = mean(val_x200_3rd_cr_y);
x200_lower_3rd_cr_y   = prctile(val_x200_3rd_cr_y, 2.5);
x200_upper_3rd_cr_y   = prctile(val_x200_3rd_cr_y, 97.5);

% 命令窗口打印结果
fprintf('\n==========J. 3剂疫苗 critical protection (0-49y) ==========\n');
fprintf('保护力峰值: %.4f (95%%CrI: %.4f, %.4f)\n',peak_mean_3rd_cr_y,peak_lower_3rd_cr_y,peak_upper_3rd_cr_y);
fprintf('峰值时间: %.1f (95%%CrI: %.1f, %.1f)\n',peakday_mean_3rd_cr_y,peakday_low_3rd_cr_y,peakday_up_3rd_cr_y);
fprintf('第90天保护力: %.4f (95%%CrI: %.4f, %.4f)\n',x90_mean_3rd_cr_y,x90_lower_3rd_cr_y,x90_upper_3rd_cr_y);
fprintf('第200天保护力: %.4f (95%%CrI: %.4f, %.4f)\n',x200_mean_3rd_cr_y,x200_lower_3rd_cr_y,x200_upper_3rd_cr_y);




ax11 = axes('Position', pos11); 
axes(ax11)

protection_hos_3rd_cr_m_all =zeros(n_draw , length(x));

for i = 1:n_draw

    kappa_2nd_cr_m = sample_selected{i,17};
    omega_2nd_cr_m = sample_selected{i,41};
    boosting_2_200 = 1-exp((log(1/50)/6)*(200-1));
    hp2_cr_m_200 = kappa_2nd_cr_m .* boosting_2_200 .* exp(log(omega_2nd_cr_m)*((200-1)/89).^0.8);

    kappa_3rd_cr_m = sample_selected{i,29};
    omega_3rd_cr_m = sample_selected{i,47};
    B_init = min( max( hp2_cr_m_200 ./ kappa_3rd_cr_m , 0 ), 1 );
    boosting_3 = B_init + (1-B_init)*( 1-exp((log(1/50)/6)*(x-1)) );

    protection_hos_3rd_cr_m = kappa_3rd_cr_m.*boosting_3.*exp(log(omega_3rd_cr_m)*((x-1)/89).^0.8);
    protection_hos_3rd_cr_m_all(i,:) = protection_hos_3rd_cr_m';

end

protection_hos_3rd_cr_m_mean = mean(protection_hos_3rd_cr_m_all,1);
protection_hos_3rd_cr_m_upper  = prctile (protection_hos_3rd_cr_m_all,97.5,1);
protection_hos_3rd_cr_m_lower  = prctile (protection_hos_3rd_cr_m_all,2.5,1);


plot(x,protection_hos_3rd_cr_m_mean,'LineWidth',linesize,'Color',[0.3804 0.6039 0.9647]);
hold on;

patch([x,flip(x)],[protection_hos_3rd_cr_m_lower,flip(protection_hos_3rd_cr_m_upper)],...
    [0.3804 0.6039 0.9647],'EdgeColor','None','FaceAlpha',0.1);
hold on;

yline(0.8,'--','Color',[0.75 0.75 0.75],'LineWidth',1.5);
yline(0.6,'--','Color',[0.75 0.75 0.75],'LineWidth',1.5);
yline(0.4,'--','Color',[0.75 0.75 0.75],'LineWidth',1.5);
yline(0.2,'--','Color',[0.75 0.75 0.75],'LineWidth',1.5);


xlabel('Days');
% ylabel('Vaccine protection','Units','normalized','Position',[label_offset,0.5,0])
set(gca,'FontName','Times New Roman','FontSize',fontsize2);
ylim([0,1]);
yticks([0.2, 0.4, 0.6, 0.8, 1]);
yticklabels({'20%','40%','60%','80%','100%'});
% legend('middle-aged (50-79 years)','Location','southwest','Box', 'off',...,
%     'FontName','Times New Roman','FontSize',fontsize2);
% uistack(legend, 'bottom');
text(abcd_offset,1,{'K'},'Units','normalized','FontSize',fontsize2,'FontWeight','bold',...,
    'HorizontalAlignment','center','VerticalAlignment','top','FontName','Times New Roman');
box on 


%% ================== 新增：提取每条轨迹峰值、x=90、x=200 统计 ==================
[n_draw, ~] = size(protection_hos_3rd_cr_m_all);
peak_vals_3rd_cr_m  = zeros(n_draw,1);
val_x90_3rd_cr_m    = zeros(n_draw,1);
val_x200_3rd_cr_m   = zeros(n_draw,1);
peak_day_3rd_cr_m   = zeros(n_draw,1);  % 记录峰值对应的天数

for i = 1:n_draw
    trace = protection_hos_3rd_cr_m_all(i,:);
    [peak_vals_3rd_cr_m(i), idx_max] = max(trace);
    peak_day_3rd_cr_m(i) = x(idx_max);    % 峰值发生在哪一天
    val_x90_3rd_cr_m(i)  = trace(90);     % x=90
    val_x200_3rd_cr_m(i) = trace(200);    % x=200
end

% 计算均值 + 95% CrI
peak_mean_3rd_cr_m    = mean(peak_vals_3rd_cr_m);
peak_lower_3rd_cr_m   = prctile(peak_vals_3rd_cr_m, 2.5);
peak_upper_3rd_cr_m   = prctile(peak_vals_3rd_cr_m, 97.5);

peakday_mean_3rd_cr_m = mean(peak_day_3rd_cr_m);
peakday_low_3rd_cr_m  = prctile(peak_day_3rd_cr_m, 2.5);
peakday_up_3rd_cr_m   = prctile(peak_day_3rd_cr_m, 97.5);

x90_mean_3rd_cr_m     = mean(val_x90_3rd_cr_m);
x90_lower_3rd_cr_m    = prctile(val_x90_3rd_cr_m, 2.5);
x90_upper_3rd_cr_m    = prctile(val_x90_3rd_cr_m, 97.5);

x200_mean_3rd_cr_m    = mean(val_x200_3rd_cr_m);
x200_lower_3rd_cr_m   = prctile(val_x200_3rd_cr_m, 2.5);
x200_upper_3rd_cr_m   = prctile(val_x200_3rd_cr_m, 97.5);

% 命令窗口打印结果
fprintf('\n==========K.  3剂疫苗 critical protection (50-79中年人) ==========\n');
fprintf('保护力峰值: %.4f (95%%CrI: %.4f, %.4f)\n',peak_mean_3rd_cr_m,peak_lower_3rd_cr_m,peak_upper_3rd_cr_m);
fprintf('峰值时间: %.1f (95%%CrI: %.1f, %.1f)\n',peakday_mean_3rd_cr_m,peakday_low_3rd_cr_m,peakday_up_3rd_cr_m);
fprintf('第90天保护力: %.4f (95%%CrI: %.4f, %.4f)\n',x90_mean_3rd_cr_m,x90_lower_3rd_cr_m,x90_upper_3rd_cr_m);
fprintf('第200天保护力: %.4f (95%%CrI: %.4f, %.4f)\n',x200_mean_3rd_cr_m,x200_lower_3rd_cr_m,x200_upper_3rd_cr_m);






ax12 = axes('Position', pos12); 
axes(ax12)

protection_hos_3rd_cr_e_all =zeros(n_draw , length(x));

for i = 1:n_draw
    
    kappa_2nd_cr_e = sample_selected{i,18};
    omega_2nd_cr_e = sample_selected{i,42};
    boosting_2_200 = 1-exp((log(1/50)/6)*(200-1));
    hp2_cr_e_200 = kappa_2nd_cr_e .* boosting_2_200 .* exp(log(omega_2nd_cr_e)*((200-1)/89).^0.8);

    kappa_3rd_cr_e = sample_selected {i,30};
    omega_3rd_cr_e = sample_selected {i,48};
    B_init = min( max( hp2_cr_e_200 ./ kappa_3rd_cr_e , 0 ), 1 );
    boosting_3 = B_init + (1-B_init)*( 1-exp((log(1/50)/6)*(x-1)) );

    protection_hos_3rd_cr_e = kappa_3rd_cr_e.*boosting_3.*exp(log(omega_3rd_cr_e)*((x-1)/89).^0.8);
    protection_hos_3rd_cr_e_all(i,:) = protection_hos_3rd_cr_e';

end


protection_hos_3rd_cr_e_mean = mean(protection_hos_3rd_cr_e_all,1);
protection_hos_3rd_cr_e_upper  = prctile (protection_hos_3rd_cr_e_all,97.5,1);
protection_hos_3rd_cr_e_lower  = prctile (protection_hos_3rd_cr_e_all,2.5,1);


plot(x,protection_hos_3rd_cr_e_mean,'LineWidth',linesize,'Color',[0.9255 0.1686 0.1412]);
hold on;

patch([x,flip(x)],[protection_hos_3rd_cr_e_lower,flip(protection_hos_3rd_cr_e_upper)],...
    [0.9255 0.1686 0.1412],'EdgeColor','None','FaceAlpha',0.1);
hold on;

yline(0.8,'--','Color',[0.75 0.75 0.75],'LineWidth',1.5);
yline(0.6,'--','Color',[0.75 0.75 0.75],'LineWidth',1.5);
yline(0.4,'--','Color',[0.75 0.75 0.75],'LineWidth',1.5);
yline(0.2,'--','Color',[0.75 0.75 0.75],'LineWidth',1.5);


xlabel('Days');
% ylabel('Vaccine protection','Units','normalized','Position',[label_offset,0.5,0])
set(gca,'FontSize',fontsize2,'FontName','Times New Roman');
ylim([0,1]);
yticks([0.2, 0.4, 0.6, 0.8, 1]);
yticklabels({'20%','40%','60%','80%','100%'});
% legend('elderly (\geq 80 years)','Interpreter','tex',...,
%     'Location','southwest','Box', 'off','FontName','Times New Roman','FontSize',fontsize2);
% uistack(legend, 'bottom');
text(abcd_offset,1,{'L'},'Units','normalized','FontSize',fontsize2,'FontWeight','bold',...,
    'HorizontalAlignment','center','VerticalAlignment','top','FontName','Times New Roman');
box on 


%% ================== 新增：提取每条轨迹峰值、x=90、x=200 统计 ==================
[n_draw, ~] = size(protection_hos_3rd_cr_e_all);
peak_vals_3rd_cr_e  = zeros(n_draw,1);
val_x90_3rd_cr_e    = zeros(n_draw,1);
val_x200_3rd_cr_e   = zeros(n_draw,1);
peak_day_3rd_cr_e   = zeros(n_draw,1);  % 记录峰值对应的天数

for i = 1:n_draw
    trace = protection_hos_3rd_cr_e_all(i,:);
    [peak_vals_3rd_cr_e(i), idx_max] = max(trace);
    peak_day_3rd_cr_e(i) = x(idx_max);    % 峰值发生在哪一天
    val_x90_3rd_cr_e(i)  = trace(90);     % x=90
    val_x200_3rd_cr_e(i) = trace(200);    % x=200
end

% 计算均值 + 95% CrI
peak_mean_3rd_cr_e    = mean(peak_vals_3rd_cr_e);
peak_lower_3rd_cr_e   = prctile(peak_vals_3rd_cr_e, 2.5);
peak_upper_3rd_cr_e   = prctile(peak_vals_3rd_cr_e, 97.5);

peakday_mean_3rd_cr_e = mean(peak_day_3rd_cr_e);
peakday_low_3rd_cr_e  = prctile(peak_day_3rd_cr_e, 2.5);
peakday_up_3rd_cr_e   = prctile(peak_day_3rd_cr_e, 97.5);

x90_mean_3rd_cr_e     = mean(val_x90_3rd_cr_e);
x90_lower_3rd_cr_e    = prctile(val_x90_3rd_cr_e, 2.5);
x90_upper_3rd_cr_e    = prctile(val_x90_3rd_cr_e, 97.5);

x200_mean_3rd_cr_e    = mean(val_x200_3rd_cr_e);
x200_lower_3rd_cr_e   = prctile(val_x200_3rd_cr_e, 2.5);
x200_upper_3rd_cr_e   = prctile(val_x200_3rd_cr_e, 97.5);

% 命令窗口打印结果
fprintf('\n==========L. 3剂疫苗 critical protection (80+老年人) ==========\n');
fprintf('保护力峰值: %.4f (95%%CrI: %.4f, %.4f)\n',peak_mean_3rd_cr_e,peak_lower_3rd_cr_e,peak_upper_3rd_cr_e);
fprintf('峰值时间: %.1f (95%%CrI: %.1f, %.1f)\n',peakday_mean_3rd_cr_e,peakday_low_3rd_cr_e,peakday_up_3rd_cr_e);
fprintf('第90天保护力: %.4f (95%%CrI: %.4f, %.4f)\n',x90_mean_3rd_cr_e,x90_lower_3rd_cr_e,x90_upper_3rd_cr_e);
fprintf('第200天保护力: %.4f (95%%CrI: %.4f, %.4f)\n',x200_mean_3rd_cr_e,x200_lower_3rd_cr_e,x200_upper_3rd_cr_e);









fig3 = figure('Position', [100, 50, 2000, 1900], 'Units', 'pixels'); 
set(fig3, 'DefaultAxesLooseInset', [0.1, 0.2, 0.05, 0.05]);

%% =============== 重构：6个组合图，拼接2针（1-200天）和3针（201-400天） ===============

% 新的子图位置（3行×2列，更宽）
posA = [0.120, 0.73, 0.38, 0.25];  % 年轻人 non-critical
posB = [0.590, 0.73, 0.38, 0.25];  % 年轻人 critical
posC = [0.120, 0.40, 0.38, 0.25];  % 中年人 non-critical
posD = [0.590, 0.40, 0.38, 0.25];  % 中年人 critical
posE = [0.120, 0.07, 0.38, 0.25];  % 老年人 non-critical
posF = [0.590, 0.07, 0.38, 0.25];  % 老年人 critical

% 颜色
color_yellow = [1 0.7882 0.0471];
color_blue   = [0.3804 0.6039 0.9647];
color_red    = [0.9255 0.1686 0.1412];

% 横轴：2针用1:200，3针用201:400（即原x加200）
x2 = 1:200;
x3 = 201:400;

linesize  = 4;
fontsize3 = 32;

%% ===== 图A: 年轻人 non-critical =====
axA = axes('Position', posA); axes(axA); hold on;
label_offset_A = -0.14; % Y轴标签偏移（相对于坐标轴）
abcd_offset_A = -0.26; % ABCD在Y轴标签左侧的偏移

% 2针（1-200天）
plot(x2, protection_hos_2nd_mo_y_mean, 'LineWidth', linesize, 'Color', color_yellow, 'LineStyle', '-');
patch([x2, fliplr(x2)], [protection_hos_2nd_mo_y_lower, fliplr(protection_hos_2nd_mo_y_upper)], ...
    color_yellow, 'EdgeColor', 'none', 'FaceAlpha', 0.1);

% 3针（201-400天）
plot(x3, protection_hos_3rd_mo_y_mean, 'LineWidth', linesize, 'Color', color_yellow, 'LineStyle', '-');
patch([x3, fliplr(x3)], [protection_hos_3rd_mo_y_lower, fliplr(protection_hos_3rd_mo_y_upper)], ...
    color_yellow, 'EdgeColor', 'none', 'FaceAlpha', 0.1);

% 标记第三针接种时刻（第200天）
xline(200, '--k', 'LineWidth', 2.5);
text(200, 0.95, 'Booster', 'HorizontalAlignment', 'center', 'FontName', 'Times New Roman', 'FontSize', fontsize3-2);

% 参考线
yline(0.8, '--', 'Color', [0.75 0.75 0.75], 'LineWidth', 1.5);
yline(0.6, '--', 'Color', [0.75 0.75 0.75], 'LineWidth', 1.5);
yline(0.4, '--', 'Color', [0.75 0.75 0.75], 'LineWidth', 1.5);
yline(0.2, '--', 'Color', [0.75 0.75 0.75], 'LineWidth', 1.5);

ylabel({'Protection against'; 'hospitalization aged 0-49'}, 'Units', 'normalized', ...
    'Position', [label_offset_A, 0.5, 0], 'FontName', 'Times New Roman', 'FontSize', fontsize3);
set(gca, 'FontName', 'Times New Roman', 'FontSize', fontsize3);

xlim([1, 400]); 
xticks([1, 100, 200, 300, 400]);
xticklabels({'1','100','200(1)','100','200'});

ylim([0, 1]);
yticks([0.2, 0.4, 0.6, 0.8, 1]); 
yticklabels({'20%','40%','60%','80%','100%'});


legend('Non-critical', 'Box', 'off', 'FontName', 'Times New Roman', ...,
    'FontSize', fontsize3, 'Location', 'Northwest');
text(axA, abcd_offset_A,1, {'A'}, 'Units', 'normalized', 'FontSize', fontsize3, 'FontWeight', 'bold', ...
    'HorizontalAlignment', 'left', 'VerticalAlignment', 'top', 'FontName', 'Times New Roman');
box on;

%% ===== 图B: 年轻人 critical =====
axB = axes('Position', posB); 
axes(axB);
hold on;
label_offset_B = -0.15; % Y轴标签偏移（相对于坐标轴）
abcd_offset_B = -0.2; % ABCD在Y轴标签左侧的偏移

plot(x2, protection_hos_2nd_cr_y_mean, 'LineWidth', linesize, 'Color', color_yellow, 'LineStyle', '-');
patch([x2, fliplr(x2)], [protection_hos_2nd_cr_y_lower, fliplr(protection_hos_2nd_cr_y_upper)], ...
    color_yellow, 'EdgeColor', 'none', 'FaceAlpha', 0.1);

plot(x3, protection_hos_3rd_cr_y_mean, 'LineWidth', linesize, 'Color', color_yellow, 'LineStyle', '-');
patch([x3, fliplr(x3)], [protection_hos_3rd_cr_y_lower, fliplr(protection_hos_3rd_cr_y_upper)], ...
    color_yellow, 'EdgeColor', 'none', 'FaceAlpha', 0.1);

xline(200, '--k', 'LineWidth', 2.5);
text(200, 0.95, 'Booster', 'HorizontalAlignment', 'center', 'FontName', 'Times New Roman', 'FontSize', fontsize3-2);

yline(0.8, '--', 'Color', [0.75 0.75 0.75], 'LineWidth', 1.5);
yline(0.6, '--', 'Color', [0.75 0.75 0.75], 'LineWidth', 1.5);
yline(0.4, '--', 'Color', [0.75 0.75 0.75], 'LineWidth', 1.5);
yline(0.2, '--', 'Color', [0.75 0.75 0.75], 'LineWidth', 1.5);

% ylabel({'Protection against'; 'critical hospitalization'}, 'Units', 'normalized', ...
%     'Position', [label_offset_B, 0.5, 0], 'FontName', 'Times New Roman', 'FontSize', fontsize3);
set(gca, 'FontName', 'Times New Roman', 'FontSize', fontsize3);

xlim([1, 400]); 
xticks([1, 100, 200, 300, 400]);
xticklabels({'1','100','200(1)','100','200'});

ylim([0, 1]);
yticks([0.2, 0.4, 0.6, 0.8, 1]); 
yticklabels({'20%','40%','60%','80%','100%'});

legend('Critical', 'Box', 'off', 'FontName', 'Times New Roman', 'FontSize', fontsize3, 'Location', 'northwest');
text(axB, abcd_offset_B,1, {'B'}, 'Units', 'normalized', 'FontSize', fontsize3, 'FontWeight', 'bold', ...
    'HorizontalAlignment', 'left', 'VerticalAlignment', 'top', 'FontName', 'Times New Roman');
box on;

%% ===== 图C: 中年人 non-critical =====
axC = axes('Position', posC); axes(axC); hold on;

label_offset_C = -0.14; % Y轴标签偏移（相对于坐标轴）
abcd_offset_C = -0.26; % ABCD在Y轴标签左侧的偏移

plot(x2, protection_hos_2nd_mo_m_mean, 'LineWidth', linesize, 'Color', color_blue, 'LineStyle', '-');
patch([x2, fliplr(x2)], [protection_hos_2nd_mo_m_lower, fliplr(protection_hos_2nd_mo_m_upper)], ...
    color_blue, 'EdgeColor', 'none', 'FaceAlpha', 0.1);

plot(x3, protection_hos_3rd_mo_m_mean, 'LineWidth', linesize, 'Color', color_blue, 'LineStyle', '-');
patch([x3, fliplr(x3)], [protection_hos_3rd_mo_m_lower, fliplr(protection_hos_3rd_mo_m_upper)], ...
    color_blue, 'EdgeColor', 'none', 'FaceAlpha', 0.1);

xline(200, '--k', 'LineWidth', 2.5);
text(200, 0.95, 'Booster', 'HorizontalAlignment', 'center', 'FontName', 'Times New Roman', 'FontSize', fontsize3-2);

yline(0.8, '--', 'Color', [0.75 0.75 0.75], 'LineWidth', 1.5);
yline(0.6, '--', 'Color', [0.75 0.75 0.75], 'LineWidth', 1.5);
yline(0.4, '--', 'Color', [0.75 0.75 0.75], 'LineWidth', 1.5);
yline(0.2, '--', 'Color', [0.75 0.75 0.75], 'LineWidth', 1.5);

ylabel({'Protection against'; 'hospitalization aged 50-79'}, 'Units', 'normalized', ...
    'Position', [label_offset_C, 0.5, 0], 'FontName', 'Times New Roman', 'FontSize', fontsize3);
set(gca, 'FontName', 'Times New Roman', 'FontSize', fontsize3);

xlim([1, 400]); 
xticks([1, 100, 200, 300, 400]);
xticklabels({'1','100','200(1)','100','200'});

ylim([0, 1]);
yticks([0.2, 0.4, 0.6, 0.8, 1]); 
yticklabels({'20%','40%','60%','80%','100%'});

legend('Non-critical', 'Box', 'off', 'FontName', 'Times New Roman', 'FontSize', fontsize3, 'Location', 'northwest');
text(axC, abcd_offset_C,1, {'C'}, 'Units', 'normalized', 'FontSize', fontsize3, 'FontWeight', 'bold', ...
    'HorizontalAlignment', 'left', 'VerticalAlignment', 'top', 'FontName', 'Times New Roman');
box on;

%% ===== 图D: 中年人 critical =====
axD = axes('Position', posD); axes(axD); hold on;

label_offset_D = -0.15; % Y轴标签偏移（相对于坐标轴）
abcd_offset_D = -0.2; % ABCD在Y轴标签左侧的偏移

plot(x2, protection_hos_2nd_cr_m_mean, 'LineWidth', linesize, 'Color', color_blue, 'LineStyle', '-');
patch([x2, fliplr(x2)], [protection_hos_2nd_cr_m_lower, fliplr(protection_hos_2nd_cr_m_upper)], ...
    color_blue, 'EdgeColor', 'none', 'FaceAlpha', 0.1);

plot(x3, protection_hos_3rd_cr_m_mean, 'LineWidth', linesize, 'Color', color_blue, 'LineStyle', '-');
patch([x3, fliplr(x3)], [protection_hos_3rd_cr_m_lower, fliplr(protection_hos_3rd_cr_m_upper)], ...
    color_blue, 'EdgeColor', 'none', 'FaceAlpha', 0.1);

xline(200, '--k', 'LineWidth', 2.5);
text(200, 0.95, 'Booster', 'HorizontalAlignment', 'center', 'FontName', 'Times New Roman', 'FontSize', fontsize3-2);

yline(0.8, '--', 'Color', [0.75 0.75 0.75], 'LineWidth', 1.5);
yline(0.6, '--', 'Color', [0.75 0.75 0.75], 'LineWidth', 1.5);
yline(0.4, '--', 'Color', [0.75 0.75 0.75], 'LineWidth', 1.5);
yline(0.2, '--', 'Color', [0.75 0.75 0.75], 'LineWidth', 1.5);

% ylabel({'Vaccine protection against'; 'critical hospitalization'}, 'Units', 'normalized', ...
%     'Position', [label_offset, 0.5, 0], 'FontName', 'Times New Roman', 'FontSize', fontsize3);
set(gca, 'FontName', 'Times New Roman', 'FontSize', fontsize3);

xlim([1, 400]); 
xticks([1, 100, 200, 300, 400]);
xticklabels({'1','100','200(1)','100','200'});


ylim([0, 1]);
yticks([0.2, 0.4, 0.6, 0.8, 1]); 
yticklabels({'20%','40%','60%','80%','100%'});

legend('Critical', 'Box', 'off', 'FontName', 'Times New Roman', 'FontSize', fontsize3, 'Location', 'northwest');
text(axD, abcd_offset_D,1, {'D'}, 'Units', 'normalized', 'FontSize', fontsize3, 'FontWeight', 'bold', ...
    'HorizontalAlignment', 'left', 'VerticalAlignment', 'top', 'FontName', 'Times New Roman');
box on;




%% ===== 图E: 老年人 non-critical =====
axE = axes('Position', posE); 
axes(axE); 
hold on;

label_offset_E = -0.14; % Y轴标签偏移（相对于坐标轴）
abcd_offset_E = -0.26; % ABCD在Y轴标签左侧的偏移


plot(x2, protection_hos_2nd_mo_e_mean, 'LineWidth', linesize, 'Color', color_red, 'LineStyle', '-');
patch([x2, fliplr(x2)], [protection_hos_2nd_mo_e_lower, fliplr(protection_hos_2nd_mo_e_upper)], ...
    color_red, 'EdgeColor', 'none', 'FaceAlpha', 0.1);

plot(x3, protection_hos_3rd_mo_e_mean, 'LineWidth', linesize, 'Color', color_red, 'LineStyle', '-');
patch([x3, fliplr(x3)], [protection_hos_3rd_mo_e_lower, fliplr(protection_hos_3rd_mo_e_upper)], ...
    color_red, 'EdgeColor', 'none', 'FaceAlpha', 0.1);

xline(200, '--k', 'LineWidth', 2.5);
text(200, 0.95, 'Booster', 'HorizontalAlignment', 'center', 'FontName', 'Times New Roman', 'FontSize', fontsize3-2);

yline(0.8, '--', 'Color', [0.75 0.75 0.75], 'LineWidth', 1.5);
yline(0.6, '--', 'Color', [0.75 0.75 0.75], 'LineWidth', 1.5);
yline(0.4, '--', 'Color', [0.75 0.75 0.75], 'LineWidth', 1.5);
yline(0.2, '--', 'Color', [0.75 0.75 0.75], 'LineWidth', 1.5);

xlabel('Days since the 2nd and 3rd injection', 'FontName', 'Times New Roman', 'FontSize', fontsize3);
ylabel({'Protection against'; 'hospitalization aged \geq 80'}, 'Units', 'normalized', ...
    'Interpreter','tex','Position', [label_offset_E, 0.5, 0], ...,
    'FontName', 'Times New Roman', 'FontSize', fontsize3);
set(gca, 'FontName', 'Times New Roman', 'FontSize', fontsize3);

xlim([1, 400]); 
xticks([1, 100, 200, 300, 400]);
xticklabels({'1','100','200(1)','100','200'});

ylim([0, 1]);
yticks([0.2, 0.4, 0.6, 0.8, 1]);
yticklabels({'20%','40%','60%','80%','100%'});
legend('Non-critical','Box', 'off', 'FontName', 'Times New Roman', 'FontSize', fontsize3, 'Location', 'northwest');
text(axE, abcd_offset_E,1, {'E'}, 'Units', 'normalized', 'FontSize', fontsize3, 'FontWeight', 'bold', ...
    'HorizontalAlignment', 'left', 'VerticalAlignment', 'top', 'FontName', 'Times New Roman');
box on;





%% ===== 图F: 老年人 critical =====
axF = axes('Position', posF);
axes(axF); 
hold on;

label_offset_F = -0.15; % Y轴标签偏移（相对于坐标轴）
abcd_offset_F = -0.2; % ABCD在Y轴标签左侧的偏移

plot(x2, protection_hos_2nd_cr_e_mean, 'LineWidth', linesize, 'Color', color_red, 'LineStyle', '-');
patch([x2, fliplr(x2)], [protection_hos_2nd_cr_e_lower, fliplr(protection_hos_2nd_cr_e_upper)], ...
    color_red, 'EdgeColor', 'none', 'FaceAlpha', 0.1);

plot(x3, protection_hos_3rd_cr_e_mean, 'LineWidth', linesize, 'Color', color_red, 'LineStyle', '-');
patch([x3, fliplr(x3)], [protection_hos_3rd_cr_e_lower, fliplr(protection_hos_3rd_cr_e_upper)], ...
    color_red, 'EdgeColor', 'none', 'FaceAlpha', 0.1);

xline(200, '--k', 'LineWidth', 2.5);
text(200, 0.95, 'Booster', 'HorizontalAlignment', 'center', 'FontName', 'Times New Roman', 'FontSize', fontsize3-2);

yline(0.8, '--', 'Color', [0.75 0.75 0.75], 'LineWidth', 1.5);
yline(0.6, '--', 'Color', [0.75 0.75 0.75], 'LineWidth', 1.5);
yline(0.4, '--', 'Color', [0.75 0.75 0.75], 'LineWidth', 1.5);
yline(0.2, '--', 'Color', [0.75 0.75 0.75], 'LineWidth', 1.5);

xlabel('Days since the 2nd and 3rd injection', 'FontName', 'Times New Roman', 'FontSize', fontsize3);
% ylabel({'Protection against'; 'critical hospitalization'}, 'Units', 'normalized', ...
%     'Position', [label_offset_F, 0.5, 0], 'FontName', 'Times New Roman', 'FontSize', fontsize3);
set(gca, 'FontName', 'Times New Roman', 'FontSize', fontsize3);


xlim([1, 400]); 
xticks([1, 100, 200, 300, 400]);
xticklabels({'1','100','200(1)','100','200'});


ylim([0, 1]);
yticks([0.2, 0.4, 0.6, 0.8, 1]);
yticklabels({'20%','40%','60%','80%','100%'});

legend('Critical', 'Box', 'off', 'FontName', 'Times New Roman', 'FontSize', fontsize3, 'Location', 'northwest');

text(axF, abcd_offset_F,1, {'F'}, 'Units', 'normalized', 'FontSize', fontsize3, 'FontWeight', 'bold', ...
    'HorizontalAlignment', 'left', 'VerticalAlignment', 'top', 'FontName', 'Times New Roman');
box on;


savefig(fig3, 'Figure1_protection_260827.fig');
exportgraphics(fig3, 'Figure1_protection_260827.png', ...
    'Resolution', 800, 'BackgroundColor', 'white');
fprintf('✅ Figure1_protection_260827已保存\n');












