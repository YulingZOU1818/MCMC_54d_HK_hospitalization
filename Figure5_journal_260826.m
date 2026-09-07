clear all;
fig = figure('Position', [100, 50, 1800, 1900], 'Units', 'pixels'); 
set(fig, 'DefaultAxesLooseInset', [0.1, 0.2, 0.05, 0.05]);

% 子图位置参数（归一化单位，[左 下 宽 高]）
pos1 = [0.12, 0.720, 0.84, 0.26]; % 

pos2 = [0.12, 0.415, 0.36, 0.26]; % 
pos3 = [0.60, 0.415, 0.36, 0.26]; % 
pos4 = [0.12, 0.090, 0.36, 0.26]; %
pos5 = [0.60, 0.090, 0.36, 0.26]; % 



fontsize = 30;




x = 0:9;
x1 = 1:9;

ax1 = axes('Position', pos1); 
axes(ax1)

label_offset_A = -0.07; % Y轴标签偏移（相对于坐标轴）
abcd_offset_A = -0.115; % ABCD在Y轴标签左侧的偏移


young_coverage   = [0 0.1,0.1,0.1,0.1, 0.1,0.7,0.7,0.7,0.95];
middle_coverage  = [0 0.1,0.4,0.7,0.7, 0.95,0.7,0.7,0.95,0.95];
elderly_coverage = [0 0.7,0.7,0.7,0.95,0.95,0.7,0.95,0.95,0.95];

Y = [young_coverage(:), middle_coverage(:), elderly_coverage(:)];
b = bar(x, Y, 1);  % 0.5为组总宽度

b(1).FaceColor = [1 0.7882 0.0471];
b(1).EdgeColor = 'none';

b(2).FaceColor = [0.3804 0.6039 0.9647];
b(2).EdgeColor = 'none';

b(3).FaceColor = [0.9255 0.1686 0.1412];
b(3).EdgeColor = 'none';

% hold off

h1 = patch(NaN,NaN,'w','EdgeColor','none','FaceColor','none');
h2 = patch(NaN,NaN,'w','EdgeColor','none','FaceColor','none');

leg = legend([b(1),h1,b(2),h2,b(3)], ...
    {'aged 0‑49 years','','aged 50‑79 years','','aged \geq 80 years'},...
    'Location','northwest','Orientation','horizontal','Box','off');

leg.FontName = 'Times New Roman';
leg.FontSize = fontsize;

% xlabel('Scenario');

ylabel({'Vaccine coverage';' across age groups'},'Units','normalized',...,
    'Position',[label_offset_A,0.5,0],'FontSize',fontsize,'FontName','Times New Roman');
xlim([-0.6,9.6]);


% =====帽形方括号（帽子扣在1‑4上方）=====
ax_pos = ax1.Position;
xL_ax1 = 0.7;    % 1号柱子左边界
xR_ax1 = 5.3;    % 5号柱子右边界
y_top_ax = 0.67;   % axes归一化，严格略大于1，不要超过1.03
drop_len_ax = 0.020;

% axes坐标 → figure归一化（仅用于画线括号）
xL1 = ax_pos(1) + (xL_ax1 - ax1.XLim(1))/(ax1.XLim(2)-ax1.XLim(1)) * ax_pos(3);
xR1 = ax_pos(1) + (xR_ax1 - ax1.XLim(1))/(ax1.XLim(2)-ax1.XLim(1)) * ax_pos(3);
yMid = ax_pos(2) + y_top_ax * ax_pos(4);
yEnd = ax_pos(2) + (y_top_ax - drop_len_ax) * ax_pos(4);

% 绘制帽括号三条线
annotation('line',[xL1, xL1],[yMid, yEnd],'Color','k','LineWidth',1.5);
annotation('line',[xL1, xR1],[yMid, yMid],'Color','k','LineWidth',1.5);
annotation('line',[xR1, xR1],[yMid, yEnd],'Color','k','LineWidth',1.5);

annotation(fig,'textbox',[0.17, 0.87,0.5,0.05],...
    'String','low coverage in aged 0-49 years',...
    'EdgeColor','none',...
    'FontName','Times New Roman',...
    'FontSize',fontsize-4,...
    'HorizontalAlignment','center');
hold on 

xL_ax2 = 5.7;    % 6号柱子左边界
xR_ax2 = 8.3;    % 8号柱子右边界

xL2 = ax_pos(1) + (xL_ax2 - ax1.XLim(1))/(ax1.XLim(2)-ax1.XLim(1)) * ax_pos(3);
xR2 = ax_pos(1) + (xR_ax2 - ax1.XLim(1))/(ax1.XLim(2)-ax1.XLim(1)) * ax_pos(3);
annotation('line',[xL2, xL2],[yMid, yEnd],'Color','k','LineWidth',1.5);
annotation('line',[xL2, xR2],[yMid, yMid],'Color','k','LineWidth',1.5);
annotation('line',[xR2, xR2],[yMid, yEnd],'Color','k','LineWidth',1.5);

annotation(fig,'textbox',[0.50, 0.87,0.5,0.05],...
    'String','middle coverage in aged 0-49 years',...
    'EdgeColor','none',...
    'FontName','Times New Roman',...
    'FontSize',fontsize-6,...
    'HorizontalAlignment','center');
hold on 

xL_ax3 = 8.7;    % 5号柱子左边界
xR_ax3 = 9.3;    % 7号柱子右边界

xL3 = ax_pos(1) + (xL_ax3 - ax1.XLim(1))/(ax1.XLim(2)-ax1.XLim(1)) * ax_pos(3);
xR3 = ax_pos(1) + (xR_ax3 - ax1.XLim(1))/(ax1.XLim(2)-ax1.XLim(1)) * ax_pos(3);
annotation('line',[xL3, xL3],[yMid, yEnd],'Color','k','LineWidth',1.5);
annotation('line',[xL3, xR3],[yMid, yMid],'Color','k','LineWidth',1.5);
annotation('line',[xR3, xR3],[yMid, yEnd],'Color','k','LineWidth',1.5);

annotation(fig,'textbox',[0.66, 0.87,0.5,0.05],...
    'String','high',...
    'EdgeColor','none',...
    'FontName','Times New Roman',...
    'FontSize',fontsize-6,...
    'HorizontalAlignment','center');
hold on 

ylim([0,1.5]);
yticks([0.2, 0.4, 0.6, 0.8, 1]);
yticklabels({'20%','40%','60%','80%','100%'});

set(gca,'FontName','Times New Roman','FontSize',fontsize)

text(ax1, abcd_offset_A,1,{'A'},'Units','normalized','FontWeight','bold',...,
    'HorizontalAlignment','center','VerticalAlignment','top',...,
    'FontSize',fontsize,'FontName','Times New Roman');

xticks(ax1,0:9);
set(gca,'Box','on');
grid off;






ax2 = axes('Position',pos2);

label_offset_B = -0.16; % Y轴标签偏移（相对于坐标轴）
abcd_offset_B = -0.27; % ABCD在Y轴标签左侧的偏移

%% ====================== 新数据 ======================
% total occupancy reduction（点估计, CrI下限, CrI上限）
total_est  = [10.57, 14.58, 18.25, 20.79, 23.57, 22.58, 25.09, 27.84, 29.44];
total_low  = [8.17, 11.94, 14.80, 16.95, 19.22, 19.41, 21.62, 23.85, 25.46];
total_high = [13.24, 17.41, 21.58, 24.66, 27.73, 26.00, 29.17, 32.07, 33.82];


% critical occupancy reduction
crit_est  = [15.02, 22.73, 29.52, 32.87, 37.79, 34.51, 37.84, 42.69, 44.43];
crit_low  = [11.58, 18.95, 24.51, 27.38, 31.57, 29.73, 32.79, 37.01, 38.60];
crit_high = [18.70, 26.91, 34.80, 38.44, 44.43, 39.86, 43.18, 49.07, 50.66];


% 误差棒上下长度
err_total_low  = total_est - total_low;
err_total_high = total_high - total_est;
err_crit_low   = crit_est - crit_low;
err_crit_high  = crit_high - crit_est;

%% ====================== errorbar绘图（替换原来的plot） ======================
hold on
h1 = errorbar(x1, total_est, err_total_low, err_total_high,...
    '-o','Color',[0.1333, 0.4902, 0.3176],...
    'LineWidth',2,'MarkerSize',5,'MarkerFaceColor',[0.1333, 0.4902, 0.3176],...
    'CapSize',4);

h2 = errorbar(x1, crit_est, err_crit_low, err_crit_high,...
    '-o','Color',[0.8157, 0.0627, 0.2980],...
    'LineWidth',2,'MarkerSize',5,'MarkerFaceColor',[0.8157, 0.0627, 0.2980],...
    'CapSize',4);

% 原有水平虚线保留
plot([-3, 11],[20,20],'--','Color',[0.75 0.75 0.75],'LineWidth',1.5);
plot([-3, 11],[40,40],'--','Color',[0.75 0.75 0.75],'LineWidth',1.5);
plot([-3, 11],[60,60],'--','Color',[0.75 0.75 0.75],'LineWidth',1.5);

uistack(h1,'top');
uistack(h2,'top');

legend([h1,h2],{'total occupancy','critical occupancy'}, ...
    'FontSize',fontsize,'FontName','Times New Roman','Box','off'); 

xlabel('Scenario');

ylabel({'Occupancy reduction';'rates relative to S0'},'Units','normalized',...
    'Position',[label_offset_B,0.5,0],'FontSize',fontsize,'FontName','Times New Roman');

% 调整y范围，最大值到55足够容纳所有CrI上限
ylim([0, 80]);
xlim([0.8,9.2]);
yticks([0 20, 40, 60, 80]);
yticklabels({'0%','20%','40%','60%','80%'});

set(gca,'FontName','Times New Roman','FontSize',fontsize)
text(abcd_offset_B,1,{'B'},'Units','normalized','FontWeight','bold',...
    'HorizontalAlignment','center','VerticalAlignment','top',...
    'FontSize',fontsize,'FontName','Times New Roman');

xticks(1:9);
set(gca,'Box','on');
grid off;
hold off




ax3 = axes('Position',pos3);

label_offset_C = -0.15; % Y轴标签偏移（相对于坐标轴）
abcd_offset_C = -0.28; % ABCD在Y轴标签左侧的偏移

%% ===================== 新数据 =====================
% total occupancy per 10^4 doses (%)
total_est  = [0.504, 0.384, 0.332, 0.359, 0.326, 0.231, 0.249, 0.242, 0.221];
total_low  = [0.389, 0.314, 0.269, 0.292, 0.266, 0.198, 0.214, 0.207, 0.191];
total_high = [0.631, 0.458, 0.392, 0.425, 0.384, 0.266, 0.289, 0.278, 0.254];


% critical occupancy per 10^4 doses (%)
crit_est   = [0.716, 0.599, 0.537, 0.567, 0.523, 0.353, 0.375, 0.371, 0.334];
crit_low   = [0.552, 0.499, 0.446, 0.472, 0.437, 0.304, 0.325, 0.321, 0.290];
crit_high  = [0.892, 0.709, 0.633, 0.663, 0.615, 0.407, 0.428, 0.426, 0.381];


% 误差棒上下长度
err_t_low  = total_est - total_low;
err_t_high = total_high - total_est;
err_c_low  = crit_est - crit_low;
err_c_high = crit_high - crit_est;

%% ===================== errorbar绘图（替换原plot） =====================
hold on
h1 = errorbar(x1, total_est, err_t_low, err_t_high,...
    '-o','Color',[0.1333, 0.4902, 0.3176],...
    'LineWidth',2,'MarkerSize',5,'MarkerFaceColor',[0.1333, 0.4902, 0.3176],...
    'CapSize',4);

h2 = errorbar(x1, crit_est, err_c_low, err_c_high,...
    '-o','Color',[0.8157, 0.0627, 0.2980],...
    'LineWidth',2,'MarkerSize',5,'MarkerFaceColor',[0.8157, 0.0627, 0.2980],...
    'CapSize',4);

% 水平参考虚线（对应0.2% / 0.4% / 0.6%）
plot([-3, 11],[0.2,0.2],'--','Color',[0.75 0.75 0.75],'LineWidth',1.5);
plot([-3, 11],[0.4,0.4],'--','Color',[0.75 0.75 0.75],'LineWidth',1.5);
plot([-3, 11],[0.6,0.6],'--','Color',[0.75 0.75 0.75],'LineWidth',1.5);
plot([-3, 11],[0.8,0.8],'--','Color',[0.75 0.75 0.75],'LineWidth',1.5);

uistack(h1,'top');
uistack(h2,'top');

legend([h1,h2],{'total occupancy','critical occupancy'},...
    'FontSize',fontsize,'FontName','Times New Roman','Box','off'); 

xlabel('Scenario');

ylabel({'Occupancy reduction';'rates per 10^4 doses (%)'},'Units','normalized',...
    'Position',[label_offset_C,0.5,0],'FontSize',fontsize,'FontName','Times New Roman');

% 坐标轴范围适配数据最大值（critical最高0.912）
ylim([0, 0.92]);
xlim([0.8,9.2]);
yticks([0, 0.2, 0.4, 0.6, 0.8, 1]);
yticklabels({'0%','0.2%','0.4%','0.6%','0.8%','1%'});

set(gca,'FontName','Times New Roman','FontSize',fontsize)
text(abcd_offset_C,1,{'C'},'Units','normalized','FontWeight','bold',...
    'HorizontalAlignment','center','VerticalAlignment','top',...
    'FontSize',fontsize,'FontName','Times New Roman');

xticks(1:9);   % 修正原代码xticks(0:8)，统一和图B保持一致1~8
set(gca,'Box','on');
grid off;
hold off



ax4 = axes('Position',pos4);

label_offset_D = -0.15; % Y轴标签偏移（相对于坐标轴）
abcd_offset_D = -0.27; % ABCD在Y轴标签左侧的偏移

% X：绝对降幅 A
A_est  = [10.57, 14.58, 18.25, 20.79, 23.57, 22.58, 25.09, 27.84, 29.44];
% Y：单位效率 E
E_est  = [0.504, 0.384, 0.332, 0.359, 0.326, 0.231, 0.249, 0.242, 0.221];

lab = {'S1','S2','S3','S4','S5','S6','S7','S8','S9'};

for i = 1:9
    plot(A_est(i),E_est(i),'ko','MarkerSize',16,'MarkerFaceColor',[0.1333, 0.4902, 0.3176],...
        'MarkerEdgeColor','w');
    text(A_est(i)+0.12,E_est(i)+0.004,lab{i},...
        'FontName','Times New Roman','FontSize',fontsize);
    hold on
end
% 
% 
grid on;
grid minor;
set(gca,'GridAlpha',0.25);
set(gca,'MinorGridAlpha',0.12);


x_ideal_raw = A_est(9);
y_ideal_raw = E_est(1);
% 理想最优均衡点
plot(A_est(9),E_est(1),'md','MarkerSize',20,'MarkerEdgeColor','w','MarkerFaceColor',[0.2275, 0.5608, 0.7176]);
text(x_ideal_raw+0.45, y_ideal_raw+0.008,'Ideal','Color',...,
    [0.2275, 0.5608, 0.7176],'FontName','Times New Roman','FontSize',fontsize);
hold on



xlabel({'Reduction rate in total';' hospitalization (effect)'},...,
    'FontName','Times New Roman','FontSize',fontsize);

ylabel({'Total reduction rate';'per 10^4 doses (efficiency)'},'Units','normalized',...
    'Position',[label_offset_D,0.5,0],'FontName','Times New Roman','FontSize',fontsize);

text(abcd_offset_D,1,{'D'},'Units','normalized','FontWeight','bold',...
    'HorizontalAlignment','center','VerticalAlignment','top',...
    'FontSize',fontsize,'FontName','Times New Roman');


set(gca,'FontName','Times New Roman','FontSize',fontsize);
xlim([7,35]);
xticks([10,20,30]);
xticklabels({'10%','20%','30%'});

ylim([0.15,0.55]);
yticks([0.2, 0.3, 0.4, 0.5]);
yticklabels({'0.2%', '0.3%', '0.4%','0.5%'});

hold off



ax5 = axes('Position',pos5);

label_offset_E = -0.15; % Y轴标签偏移（相对于坐标轴）
abcd_offset_E = -0.28; % ABCD在Y轴标签左侧的偏移

% ========== 更新后的原始数据 ==========
% X：总住院降幅 A
A_est  = [15.02, 22.73, 29.52, 32.87, 37.79, 34.51, 37.84, 42.69, 44.43];
% Y：每万剂效率 E
E_est  = [0.716, 0.599, 0.537, 0.567, 0.523, 0.353, 0.375, 0.371, 0.334];

lab = {'S1','S2','S3','S4','S5','S6','S7','S8','S9'};


for i = 1:9
    plot(A_est(i),E_est(i),'ko','MarkerSize',16,'MarkerFaceColor',[0.8157, 0.0627, 0.2980],...
        'MarkerEdgeColor','w');
    text(A_est(i)+0.015,E_est(i)+0.012,lab{i},...
        'FontName','Times New Roman','FontSize',fontsize);
    hold on
end


grid on;
grid minor;
set(gca,'GridAlpha',0.25);
set(gca,'MinorGridAlpha',0.12);

x_ideal_raw = A_est(9);
y_ideal_raw = E_est(1);
% 理想最优均衡点
plot(A_est(9),E_est(1),'md','MarkerSize',20,'MarkerEdgeColor','w','MarkerFaceColor',[0.2275, 0.5608, 0.7176]);
text(x_ideal_raw+0.8, y_ideal_raw+0.008,'Ideal','Color',...,
    [0.2275, 0.5608, 0.7176],'FontName','Times New Roman','FontSize',fontsize);
hold on



% % S1-S8权衡边界虚线
% plot([0,1],[1,0],'--k','LineWidth',2);
% hold on
% 


xlabel({'Reduction rate in critical';'hospitalization (effect)'},...
    'FontName','Times New Roman','FontSize',fontsize);

ylabel({'Critical Reduction rate';'per 10^4 doses (efficiency)'},'Units','normalized',...
    'Position',[label_offset_E,0.5,0],'FontName','Times New Roman','FontSize',fontsize);

text(abcd_offset_E,1,{'E'},'Units','normalized','FontWeight','bold',...
    'HorizontalAlignment','center','VerticalAlignment','top',...
    'FontSize',fontsize,'FontName','Times New Roman');

set(gca,'FontName','Times New Roman','FontSize',fontsize);
xlim([12,52]);
xticks([10,20,30,40,50]);
xticklabels({'10%','20%','30%','40%','50%'});

ylim([0.25,0.77]);
yticks([0.3, 0.4, 0.5, 0.6, 0.7, 0.8]);
yticklabels({'0.3%', '0.4%','0.5%','0.6%','0.7%','0.8%'});


hold off


savefig(fig, 'present_Figure5_vaccine_strategy_0826.fig');
exportgraphics(fig, 'present_Figure5_vaccine_strategy_0826.png', ...
    'Resolution', 800, 'BackgroundColor', 'white');
fprintf('✅ present_Figure5_vaccine_strategy_0826已保存\n');





%% ===================== 1. 子图D：总住院 =====================
% 原始全部情景

A_D = [10.57, 14.58, 18.25, 20.79, 23.57, 22.58, 25.09, 27.84, 29.44];
E_D = [0.504, 0.384, 0.332, 0.359, 0.326, 0.231, 0.249, 0.242, 0.221];

lab = {'S1','S2','S3','S4','S5','S6','S7','S8','S9'};

% Step1：筛选帕累托非支配解
[idx_nd_D, ndA_D, ndE_D, ndlab_D] = pareto_filter(A_D,E_D,lab);
fprintf('========== D子图 帕累托非支配解：%s ==========\n',strjoin(ndlab_D,', '));

% Step2：归一化，min/max 仅使用【非支配解集】
XminD = min(ndA_D); XmaxD = max(ndA_D);
YminD = min(ndE_D); YmaxD = max(ndE_D);
Xnorm_D = (ndA_D - XminD)./(XmaxD - XminD);
Ynorm_D = (ndE_D - YminD)./(YmaxD - YminD);

% 虚拟理想点（取自非支配集合的最大X、最大Y），归一化后=(1,1)
% Step3：等权重欧氏距离
Dist_D_nd = sqrt( (1 - Xnorm_D).^2 + (1 - Ynorm_D).^2 );

% Step4：按距离升序排序
[DistD_sorted, idxSortD] = sort(Dist_D_nd);
labD_sorted = ndlab_D(idxSortD);
ndA_D_sorted = ndA_D(idxSortD);
ndE_D_sorted = ndE_D(idxSortD);
XnormD_sorted = Xnorm_D(idxSortD);
YnormD_sorted = Ynorm_D(idxSortD);

fprintf('\n----- D子图 非支配解距离排序 -----\n');
for i=1:length(labD_sorted)
    fprintf('rank%d: %s, X=%.2f, Y=%.4f, normDist=%.4f\n',...
        i,labD_sorted{i},ndA_D_sorted(i),ndE_D_sorted(i),DistD_sorted(i));
end

%% ===================== 2. 子图E：危重住院 =====================

A_E = [15.02, 22.73, 29.52, 32.87, 37.79, 34.51, 37.84, 42.69, 44.43];
E_E = [0.716, 0.599, 0.537, 0.567, 0.523, 0.353, 0.375, 0.371, 0.334];

% Step1：筛选帕累托非支配解
[idx_nd_E, ndA_E, ndE_E, ndlab_E] = pareto_filter(A_E,E_E,lab);
fprintf('\n========== E子图 帕累托非支配解：%s ==========\n',strjoin(ndlab_E,', '));

% Step2：归一化，min/max仅使用非支配解集
XminE = min(ndA_E); XmaxE = max(ndA_E);
YminE = min(ndE_E); YmaxE = max(ndE_E);
Xnorm_E = (ndA_E - XminE)./(XmaxE - XminE);
Ynorm_E = (ndE_E - YminE)./(YmaxE - YminE);

% Step3：等权重欧氏距离
Dist_E_nd = sqrt( (1 - Xnorm_E).^2 + (1 - Ynorm_E).^2 );

% Step4：排序
[DistE_sorted, idxSortE] = sort(Dist_E_nd);
labE_sorted = ndlab_E(idxSortE);
ndA_E_sorted = ndA_E(idxSortE);
ndE_E_sorted = ndE_E(idxSortE);
XnormE_sorted = Xnorm_E(idxSortE);
YnormE_sorted = Ynorm_E(idxSortE);

fprintf('\n----- E子图 非支配解距离排序 -----\n');
for i=1:length(labE_sorted)
    fprintf('rank%d: %s, X=%.2f, Y=%.4f, normDist=%.4f\n',...
        i,labE_sorted{i},ndA_E_sorted(i),ndE_E_sorted(i),DistE_sorted(i));
end

%% ===================== 3. 生成表格（仅非支配解） =====================
T_D_nd = table(...
    labD_sorted',...
    ndA_D_sorted',...
    ndE_D_sorted',...
    XnormD_sorted',...
    YnormD_sorted',...
    DistD_sorted',...
    'VariableNames',{'方案','总住院降幅(%)','每万剂效率(%)','归一化X','归一化Y','等权重归一化距离'});

T_E_nd = table(...
    labE_sorted',...
    ndA_E_sorted',...
    ndE_E_sorted',...
    XnormE_sorted',...
    YnormE_sorted',...
    DistE_sorted',...
    'VariableNames',{'方案','危重住院降幅(%)','每万剂效率(%)','归一化X','归一化Y','等权重归一化距离'});

fprintf('\n========== D子图｜仅帕累托非支配解（按距离升序） ==========\n');
disp(T_D_nd);
fprintf('\n========== E子图｜仅帕累托非支配解（按距离升序） ==========\n');
disp(T_E_nd);

% writetable(T_D_nd,'D_非支配解距离表.xlsx');
% writetable(T_E_nd,'E_非支配解距离表.xlsx');




% 
% % （可选）导出为Excel文件
% % writetable(T_D_sorted,'子图D_归一化距离结果.xlsx');
% % writetable(T_E_sorted,'子图E_归一化距离结果.xlsx');


%% 函数：最大化双目标，筛选Pareto非支配解
function [idx_nd, nd_X, nd_Y, nd_lab] = pareto_filter(X,Y,lab_list)
n = length(X);
is_dominated = false(n,1);
for i = 1:n
    for j = 1:n
        if i==j, continue; end
        % j支配i：Xj>=Xi, Yj>=Yi，至少一个严格大于
        if (X(j)>=X(i)) && (Y(j)>=Y(i)) && ((X(j)>X(i))||(Y(j)>Y(i)))
            is_dominated(i) = true;
            break;
        end
    end
end
idx_nd  = find(~is_dominated);
nd_X    = X(idx_nd);
nd_Y    = Y(idx_nd);
nd_lab  = lab_list(idx_nd);
end


