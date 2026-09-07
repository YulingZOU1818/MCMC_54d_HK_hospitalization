clear all

load('D:\hospitalization_MCMC_project_20260829\vaccine_strategy_95CI_260831\S9_data\sample_selected.mat') 
n_draw = 500;
x=1:1:200;

% 
% load('D:\hospitalization_MCMC_project_20260829\result\20260829_002\PosteriorSamples_全样本_20260829_002_184048.mat');
% 
% n_draw = 500;
% x=1:1:200;
% n_time = x;
% idx = randperm(size(PosteriorSamples,1),n_draw);
% sample_selected = PosteriorSamples(idx,:);




%% ===============1. 两针疫苗衰减 ==============
fontsize = 27;
label_offset = -0.22;    
abcd_offset  = -0.265;
abcd_offset1 = -0.34;
linesize = 4;
fig1 = figure('Position', [100, 50, 2000, 3000], 'Units', 'pixels'); 
set(fig1, 'DefaultAxesLooseInset', [0.1, 0.2, 0.05, 0.05]);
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


ax1 = axes('Position', pos1); 
axes(ax1)

waning_hos_2nd_mo_y_all =zeros(n_draw , length(x));

for i = 1:n_draw
omega_2nd_mo_y = sample_selected {i,37};
waning_hos_2nd_mo_y = exp(log(omega_2nd_mo_y)*((x-1)/89).^0.8);
waning_hos_2nd_mo_y_all(i,:) = waning_hos_2nd_mo_y';
end

waning_hos_2nd_mo_y_mean   = mean(waning_hos_2nd_mo_y_all,1);
waning_hos_2nd_mo_y_upper  = prctile (waning_hos_2nd_mo_y_all,97.5, 1);
waning_hos_2nd_mo_y_lower  = prctile (waning_hos_2nd_mo_y_all,2.5, 1);


plot(x,waning_hos_2nd_mo_y_mean,'LineWidth',linesize,'Color',[1 0.7882 0.0471]);
hold on;

patch([x,flip(x)],[waning_hos_2nd_mo_y_lower,flip(waning_hos_2nd_mo_y_upper)],...
    [1 0.7882 0.0471],'EdgeColor','None','FaceAlpha',0.1);
hold on;
yline(0.8,'--','Color',[0.75 0.75 0.75],'LineWidth',1.5);
yline(0.6,'--','Color',[0.75 0.75 0.75],'LineWidth',1.5);
yline(0.4,'--','Color',[0.75 0.75 0.75],'LineWidth',1.5);
yline(0.2,'--','Color',[0.75 0.75 0.75],'LineWidth',1.5);


% xlabel('Days since the last injection');
ylabel({'2-dose waning for';'non-critical hospitalization'},'Units','normalized','Position',...,
    [label_offset,0.5,0],'FontName','Times New Roman','FontSize',fontsize)
set(gca,'FontSize',fontsize,'FontName','Times New Roman');
ylim([0,1]);
yticks([0.2, 0.4, 0.6, 0.8, 1]);
yticklabels({'20%','40%','60%','80%','100%'});

xlim([1,200]);
xticks([1, 50, 100, 150, 200]);
xticklabels({'1','50','100','150','200'});

set(gca,'FontName','Times New Roman');
legend('aged 0-49 years','Location','southwest','Box', 'off',...,
    'FontName','Times New Roman','FontSize',fontsize);
uistack(legend, 'bottom');
text(abcd_offset1,1,{'A'},'Units','normalized','FontSize',fontsize,'FontWeight','bold',...,
    'HorizontalAlignment','center','VerticalAlignment','top','FontName','Times New Roman');
 box on 



ax2 = axes('Position', pos2); 
axes(ax2)

waning_hos_2nd_mo_m_all =zeros(n_draw , length(x));

for i = 1:n_draw
omega_2nd_mo_m = sample_selected {i,38};
waning_hos_2nd_mo_m = exp(log(omega_2nd_mo_m)*((x-1)/89).^0.8);
waning_hos_2nd_mo_m_all(i,:) = waning_hos_2nd_mo_m';
end

waning_hos_2nd_mo_m_mean   = mean(waning_hos_2nd_mo_m_all,1);
waning_hos_2nd_mo_m_upper  = prctile(waning_hos_2nd_mo_m_all,97.5, 1);
waning_hos_2nd_mo_m_lower  = prctile (waning_hos_2nd_mo_m_all,2.5, 1);

plot(x,waning_hos_2nd_mo_m_mean,'LineWidth',linesize,'Color',[0.3804 0.6039 0.9647]);
hold on;

patch([x,flip(x)],[waning_hos_2nd_mo_m_lower,flip(waning_hos_2nd_mo_m_upper)],...
    [0.3804 0.6039 0.9647],'EdgeColor','None','FaceAlpha',0.1);
hold on;

yline(0.8,'--','Color',[0.75 0.75 0.75],'LineWidth',1.5);
yline(0.6,'--','Color',[0.75 0.75 0.75],'LineWidth',1.5);
yline(0.4,'--','Color',[0.75 0.75 0.75],'LineWidth',1.5);
yline(0.2,'--','Color',[0.75 0.75 0.75],'LineWidth',1.5);


  % xlabel('Days');
% ylabel('Waning pattern','Units','normalized','Position',[label_offset,0.5,0])
set(gca,'FontSize',fontsize);
ylim([0,1]);
yticks([0.2, 0.4, 0.6, 0.8, 1]);
yticklabels({'20%','40%','60%','80%','100%'});
xlim([1,200]);
xticks([1, 50, 100, 150, 200]);
xticklabels({'1','50','100','150','200'});

set(gca,'FontName','Times New Roman','FontSize',fontsize);
legend('aged 50-79 years','Location','southwest','Box', 'off',...,
    'FontName','Times New Roman','FontSize',fontsize);
uistack(legend, 'bottom');
text(abcd_offset,1,{'B'},'Units','normalized','FontSize',fontsize,'FontWeight','bold',...,
    'HorizontalAlignment','center','VerticalAlignment','top','FontName','Times New Roman');
box on 




ax3 = axes('Position', pos3); 
axes(ax3)

waning_hos_2nd_mo_e_all =zeros(n_draw , length(x));

for i = 1:n_draw
omega_2nd_mo_e = sample_selected {i,39};
waning_hos_2nd_mo_e = exp(log(omega_2nd_mo_e)*((x-1)/89).^0.8);
waning_hos_2nd_mo_e_all(i,:) = waning_hos_2nd_mo_e';
end

waning_hos_2nd_mo_e_mean = mean(waning_hos_2nd_mo_e_all,1);
waning_hos_2nd_mo_e_upper  = prctile (waning_hos_2nd_mo_e_all,97.5,1);
waning_hos_2nd_mo_e_lower  = prctile (waning_hos_2nd_mo_e_all,2.5,1);


plot(x,waning_hos_2nd_mo_e_mean,'LineWidth',linesize,'Color',[0.9255 0.1686 0.1412]);
hold on;

patch([x,flip(x)],[waning_hos_2nd_mo_e_lower,flip(waning_hos_2nd_mo_e_upper)],...
    [0.9255 0.1686 0.1412],'EdgeColor','None','FaceAlpha',0.1);
hold on;

yline(0.8,'--','Color',[0.75 0.75 0.75],'LineWidth',1.5);
yline(0.6,'--','Color',[0.75 0.75 0.75],'LineWidth',1.5);
yline(0.4,'--','Color',[0.75 0.75 0.75],'LineWidth',1.5);
yline(0.2,'--','Color',[0.75 0.75 0.75],'LineWidth',1.5);

% xlabel('Days');
% ylabel('Waning pattern','Units','normalized','Position',[label_offset,0.5,0])
set(gca,'FontSize',fontsize,'FontName','Times New Roman');
ylim([0,1]);
yticks([0.2, 0.4, 0.6, 0.8, 1]);
yticklabels({'20%','40%','60%','80%','100%'});

xlim([1,200]);
xticks([1, 50, 100, 150, 200]);
xticklabels({'1','50','100','150','200'});


set(gca,'FontName','Times New Roman');
legend(' aged \geq 80 years','Interpreter','tex',...,
    'Location','southwest','Box', 'off','FontName','Times New Roman','FontSize',fontsize);
uistack(legend, 'bottom');
text(abcd_offset,1,{'C'},'Units','normalized','FontSize',fontsize,'FontWeight','bold',...,
    'HorizontalAlignment','center','VerticalAlignment','top','FontName','Times New Roman');
box on 



ax4 = axes('Position', pos4); 
axes(ax4)

waning_hos_2nd_cr_y_all =zeros(n_draw , length(x));

for i = 1:n_draw
omega_2nd_cr_y = sample_selected {i,40};
waning_hos_2nd_cr_y = exp(log(omega_2nd_cr_y)*((x-1)/89).^0.8);
waning_hos_2nd_cr_y_all(i,:) = waning_hos_2nd_cr_y';
end

waning_hos_2nd_cr_y_mean   = mean(waning_hos_2nd_cr_y_all,1);
waning_hos_2nd_cr_y_upper  = prctile(waning_hos_2nd_cr_y_all,97.5,1);
waning_hos_2nd_cr_y_lower  = prctile(waning_hos_2nd_cr_y_all,2.5,1);


plot(x,waning_hos_2nd_cr_y_mean,'LineWidth',linesize,'Color',[1 0.7882 0.0471]);
hold on;

patch([x,flip(x)],[waning_hos_2nd_cr_y_lower,flip(waning_hos_2nd_cr_y_upper)],...
    [1 0.7882 0.0471],'EdgeColor','None','FaceAlpha',0.1);
hold on;


yline(0.8,'--','Color',[0.75 0.75 0.75],'LineWidth',1.5);
yline(0.6,'--','Color',[0.75 0.75 0.75],'LineWidth',1.5);
yline(0.4,'--','Color',[0.75 0.75 0.75],'LineWidth',1.5);
yline(0.2,'--','Color',[0.75 0.75 0.75],'LineWidth',1.5);

% xlabel('Days');
ylabel({'2-dose waning for';'critical hospitalization'},'Units','normalized',...,
    'Position',[label_offset,0.5,0],'FontName','Times New Roman','FontSize',fontsize)
set(gca,'FontSize',fontsize,'FontName','Times New Roman');
ylim([0,1]);
yticks([0.2, 0.4, 0.6, 0.8, 1]);
yticklabels({'20%','40%','60%','80%','100%'});

xlim([1,200]);
xticks([1, 50, 100, 150, 200]);
xticklabels({'1','50','100','150','200'});

% legend('young (0-49 years)','Location','southwest','Box', 'off','FontName','Times New Roman','FontSize',fontsize);

set(gca,'FontName','Times New Roman');
% uistack(legend, 'bottom');
text(abcd_offset1,1,{'D'},'Units','normalized','FontSize',fontsize,'FontWeight','bold',...,
    'HorizontalAlignment','center','VerticalAlignment','top','FontName','Times New Roman');
box on 



ax5 = axes('Position', pos5); 
axes(ax5)

waning_hos_2nd_cr_m_all =zeros(n_draw , length(x));

for i = 1:n_draw
omega_2nd_cr_m = sample_selected {i,41};
waning_hos_2nd_cr_m = exp(log(omega_2nd_cr_m)*((x-1)/89).^0.8);
waning_hos_2nd_cr_m_all(i,:) = waning_hos_2nd_cr_m';
end

waning_hos_2nd_cr_m_mean = mean(waning_hos_2nd_cr_m_all,1);
waning_hos_2nd_cr_m_upper  = prctile (waning_hos_2nd_cr_m_all,97.5,1);
waning_hos_2nd_cr_m_lower  = prctile (waning_hos_2nd_cr_m_all,2.5,1);


plot(x,waning_hos_2nd_cr_m_mean,'LineWidth',linesize,'Color',[0.3804 0.6039 0.9647]);
hold on;

patch([x,flip(x)],[waning_hos_2nd_cr_m_lower,flip(waning_hos_2nd_cr_m_upper)],...
    [0.3804 0.6039 0.9647],'EdgeColor','None','FaceAlpha',0.1);
hold on;


yline(0.8,'--','Color',[0.75 0.75 0.75],'LineWidth',1.5);
yline(0.6,'--','Color',[0.75 0.75 0.75],'LineWidth',1.5);
yline(0.4,'--','Color',[0.75 0.75 0.75],'LineWidth',1.5);
yline(0.2,'--','Color',[0.75 0.75 0.75],'LineWidth',1.5);

% xlabel('Days');
% ylabel('Waning pattern','Units','normalized','Position',[label_offset,0.5,0])
set(gca,'FontSize',fontsize,'FontName','Times New Roman');
ylim([0,1]);
yticks([0.2, 0.4, 0.6, 0.8, 1]);
yticklabels({'20%','40%','60%','80%','100%'});

xlim([1,200]);
xticks([1, 50, 100, 150, 200]);
xticklabels({'1','50','100','150','200'});

% legend('middle-aged (50-79 years)','Location','southwest','Box', 'off',...,
%     'FontName','Times New Roman','FontSize',fontsize);
% uistack(legend, 'bottom');
text(abcd_offset,1,{'E'},'Units','normalized','FontSize',fontsize,'FontWeight','bold',...,
    'HorizontalAlignment','center','VerticalAlignment','top','FontName','Times New Roman');
box on 



ax6 = axes('Position', pos6); 
axes(ax6)

waning_hos_2nd_cr_e_all =zeros(n_draw , length(x));

for i = 1:n_draw
omega_2nd_cr_e = sample_selected {i,42};
waning_hos_2nd_cr_e = exp(log(omega_2nd_cr_e)*((x-1)/89).^0.8);
waning_hos_2nd_cr_e_all(i,:) = waning_hos_2nd_cr_e';
end

waning_hos_2nd_cr_e_mean = mean(waning_hos_2nd_cr_e_all,1);
waning_hos_2nd_cr_e_upper  = prctile (waning_hos_2nd_cr_e_all,97.5,1);
waning_hos_2nd_cr_e_lower  = prctile (waning_hos_2nd_cr_e_all,2.5,1);

plot(x,waning_hos_2nd_cr_e_mean,'LineWidth',linesize,'Color',[0.9255 0.1686 0.1412]);
hold on;

patch([x,flip(x)],[waning_hos_2nd_cr_e_lower,flip(waning_hos_2nd_cr_e_upper)],...
    [0.9255 0.1686 0.1412],'EdgeColor','None','FaceAlpha',0.1);
hold on;

yline(0.8,'--','Color',[0.75 0.75 0.75],'LineWidth',1.5);
yline(0.6,'--','Color',[0.75 0.75 0.75],'LineWidth',1.5);
yline(0.4,'--','Color',[0.75 0.75 0.75],'LineWidth',1.5);


% xlabel('Days');
% ylabel('Waning pattern','Units','normalized','Position',[label_offset,0.5,0])
set(gca,'FontSize',fontsize,'FontName','Times New Roman');
ylim([0,1]);
yticks([0.2, 0.4, 0.6, 0.8, 1]);
yticklabels({'20%','40%','60%','80%','100%'});

xlim([1,200]);
xticks([1, 50, 100, 150, 200]);
xticklabels({'1','50','100','150','200'});

% legend('elderly (\geq 80 years)','Interpreter','tex',...,
%     'Location','southwest','Box', 'off','FontName','Times New Roman','FontSize',fontsize);
% uistack(legend, 'bottom');
text(abcd_offset,1,{'F'},'Units','normalized','FontSize',fontsize,'FontWeight','bold',...,
    'HorizontalAlignment','center','VerticalAlignment','top');
box on 


%% ===============2. 三针疫苗衰减 ======

ax7 = axes('Position', pos7); 
axes(ax7)

waning_hos_3rd_mo_y_all =zeros(n_draw , length(x));

for i = 1:n_draw
omega_3rd_mo_y = sample_selected {i,43};
waning_hos_3rd_mo_y = exp(log(omega_3rd_mo_y)*((x-1)/89).^0.8);
waning_hos_3rd_mo_y_all(i,:) = waning_hos_3rd_mo_y';
end

waning_hos_3rd_mo_y_mean = mean(waning_hos_3rd_mo_y_all,1);
waning_hos_3rd_mo_y_upper  = prctile (waning_hos_3rd_mo_y_all,97.5,1);
waning_hos_3rd_mo_y_lower  = prctile (waning_hos_3rd_mo_y_all,2.5,1);

plot(x,waning_hos_3rd_mo_y_mean,'LineWidth',linesize,'Color',[1 0.7882 0.0471]);
hold on;

patch([x,flip(x)],[waning_hos_3rd_mo_y_lower,flip(waning_hos_3rd_mo_y_upper)],...
    [1 0.7882 0.0471],'EdgeColor','None','FaceAlpha',0.1);
hold on;

yline(0.8,'--','Color',[0.75 0.75 0.75],'LineWidth',1.5);
yline(0.6,'--','Color',[0.75 0.75 0.75],'LineWidth',1.5);
yline(0.4,'--','Color',[0.75 0.75 0.75],'LineWidth',1.5);
yline(0.2,'--','Color',[0.75 0.75 0.75],'LineWidth',1.5);


% xlabel('Days');
ylabel({'3-dose waning for';'non-critical hospitalization'},'Units','normalized',...,
    'Position',[label_offset,0.5,0],'FontName','Times New Roman','FontSize',fontsize)
set(gca,'FontSize',fontsize,'FontName','Times New Roman');
ylim([0,1]);
yticks([0.2, 0.4, 0.6, 0.8, 1]);
yticklabels({'20%','40%','60%','80%','100%'});

xlim([1,200]);
xticks([1, 50, 100, 150, 200]);
xticklabels({'1','50','100','150','200'});


% legend('young (0-49 years)','Location','southwest','Box', 'off',...,
%     'FontName','Times New Roman','FontSize',fontsize);
% uistack(legend, 'bottom');
text(abcd_offset1,1,{'G'},'Units','normalized','FontSize',fontsize,'FontWeight','bold',...,
    'HorizontalAlignment','center','VerticalAlignment','top');
box on 



ax8 = axes('Position', pos8); 
axes(ax8)

waning_hos_3rd_mo_m_all =zeros(n_draw , length(x));

for i = 1:n_draw
omega_3rd_mo_m = sample_selected {i,44};
waning_hos_3rd_mo_m = exp(log(omega_3rd_mo_m)*((x-1)/89).^0.8);
waning_hos_3rd_mo_m_all(i,:) = waning_hos_3rd_mo_m';
end

waning_hos_3rd_mo_m_mean = mean(waning_hos_3rd_mo_m_all,1);
waning_hos_3rd_mo_m_upper  = prctile (waning_hos_3rd_mo_m_all,97.5,1);
waning_hos_3rd_mo_m_lower  = prctile (waning_hos_3rd_mo_m_all,2.5,1);


plot(x,waning_hos_3rd_mo_m_mean,'LineWidth',linesize,'Color',[0.3804 0.6039 0.9647]);
hold on;

patch([x,flip(x)],[waning_hos_3rd_mo_m_lower,flip(waning_hos_3rd_mo_m_upper)],...
    [0.3804 0.6039 0.9647],'EdgeColor','None','FaceAlpha',0.1);
hold on;

yline(0.8,'--','Color',[0.75 0.75 0.75],'LineWidth',1.5);
yline(0.6,'--','Color',[0.75 0.75 0.75],'LineWidth',1.5);
yline(0.4,'--','Color',[0.75 0.75 0.75],'LineWidth',1.5);
yline(0.2,'--','Color',[0.75 0.75 0.75],'LineWidth',1.5);

% xlabel('Days');
% ylabel('Waning pattern','Units','normalized','Position',[label_offset,0.5,0])
set(gca,'FontSize',fontsize,'FontName','Times New Roman');

ylim([0,1]);
yticks([0.2, 0.4, 0.6, 0.8, 1]);
yticklabels({'20%','40%','60%','80%','100%'});

xlim([1,200]);
xticks([1, 50, 100, 150, 200]);
xticklabels({'1','50','100','150','200'});


% legend('middle-aged (50-79 years)','Location','southwest','Box', 'off',...,
%     'FontName','Times New Roman','FontSize',fontsize);
% uistack(legend, 'bottom');
text(abcd_offset,1,{'H'},'Units','normalized','FontSize',fontsize,'FontWeight','bold',...,
    'HorizontalAlignment','center','VerticalAlignment','top');
box on 




ax9 = axes('Position', pos9); 
axes(ax9)

waning_hos_3rd_mo_e_all =zeros(n_draw , length(x));

for i = 1:n_draw
omega_3rd_mo_e = sample_selected {i,45};
waning_hos_3rd_mo_e = exp(log(omega_3rd_mo_e)*((x-1)/89).^0.8);
waning_hos_3rd_mo_e_all(i,:) = waning_hos_3rd_mo_e';
end

waning_hos_3rd_mo_e_mean = mean(waning_hos_3rd_mo_e_all,1);
waning_hos_3rd_mo_e_upper  = prctile (waning_hos_3rd_mo_e_all,97.5,1);
waning_hos_3rd_mo_e_lower  = prctile (waning_hos_3rd_mo_e_all,2.5,1);


plot(x,waning_hos_3rd_mo_e_mean,'LineWidth',linesize,'Color',[0.9255 0.1686 0.1412]);
hold on;

patch([x,flip(x)],[waning_hos_3rd_mo_e_lower,flip(waning_hos_3rd_mo_e_upper)],...
    [0.9255 0.1686 0.1412],'EdgeColor','None','FaceAlpha',0.1);
hold on;


yline(0.8,'--','Color',[0.75 0.75 0.75],'LineWidth',1.5);
yline(0.6,'--','Color',[0.75 0.75 0.75],'LineWidth',1.5);
yline(0.4,'--','Color',[0.75 0.75 0.75],'LineWidth',1.5);
yline(0.2,'--','Color',[0.75 0.75 0.75],'LineWidth',1.5);


% xlabel('Days');
% ylabel('Waning pattern','Units','normalized','Position',[label_offset,0.5,0])
set(gca,'FontSize',fontsize,'FontName','Times New Roman');
ylim([0,1]);
yticks([0.2, 0.4, 0.6, 0.8, 1]);
yticklabels({'20%','40%','60%','80%','100%'});

xlim([1,200]);
xticks([1, 50, 100, 150, 200]);
xticklabels({'1','50','100','150','200'});

% legend('elderly (\geq 80 years)','Interpreter','tex',...,
%     'Location','southwest','Box', 'off','FontName','Times New Roman','FontSize',fontsize);
% uistack(legend, 'bottom');
text(abcd_offset,1,{'I'},'Units','normalized','FontSize',fontsize,'FontWeight','bold',...,
    'HorizontalAlignment','center','VerticalAlignment','top');
box on 



ax10 = axes('Position', pos10); 
axes(ax10)

waning_hos_3rd_cr_y_all =zeros(n_draw , length(x));

for i = 1:n_draw
omega_3rd_cr_y = sample_selected {i,46};
waning_hos_3rd_cr_y = exp(log(omega_3rd_cr_y)*((x-1)/89).^0.8);
waning_hos_3rd_cr_y_all(i,:) = waning_hos_3rd_cr_y';
end

waning_hos_3rd_cr_y_mean = mean(waning_hos_3rd_cr_y_all,1);
waning_hos_3rd_cr_y_upper  = prctile (waning_hos_3rd_cr_y_all,97.5,1);
waning_hos_3rd_cr_y_lower  = prctile (waning_hos_3rd_cr_y_all,2.5,1);

plot(x,waning_hos_3rd_cr_y_mean,'LineWidth',linesize,'Color',[1 0.7882 0.0471]);
hold on;

patch([x,flip(x)],[waning_hos_3rd_cr_y_lower,flip(waning_hos_3rd_cr_y_upper)],...
    [1 0.7882 0.0471],'EdgeColor','None','FaceAlpha',0.1);
hold on;

yline(0.8,'--','Color',[0.75 0.75 0.75],'LineWidth',1.5);
yline(0.6,'--','Color',[0.75 0.75 0.75],'LineWidth',1.5);
yline(0.4,'--','Color',[0.75 0.75 0.75],'LineWidth',1.5);
yline(0.2,'--','Color',[0.75 0.75 0.75],'LineWidth',1.5);


xlabel('Days since the last injection');
ylabel({'3-dose waning for';'non-critical hospitalization'},'Units','normalized',...,
    'Position',[label_offset,0.5,0])
set(gca,'FontSize',fontsize,'FontName','Times New Roman');
ylim([0,1]);
yticks([0.2, 0.4, 0.6, 0.8, 1]);
yticklabels({'20%','40%','60%','80%','100%'});

xlim([1,200]);
xticks([1, 50, 100, 150, 200]);
xticklabels({'1','50','100','150','200'});



% legend('young (0-49 years)','Location','southwest','Box', 'off',...,
%     'FontName','Times New Roman','FontSize',fontsize);
% uistack(legend, 'bottom');
text(abcd_offset1,1,{'J'},'Units','normalized','FontSize',fontsize,'FontWeight','bold',...,
    'HorizontalAlignment','center','VerticalAlignment','top');
box on 



ax11 = axes('Position', pos11); 
axes(ax11)

waning_hos_3rd_cr_m_all =zeros(n_draw , length(x));

for i = 1:n_draw
omega_3rd_cr_m = sample_selected {i,47};
waning_hos_3rd_cr_m = exp(log(omega_3rd_cr_m)*((x-1)/89).^0.8);
waning_hos_3rd_cr_m_all(i,:) = waning_hos_3rd_cr_m';
end

waning_hos_3rd_cr_m_mean = mean(waning_hos_3rd_cr_m_all,1);
waning_hos_3rd_cr_m_upper  = prctile (waning_hos_3rd_cr_m_all,97.5,1);
waning_hos_3rd_cr_m_lower  = prctile (waning_hos_3rd_cr_m_all,2.5,1);

plot(x,waning_hos_3rd_cr_m_mean,'LineWidth',linesize,'Color',[0.3804 0.6039 0.9647]);
hold on;
patch([x,flip(x)],[waning_hos_3rd_cr_m_lower,flip(waning_hos_3rd_cr_m_upper)],...
    [0.3804 0.6039 0.9647],'EdgeColor','None','FaceAlpha',0.1);
hold on;



yline(0.8,'--','Color',[0.75 0.75 0.75],'LineWidth',1.5);
yline(0.6,'--','Color',[0.75 0.75 0.75],'LineWidth',1.5);
yline(0.4,'--','Color',[0.75 0.75 0.75],'LineWidth',1.5);
yline(0.2,'--','Color',[0.75 0.75 0.75],'LineWidth',1.5);


xlabel('Days since the last injection');
% ylabel('Waning pattern','Units','normalized','Position',[label_offset,0.5,0])
set(gca,'FontSize',fontsize,'FontName','Times New Roman');
ylim([0,1]);
yticks([0.2, 0.4, 0.6, 0.8, 1]);
yticklabels({'20%','40%','60%','80%','100%'});

xlim([1,200]);
xticks([1, 50, 100, 150, 200]);
xticklabels({'1','50','100','150','200'});


% legend('middle-aged (50-79 years)','Location','southwest','Box', 'off',...,
%     'FontName','Times New Roman','FontSize',fontsize);
% uistack(legend, 'bottom');
text(abcd_offset,1,{'K'},'Units','normalized','FontSize',fontsize,'FontWeight','bold',...,
    'HorizontalAlignment','center','VerticalAlignment','top');
box on 





ax12 = axes('Position', pos12); 
axes(ax12)

waning_hos_3rd_cr_e_all =zeros(n_draw , length(x));

for i = 1:n_draw
omega_3rd_cr_e = sample_selected {i,48};
waning_hos_3rd_cr_e = exp(log(omega_3rd_cr_e)*((x-1)/89).^0.8);
waning_hos_3rd_cr_e_all(i,:) = waning_hos_3rd_cr_e';
end

waning_hos_3rd_cr_e_mean = mean(waning_hos_3rd_cr_e_all,1);
waning_hos_3rd_cr_e_upper  = prctile (waning_hos_3rd_cr_e_all,97.5,1);
waning_hos_3rd_cr_e_lower  = prctile (waning_hos_3rd_cr_e_all,2.5,1);


plot(x,waning_hos_3rd_cr_e_mean,'LineWidth',linesize,'Color',[0.9255 0.1686 0.1412]);
hold on;

patch([x,flip(x)],[waning_hos_3rd_cr_e_lower,flip(waning_hos_3rd_cr_e_upper)],...
    [0.9255 0.1686 0.1412],'EdgeColor','None','FaceAlpha',0.1);
hold on;




yline(0.8,'--','Color',[0.75 0.75 0.75],'LineWidth',1.5);
yline(0.6,'--','Color',[0.75 0.75 0.75],'LineWidth',1.5);
yline(0.4,'--','Color',[0.75 0.75 0.75],'LineWidth',1.5);
yline(0.2,'--','Color',[0.75 0.75 0.75],'LineWidth',1.5);

xlabel('Days since the last injection');
% ylabel('Waning pattern','Units','normalized','Position',[label_offset,0.5,0])
set(gca,'FontSize',fontsize,'FontName','Times New Roman');
ylim([0,1]);
yticks([0.2, 0.4, 0.6, 0.8, 1]);
yticklabels({'20%','40%','60%','80%','100%'});

xlim([1,200]);
xticks([1, 50, 100, 150, 200]);
xticklabels({'1','50','100','150','200'});



% legend('elderly (\geq 80 years)','Interpreter','tex',...,
%     'Location','southwest','Box', 'off','FontName','Times New Roman','FontSize',fontsize);
% uistack(legend, 'bottom');
text(abcd_offset,1,{'L'},'Units','normalized','FontSize',fontsize,'FontWeight','bold',...,
    'HorizontalAlignment','center','VerticalAlignment','top');
box on 

savefig(fig1, 'Journal_Waning_rate_260728.fig');
exportgraphics(fig1, 'Journal_Waning_rate_260728.png', ...
    'Resolution', 800, 'BackgroundColor', 'white');
fprintf('✅ Figure 4 已保存\n');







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

xlim([1,200]);
xticks([1, 50, 100, 150, 200]);
xticklabels({'1','50','100','150','200'});

legend('aged 0-49 years','Box', 'off',...,
    'FontName','Times New Roman','FontSize',fontsize2);
uistack(legend, 'bottom');
text(abcd_offset1,1,{'A'},'Units','normalized','FontSize',fontsize2,'FontWeight','bold',...,
    'HorizontalAlignment','center','VerticalAlignment','top','FontName','Times New Roman');
box on 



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

xlim([1,200]);
xticks([1, 50, 100, 150, 200]);
xticklabels({'1','50','100','150','200'});


legend('aged 50-79 years','Box', 'off',...,
    'FontName','Times New Roman','FontSize',fontsize2);
% uistack(legend, 'bottom');
text(abcd_offset,1,{'B'},'Units','normalized','FontSize',fontsize2,'FontWeight','bold',...,
    'HorizontalAlignment','center','VerticalAlignment','top','FontName','Times New Roman');
box on 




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

xlim([1,200]);
xticks([1, 50, 100, 150, 200]);
xticklabels({'1','50','100','150','200'});


legend('aged \geq 80 years','Interpreter','tex',...,
    'Box', 'off','FontName','Times New Roman','FontSize',fontsize2);
% uistack(legend, 'bottom');
text(abcd_offset,1,{'C'},'Units','normalized','FontSize',fontsize2,'FontWeight','bold',...,
    'HorizontalAlignment','center','VerticalAlignment','top','FontName','Times New Roman');
box on 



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

xlim([1,200]);
xticks([1, 50, 100, 150, 200]);
xticklabels({'1','50','100','150','200'});


% legend('young (0-49 years)','Location','southwest','Box', 'off',...,
%     'FontName','Times New Roman','FontSize',fontsize2);
% uistack(legend, 'bottom');
text(abcd_offset1,1,{'D'},'Units','normalized','FontSize',fontsize2,'FontWeight','bold',...,
    'HorizontalAlignment','center','VerticalAlignment','top','FontName','Times New Roman');
box on 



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

xlim([1,200]);
xticks([1, 50, 100, 150, 200]);
xticklabels({'1','50','100','150','200'});


% legend('middle-aged (50-79 years)','Location','southwest','Box', 'off',...,
%     'FontName','Times New Roman','FontSize',fontsize2);
% uistack(legend, 'bottom');
text(abcd_offset,1,{'E'},'Units','normalized','FontSize',fontsize2,'FontWeight','bold',...,
    'HorizontalAlignment','center','VerticalAlignment','top','FontName','Times New Roman');
box on 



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

xlim([1,200]);
xticks([1, 50, 100, 150, 200]);
xticklabels({'1','50','100','150','200'});


% legend('elderly (\geq 80 years)','Interpreter','tex',...,
%     'Box', 'off','FontName','Times New Roman','FontSize',fontsize2,'Location','SouthWest');
% uistack(legend, 'bottom');
text(abcd_offset,1,{'F'},'Units','normalized','FontSize',fontsize2,'FontWeight','bold',...,
    'HorizontalAlignment','center','VerticalAlignment','top','FontName','Times New Roman');
box on 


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

xlim([1,200]);
xticks([1, 50, 100, 150, 200]);
xticklabels({'1','50','100','150','200'});


% legend('young (0-49 years)','Location','southwest','Box', 'off',...,
%     'FontName','Times New Roman','FontSize',fontsize2);
% uistack(legend, 'bottom');
text(abcd_offset1,1,{'G'},'Units','normalized','FontSize',fontsize2,'FontWeight','bold',...,
    'HorizontalAlignment','center','VerticalAlignment','top','FontName','Times New Roman');
box on 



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

xlim([1,200]);
xticks([1, 50, 100, 150, 200]);
xticklabels({'1','50','100','150','200'});


% legend('middle-aged (50-79 years)','Location','southwest','Box', 'off',...,
%     'FontName','Times New Roman','FontSize',fontsize2);
% uistack(legend, 'bottom');
text(abcd_offset,1,{'H'},'Units','normalized','FontSize',fontsize2,'FontWeight','bold',...,
    'HorizontalAlignment','center','VerticalAlignment','top','FontName','Times New Roman');
box on 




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

xlim([1,200]);
xticks([1, 50, 100, 150, 200]);
xticklabels({'1','50','100','150','200'});


% legend('elderly (\geq 80 years)','Interpreter','tex',...,
%     'Location','southwest','Box', 'off','FontName','Times New Roman','FontSize',fontsize2);
% uistack(legend, 'bottom');
text(abcd_offset,1,{'I'},'Units','normalized','FontSize',fontsize2,'FontWeight','bold',...,
    'HorizontalAlignment','center','VerticalAlignment','top','FontName','Times New Roman');
box on 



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

xlabel('Days since the last injection');
ylabel({'3-dose protection against';'critical hospitalization'},'Units','normalized','Position',...,
    [label_offset,0.5,0],'FontName','Times New Roman','FontSize',fontsize2)
set(gca,'FontName','Times New Roman','FontSize',fontsize2);
ylim([0,1]);
yticks([0.2, 0.4, 0.6, 0.8, 1]);
yticklabels({'20%','40%','60%','80%','100%'});

xlim([1,200]);
xticks([1, 50, 100, 150, 200]);
xticklabels({'1','50','100','150','200'});


% legend('young (0-49 years)','Location','southwest','Box', 'off',...,
%     'FontName','Times New Roman','FontSize',fontsize2);
% uistack(legend, 'bottom');
text(abcd_offset1,1,{'J'},'Units','normalized','FontSize',fontsize2,'FontWeight','bold',...,
    'HorizontalAlignment','center','VerticalAlignment','top','FontName','Times New Roman');
box on 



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


xlabel('Days since the last injection');
% ylabel('Vaccine protection','Units','normalized','Position',[label_offset,0.5,0])
set(gca,'FontName','Times New Roman','FontSize',fontsize2);
ylim([0,1]);
yticks([0.2, 0.4, 0.6, 0.8, 1]);
yticklabels({'20%','40%','60%','80%','100%'});

xlim([1,200]);
xticks([1, 50, 100, 150, 200]);
xticklabels({'1','50','100','150','200'});


% legend('middle-aged (50-79 years)','Location','southwest','Box', 'off',...,
%     'FontName','Times New Roman','FontSize',fontsize2);
% uistack(legend, 'bottom');
text(abcd_offset,1,{'K'},'Units','normalized','FontSize',fontsize2,'FontWeight','bold',...,
    'HorizontalAlignment','center','VerticalAlignment','top','FontName','Times New Roman');
box on 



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


xlabel('Days since the last injection');
% ylabel('Vaccine protection','Units','normalized','Position',[label_offset,0.5,0])
set(gca,'FontSize',fontsize2,'FontName','Times New Roman');
ylim([0,1]);
yticks([0.2, 0.4, 0.6, 0.8, 1]);
yticklabels({'20%','40%','60%','80%','100%'});

xlim([1,200]);
xticks([1, 50, 100, 150, 200]);
xticklabels({'1','50','100','150','200'});

% legend('elderly (\geq 80 years)','Interpreter','tex',...,
%     'Location','southwest','Box', 'off','FontName','Times New Roman','FontSize',fontsize2);
% uistack(legend, 'bottom');
text(abcd_offset,1,{'L'},'Units','normalized','FontSize',fontsize2,'FontWeight','bold',...,
    'HorizontalAlignment','center','VerticalAlignment','top','FontName','Times New Roman');
box on 

savefig(fig2, 'Journal_Figure5_Protection_260728.fig');
exportgraphics(fig2, 'Journal_Figure5_Protection_260728.png', ...
    'Resolution', 800, 'BackgroundColor', 'white');
fprintf('✅ Figure 5 已保存\n');







fontsize1 = 29;
abcd_offset2  = -0.2;
abcd_offset3  = -0.27;
label_offset2 = -0.13;  
fig3 = figure('Position', [100, 50, 2000, 3000], 'Units', 'pixels'); 
set(fig3, 'DefaultAxesLooseInset', [0.1, 0.2, 0.05, 0.05]);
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


%% =============== 5. 两针疫苗住院时长 ===================================================

boosting =1-exp((log(1/50)/6)*(x-1));


ax1 = axes('Position', pos1); 
axes(ax1)

staylength_hos_2nd_mo_y_all =zeros(n_draw , length(x));
for i = 1:n_draw
lambda_0_mo_y = sample_selected{i,7}; 
lambda_2nd_mo_y = sample_selected{i,19};    
omega_2nd_mo_y = sample_selected{i,37};
ad_mo_y = sample_selected{i,49};
staylength_hos_2nd_mo_y = -lambda_2nd_mo_y.*boosting.*exp(log(ad_mo_y*omega_2nd_mo_y)*((x-1)/89).^0.8)+lambda_0_mo_y;
staylength_hos_2nd_mo_y_all(i,:) = staylength_hos_2nd_mo_y';
end

staylength_hos_2nd_mo_y_mean = mean(staylength_hos_2nd_mo_y_all,1);
staylength_hos_2nd_mo_y_upper  = prctile (staylength_hos_2nd_mo_y_all,97.5,1);
staylength_hos_2nd_mo_y_lower  = prctile (staylength_hos_2nd_mo_y_all,2.5,1);


plot(x,staylength_hos_2nd_mo_y_mean,'LineWidth',linesize,'Color',[1 0.7882 0.0471]);
hold on;

patch([x,flip(x)],[staylength_hos_2nd_mo_y_lower,flip(staylength_hos_2nd_mo_y_upper)],...
    [1 0.7882 0.0471],'EdgeColor','None','FaceAlpha',0.1);
hold on;

% xlabel('Days');
ylabel({'2-dose LOS for';'non-critical occupancy'},'Units','normalized',...,
    'Position',[label_offset2,0.5,0],'FontName','Times New Roman','FontSize',fontsize1)
set(gca,'FontName','Times New Roman','FontSize',fontsize1);
ylim([1,15]);

xlim([1,200]);
xticks([1, 50, 100, 150, 200]);
xticklabels({'1','50','100','150','200'});


legend('aged 0-49 years','Box', 'off',...,
    'FontName','Times New Roman','FontSize',fontsize1);
uistack(legend, 'bottom');
text(abcd_offset3,1,{'A'},'Units','normalized','FontWeight','bold','HorizontalAlignment','center',...,
    'VerticalAlignment','top','FontName','Times New Roman','FontSize',fontsize1);
box on 



ax2 = axes('Position', pos2); 
axes(ax2)

staylength_hos_2nd_mo_m_all =zeros(n_draw , length(x));
for i = 1:n_draw
lambda_0_mo_m = sample_selected{i,8};     
lambda_2nd_mo_m = sample_selected{i,20};  
omega_2nd_mo_m = sample_selected {i,38};
ad_mo_m = sample_selected{i,50};
staylength_hos_2nd_mo_m = -lambda_2nd_mo_m.*boosting.* exp(log(ad_mo_m*omega_2nd_mo_m)*((x-1)/89).^0.8)+lambda_0_mo_m;
staylength_hos_2nd_mo_m_all(i,:) = staylength_hos_2nd_mo_m';
end

staylength_hos_2nd_mo_m_mean = mean(staylength_hos_2nd_mo_m_all,1);
staylength_hos_2nd_mo_m_upper  = prctile (staylength_hos_2nd_mo_m_all,97.5,1);
staylength_hos_2nd_mo_m_lower  = prctile (staylength_hos_2nd_mo_m_all,2.5,1);


plot(x,staylength_hos_2nd_mo_m_mean,'LineWidth',linesize,'Color',[0.3804 0.6039 0.9647]);
hold on;

patch([x,flip(x)],[staylength_hos_2nd_mo_m_lower,flip(staylength_hos_2nd_mo_m_upper)],...
    [0.3804 0.6039 0.9647],'EdgeColor','None','FaceAlpha',0.1);
hold on;

% xlabel('Days');
% ylabel('LOS','Units','normalized','Position',[label_offset,0.5,0])
set(gca,'FontName','Times New Roman','FontSize',fontsize1);
ylim([1,15]);

xlim([1,200]);
xticks([1, 50, 100, 150, 200]);
xticklabels({'1','50','100','150','200'});

legend('aged 50-79 years','Box', 'off',...,
    'FontName','Times New Roman','FontSize',fontsize1);
uistack(legend, 'bottom');
text(abcd_offset2,1,{'B'},'Units','normalized','FontWeight','bold','HorizontalAlignment','center',...,
    'VerticalAlignment','top','FontName','Times New Roman','FontSize',fontsize1);
box on 




ax3 = axes('Position', pos3); 
axes(ax3)

staylength_hos_2nd_mo_e_all =zeros(n_draw , length(x));

for i = 1:n_draw
lambda_0_mo_e = sample_selected{i,9}; 
lambda_2nd_mo_e = sample_selected{i,21};    
omega_2nd_mo_e = sample_selected {i,39};
ad_mo_e = sample_selected{i,51};
staylength_hos_2nd_mo_e = -lambda_2nd_mo_e.*boosting.*exp(log(ad_mo_e*omega_2nd_mo_e)*((x-1)/89).^0.8)+lambda_0_mo_e;
staylength_hos_2nd_mo_e_all(i,:) = staylength_hos_2nd_mo_e';
end

staylength_hos_2nd_mo_e_mean = mean(staylength_hos_2nd_mo_e_all,1);
staylength_hos_2nd_mo_e_upper  = prctile (staylength_hos_2nd_mo_e_all,97.5,1);
staylength_hos_2nd_mo_e_lower  = prctile (staylength_hos_2nd_mo_e_all,2.5,1);


plot(x,staylength_hos_2nd_mo_e_mean,'LineWidth',linesize,'Color',[0.9255 0.1686 0.1412]);
hold on;

patch([x,flip(x)],[staylength_hos_2nd_mo_e_lower,flip(staylength_hos_2nd_mo_e_upper)],...
    [0.9255 0.1686 0.1412],'EdgeColor','None','FaceAlpha',0.1);
hold on;

% xlabel('Days');
% ylabel('LOS','Units','normalized','Position',[label_offset,0.5,0])
set(gca,'FontName','Times New Roman','FontSize',fontsize1);
ylim([1,15]);
xlim([1,200]);
xticks([1, 50, 100, 150, 200]);
xticklabels({'1','50','100','150','200'});


legend('aged \geq 80 years','Interpreter','tex',...,
    'Box', 'off','FontName','Times New Roman','FontSize',fontsize1);
uistack(legend, 'bottom');
text(abcd_offset2,1,{'C'},'Units','normalized','FontWeight','bold','VerticalAlignment','top',...,
    'HorizontalAlignment','center','FontName','Times New Roman','FontSize',fontsize1);
box on 



ax4 = axes('Position', pos4); 
axes(ax4)

staylength_hos_2nd_cr_y_all =zeros(n_draw , length(x));
for i = 1:n_draw
lambda_0_cr_y = sample_selected{i,10}; 
lambda_2nd_cr_y = sample_selected{i,22};     
omega_2nd_cr_y = sample_selected {i,40};
ad_cr_y = sample_selected{i,52};
staylength_hos_2nd_cr_y =  -lambda_2nd_cr_y.*boosting.*exp(log(ad_cr_y*omega_2nd_cr_y)*((x-1)/89).^0.8)+lambda_0_cr_y;
staylength_hos_2nd_cr_y_all(i,:) = staylength_hos_2nd_cr_y';
end

staylength_hos_2nd_cr_y_mean = mean(staylength_hos_2nd_cr_y_all,1);
staylength_hos_2nd_cr_y_upper  = prctile (staylength_hos_2nd_cr_y_all,97.5,1);
staylength_hos_2nd_cr_y_lower  = prctile (staylength_hos_2nd_cr_y_all,2.5,1);


plot(x,staylength_hos_2nd_cr_y_mean,'LineWidth',linesize,'Color',[1 0.7882 0.0471]);
hold on;

patch([x,flip(x)],[staylength_hos_2nd_cr_y_lower,flip(staylength_hos_2nd_cr_y_upper)],...
    [1 0.7882 0.0471],'EdgeColor','None','FaceAlpha',0.1);
hold on;

% xlabel('Days');
ylabel({'2-dose LOS for';'critical occupancy'},'Units','normalized',...,
    'Position',[label_offset2,0.5,0],'FontName','Times New Roman','FontSize',fontsize1)
set(gca,'FontName','Times New Roman','FontSize',fontsize1);
ylim([1,21]);

xlim([1,200]);
xticks([1, 50, 100, 150, 200]);
xticklabels({'1','50','100','150','200'});

% legend('young (0-49 years)','Box', 'off',...,
%     'FontName','Times New Roman','FontSize',fontsize1);
% uistack(legend, 'bottom');
text(abcd_offset3,1,{'D'},'Units','normalized','FontWeight','bold','HorizontalAlignment','center',...,
    'VerticalAlignment','top','FontName','Times New Roman','FontSize',fontsize1);
box on 



ax5 = axes('Position', pos5); 
axes(ax5)

staylength_hos_2nd_cr_m_all =zeros(n_draw , length(x));

for i = 1:n_draw
lambda_0_cr_m = sample_selected{i,11};
lambda_2nd_cr_m = sample_selected{i,23};         
omega_2nd_cr_m = sample_selected {i,41};
ad_cr_m = sample_selected{i,53};
staylength_hos_2nd_cr_m = -lambda_2nd_cr_m.*boosting.*exp(log(ad_cr_m*omega_2nd_cr_m)*((x-1)/89).^0.8)+lambda_0_cr_m;
staylength_hos_2nd_cr_m_all(i,:) = staylength_hos_2nd_cr_m';
end

staylength_hos_2nd_cr_m_mean = mean(staylength_hos_2nd_cr_m_all,1);
staylength_hos_2nd_cr_m_upper  = prctile (staylength_hos_2nd_cr_m_all,97.5,1);
staylength_hos_2nd_cr_m_lower  = prctile (staylength_hos_2nd_cr_m_all,2.5,1);

plot(x,staylength_hos_2nd_cr_m_mean,'LineWidth',linesize,'Color',[0.3804 0.6039 0.9647]);
hold on;

patch([x,flip(x)],[staylength_hos_2nd_cr_m_lower,flip(staylength_hos_2nd_cr_m_upper)],...
    [0.3804 0.6039 0.9647],'EdgeColor','None','FaceAlpha',0.1);
hold on;


% xlabel('Days');
% ylabel('LOS','Units','normalized','Position',[label_offset,0.5,0])
set(gca,'FontName','Times New Roman','FontSize',fontsize1);
ylim([1,21]);

xlim([1,200]);
xticks([1, 50, 100, 150, 200]);
xticklabels({'1','50','100','150','200'});

% legend('middle-age (50-79 years)','Box', 'off',...,
%     'FontName','Times New Roman','FontSize',fontsize1);

text(abcd_offset2,1,{'E'},'Units','normalized','FontWeight','bold','HorizontalAlignment',...,
    'center','VerticalAlignment','top','FontName','Times New Roman','FontSize',fontsize1);
box on 



ax6 = axes('Position', pos6); 
axes(ax6)

staylength_hos_2nd_cr_e_all =zeros(n_draw , length(x));

for i = 1:n_draw
lambda_0_cr_e = sample_selected{i,12};
lambda_2nd_cr_e = sample_selected{i,24};      
omega_2nd_cr_e = sample_selected {i,42};
ad_cr_e = sample_selected{i,54};
staylength_hos_2nd_cr_e = -lambda_2nd_cr_e.*boosting.*exp(log(ad_cr_e*omega_2nd_cr_e)*((x-1)/89).^0.8)+lambda_0_cr_e;
staylength_hos_2nd_cr_e_all(i,:) = staylength_hos_2nd_cr_e';
end

staylength_hos_2nd_cr_e_mean = mean(staylength_hos_2nd_cr_e_all,1);
staylength_hos_2nd_cr_e_upper  = prctile (staylength_hos_2nd_cr_e_all,97.5,1);
staylength_hos_2nd_cr_e_lower  = prctile (staylength_hos_2nd_cr_e_all,2.5,1);


plot(x,staylength_hos_2nd_cr_e_mean,'LineWidth',linesize,'Color',[0.9255 0.1686 0.1412]);
hold on;

patch([x,flip(x)],[staylength_hos_2nd_cr_e_lower,flip(staylength_hos_2nd_cr_e_upper)],...
    [0.9255 0.1686 0.1412],'EdgeColor','None','FaceAlpha',0.1);
hold on;

% xlabel('Days');
% ylabel('LOS','Units','normalized','Position',[label_offset,0.5,0])
set(gca,'FontName','Times New Roman','FontSize',fontsize1);
ylim([1,21]);

xlim([1,200]);
xticks([1, 50, 100, 150, 200]);
xticklabels({'1','50','100','150','200'});

% legend('elderly (\geq 80 years)','Interpreter','tex',...,
%    'Box', 'off','FontName','Times New Roman','FontSize',fontsize1);

text(abcd_offset2,1,{'F'},'Units','normalized','FontWeight','bold','HorizontalAlignment','center',...,
    'VerticalAlignment','top','FontName','Times New Roman','FontSize',fontsize1);
box on 

b2_200 = 1-exp((log(1/50)/6)*(200-1));
%% ===============6. 三针疫苗住院时长 ===================================================

ax7 = axes('Position', pos7); 
axes(ax7)

staylength_hos_3rd_mo_y_all =zeros(n_draw , length(x));
for i = 1:n_draw
lambda_0_mo_y = sample_selected{i,7}; 
lambda_3rd_mo_y = sample_selected{i,31};    
omega_3rd_mo_y = sample_selected {i,43};
ad_mo_y = sample_selected{i,49};

lambda_2nd_mo_y = sample_selected{i,19};
omega_2nd_mo_y = sample_selected{i,37};

day200 = 200;
los_2nd_day200 = -lambda_2nd_mo_y.*b2_200*exp(log(ad_mo_y*omega_2nd_mo_y)*((day200-1)/89).^0.8)+lambda_0_mo_y;

staylength_hos_3rd_mo_y = -lambda_3rd_mo_y.*boosting.*exp(log(ad_mo_y*omega_3rd_mo_y)*((x-1)/89).^0.8)+los_2nd_day200;
staylength_hos_3rd_mo_y_all(i,:) = staylength_hos_3rd_mo_y';

end

staylength_hos_3rd_mo_y_mean = mean(staylength_hos_3rd_mo_y_all,1);
staylength_hos_3rd_mo_y_upper  = prctile (staylength_hos_3rd_mo_y_all,97.5,1);
staylength_hos_3rd_mo_y_lower  = prctile (staylength_hos_3rd_mo_y_all,2.5,1);

plot(x,staylength_hos_3rd_mo_y_mean,'LineWidth',linesize,'Color',[1 0.7882 0.0471]);
hold on;

patch([x,flip(x)],[staylength_hos_3rd_mo_y_lower,flip(staylength_hos_3rd_mo_y_upper)],...
    [1 0.7882 0.0471],'EdgeColor','None','FaceAlpha',0.1);
hold on;


% xlabel('Days');
ylabel({'3-dose LOS for';'non-critical occupancy'},'Units','normalized',...,
    'Position',[label_offset2,0.5,0])
set(gca,'FontName','Times New Roman','FontSize',fontsize1);
ylim([1,15]);

xlim([1,200]);
xticks([1, 50, 100, 150, 200]);
xticklabels({'1','50','100','150','200'});

% legend('young (0-49 years)','Box', 'off',...,
%     'FontName','Times New Roman','FontSize',fontsize1);
% uistack(legend, 'bottom');
text(abcd_offset3,1,{'G'},'Units','normalized','FontWeight','bold','HorizontalAlignment','center',...,
    'VerticalAlignment','top','FontName','Times New Roman','FontSize',fontsize1);
box on 



ax8 = axes('Position', pos8); 
axes(ax8)

staylength_hos_3rd_mo_m_all =zeros(n_draw , length(x));
for i = 1:n_draw
lambda_0_mo_m = sample_selected{i,8};     
lambda_3rd_mo_m = sample_selected{i,32};  
omega_3rd_mo_m = sample_selected {i,44};
ad_mo_m         = sample_selected{i,50};   % LOS scaling factor ad


lambda_2nd_mo_m = sample_selected{i,20};   % 二针中年non‑critical lambda
omega_2nd_mo_m  = sample_selected{i,38};   % 二针waning rate
day200 = 200;
los_2nd_day200_m = -lambda_2nd_mo_m.*b2_200*exp(log(ad_mo_m*omega_2nd_mo_m)*((day200-1)/89).^0.8)+lambda_0_mo_m;

staylength_hos_3rd_mo_m = -lambda_3rd_mo_m.*boosting.* exp(log(ad_mo_m*omega_3rd_mo_m)*((x-1)/89).^0.8)+los_2nd_day200_m;
staylength_hos_3rd_mo_m_all(i,:) = staylength_hos_3rd_mo_m';
end

staylength_hos_3rd_mo_m_mean = mean(staylength_hos_3rd_mo_m_all,1);
staylength_hos_3rd_mo_m_upper  = prctile (staylength_hos_3rd_mo_m_all,97.5,1);
staylength_hos_3rd_mo_m_lower  = prctile (staylength_hos_3rd_mo_m_all,2.5,1);

plot(x,staylength_hos_3rd_mo_m_mean,'LineWidth',linesize,'Color',[0.3804 0.6039 0.9647]);
hold on;

patch([x,flip(x)],[staylength_hos_3rd_mo_m_lower,flip(staylength_hos_3rd_mo_m_upper)],...
    [0.3804 0.6039 0.9647],'EdgeColor','None','FaceAlpha',0.1);
hold on;


% xlabel('Days');
% ylabel('LOS','Units','normalized','Position',[label_offset,0.5,0])
set(gca,'FontName','Times New Roman','FontSize',fontsize1);
ylim([1,15]);

xlim([1,200]);
xticks([1, 50, 100, 150, 200]);
xticklabels({'1','50','100','150','200'});

% legend('middle-aged (50-79 years)','Box', 'off',...,
%     'FontName','Times New Roman','FontSize',fontsize1);
% uistack(legend, 'bottom');
text(abcd_offset2,1,{'H'},'Units','normalized','FontSize',fontsize1,'FontWeight','bold',...,
    'HorizontalAlignment','center','VerticalAlignment','top');
box on 




ax9 = axes('Position', pos9); 
axes(ax9)

staylength_hos_3rd_mo_e_all =zeros(n_draw , length(x));

for i = 1:n_draw
lambda_0_mo_e = sample_selected{i,9}; 
lambda_3rd_mo_e = sample_selected{i,33};    
omega_3rd_mo_e = sample_selected {i,45};
ad_mo_e         = sample_selected{i,51};   % LOS缩放因子ad


lambda_2nd_mo_e = sample_selected{i,21};   % 老年non‑critical二针lambda
omega_2nd_mo_e  = sample_selected{i,39};   % 二针waning rate
day200 = 200;
    los_2nd_day200_e = -lambda_2nd_mo_e.*b2_200*exp(log(ad_mo_e*omega_2nd_mo_e)*((day200-1)/89).^0.8)+lambda_0_mo_e;


staylength_hos_3rd_mo_e = -lambda_3rd_mo_e.*boosting.*exp(log(ad_mo_e*omega_3rd_mo_e)*((x-1)/89).^0.8) + los_2nd_day200_e;
staylength_hos_3rd_mo_e_all(i,:) = staylength_hos_3rd_mo_e';
end

staylength_hos_3rd_mo_e_mean = mean(staylength_hos_3rd_mo_e_all,1);
staylength_hos_3rd_mo_e_upper  = prctile (staylength_hos_3rd_mo_e_all,97.5,1);
staylength_hos_3rd_mo_e_lower  = prctile (staylength_hos_3rd_mo_e_all,2.5,1);

plot(x,staylength_hos_3rd_mo_e_mean,'LineWidth',linesize,'Color',[0.9255 0.1686 0.1412]);
hold on;

patch([x,flip(x)],[staylength_hos_3rd_mo_e_lower,flip(staylength_hos_3rd_mo_e_upper)],...
    [0.9255 0.1686 0.1412],'EdgeColor','None','FaceAlpha',0.1);
hold on;

% xlabel('Days');
% ylabel('LOS','Units','normalized','Position',[label_offset,0.5,0])
set(gca,'FontName','Times New Roman','FontSize',fontsize1);
ylim([1,15]);

xlim([1,200]);
xticks([1, 50, 100, 150, 200]);
xticklabels({'1','50','100','150','200'});


% legend('elderly (\geq 80 years)','Interpreter','tex',...,
%     'Box', 'off','FontName','Times New Roman','FontSize',fontsize1);
% uistack(legend, 'bottom');
text(abcd_offset2,1,{'I'},'Units','normalized','FontWeight','bold','HorizontalAlignment','center',...,
    'VerticalAlignment','top','FontName','Times New Roman','FontSize',fontsize1);
box on 



ax10 = axes('Position', pos10); 
axes(ax10)

staylength_hos_3rd_cr_y_all =zeros(n_draw , length(x));
for i = 1:n_draw
lambda_0_cr_y = sample_selected{i,10}; 
lambda_3rd_cr_y = sample_selected{i,34};     
omega_3rd_cr_y = sample_selected {i,46};
ad_cr_y         = sample_selected{i,52};   % critical通路 ad缩放因子

lambda_2nd_cr_y = sample_selected{i,22};   % young critical 二针lambda
omega_2nd_cr_y  = sample_selected{i,40};   % 二针waning rate critical
day200 = 200;
los_2nd_day200_cr_y = -lambda_2nd_cr_y.*b2_200*exp(log(ad_cr_y*omega_2nd_cr_y)*((day200-1)/89).^0.8)+lambda_0_cr_y;

staylength_hos_3rd_cr_y =  -lambda_3rd_cr_y.*boosting.*exp(log(ad_cr_y*omega_3rd_cr_y)*((x-1)/89).^0.8) + los_2nd_day200_cr_y;
staylength_hos_3rd_cr_y_all(i,:) = staylength_hos_3rd_cr_y';
end


staylength_hos_3rd_cr_y_mean = mean(staylength_hos_3rd_cr_y_all,1);
staylength_hos_3rd_cr_y_upper  = prctile (staylength_hos_3rd_cr_y_all,97.5,1);
staylength_hos_3rd_cr_y_lower  = prctile (staylength_hos_3rd_cr_y_all,2.5,1);

plot(x,staylength_hos_3rd_cr_y_mean,'LineWidth',linesize,'Color',[1 0.7882 0.0471]);
hold on;

patch([x,flip(x)],[staylength_hos_3rd_cr_y_lower,flip(staylength_hos_3rd_cr_y_upper)],...
    [1 0.7882 0.0471],'EdgeColor','None','FaceAlpha',0.1);
hold on;


xlabel('Days since the last injection');
ylabel({'3-dose LOS for';'critical occupancy'},'Units','normalized',...,
    'Position',[label_offset2,0.5,0],'FontName','Times New Roman','FontSize',fontsize1)
set(gca,'FontName','Times New Roman','FontSize',fontsize1);
ylim([1,21]);

xlim([1,200]);
xticks([1, 50, 100, 150, 200]);
xticklabels({'1','50','100','150','200'});

% legend('young (0-49 years)','Box', 'off',...,
%     'FontName','Times New Roman','FontSize',fontsize1);
% uistack(legend, 'bottom');
text(abcd_offset3,1,{'J'},'Units','normalized','FontWeight','bold','HorizontalAlignment','center',...,
    'VerticalAlignment','top','FontName','Times New Roman','FontSize',fontsize1);
box on 



ax11 = axes('Position', pos11); 
axes(ax11)

staylength_hos_3rd_cr_m_all =zeros(n_draw , length(x));

for i = 1:n_draw
lambda_0_cr_m = sample_selected{i,11};
lambda_3rd_cr_m = sample_selected{i,35};         
omega_3rd_cr_m = sample_selected {i,47};
ad_cr_m         = sample_selected{i,53};   % critical通路ad缩放因子

lambda_2nd_cr_m = sample_selected{i,23};   % middle‑aged critical 二针lambda
omega_2nd_cr_m  = sample_selected{i,41};   % 二针critical waning rate
day200 = 200;
los_2nd_day200_cr_m = -lambda_2nd_cr_m.*b2_200*exp(log(ad_cr_m*omega_2nd_cr_m)*((day200-1)/89).^0.8)+lambda_0_cr_m;

staylength_hos_3rd_cr_m = -lambda_3rd_cr_m.*boosting.*exp(log(ad_cr_m*omega_3rd_cr_m)*((x-1)/89).^0.8) + los_2nd_day200_cr_m;
staylength_hos_3rd_cr_m_all(i,:) = staylength_hos_3rd_cr_m';

end

staylength_hos_3rd_cr_m_mean = mean(staylength_hos_3rd_cr_m_all,1);
staylength_hos_3rd_cr_m_upper  = prctile (staylength_hos_3rd_cr_m_all,97.5,1);
staylength_hos_3rd_cr_m_lower  = prctile (staylength_hos_3rd_cr_m_all,2.5,1);

plot(x,staylength_hos_3rd_cr_m_mean,'LineWidth',linesize,'Color',[0.3804 0.6039 0.9647]);
hold on;

patch([x,flip(x)],[staylength_hos_3rd_cr_m_lower,flip(staylength_hos_3rd_cr_m_upper)],...
    [0.3804 0.6039 0.9647],'EdgeColor','None','FaceAlpha',0.1);
hold on;

xlabel('Days since the last injection');
% ylabel('LOS','Units','normalized','Position',[label_offset,0.5,0])
set(gca,'FontName','Times New Roman','FontSize',fontsize1);
ylim([1,21]);

xlim([1,200]);
xticks([1, 50, 100, 150, 200]);
xticklabels({'1','50','100','150','200'});


% legend('middle-aged (50-79 years)','Box', 'off',...,
%     'FontName','Times New Roman','FontSize',fontsize1);
% uistack(legend, 'bottom');
text(abcd_offset2,1,{'K'},'Units','normalized','FontName','Times New Roman','FontSize',fontsize1,...,
    'FontWeight','bold','HorizontalAlignment','center','VerticalAlignment','top');
box on 



ax12 = axes('Position', pos12); 
axes(ax12)

staylength_hos_3rd_cr_e_all =zeros(n_draw , length(x));

for i = 1:n_draw
lambda_0_cr_e = sample_selected{i,12};
lambda_3rd_cr_e = sample_selected{i,36};      
omega_3rd_cr_e = sample_selected {i,48};
ad_cr_e         = sample_selected{i,54};   % critical通路ad缩放因子

lambda_2nd_cr_e = sample_selected{i,24};   % 老年critical二针lambda
omega_2nd_cr_e  = sample_selected{i,42};   % 二针critical waning rate
day200 = 200;
los_2nd_day200_cr_e = -lambda_2nd_cr_e.*b2_200*exp(log(ad_cr_e*omega_2nd_cr_e)*((day200-1)/89).^0.8)+lambda_0_cr_e;

staylength_hos_3rd_cr_e = -lambda_3rd_cr_e.*boosting.*exp(log(ad_cr_e*omega_3rd_cr_e)*((x-1)/89).^0.8) + los_2nd_day200_cr_e;
staylength_hos_3rd_cr_e_all(i,:) = staylength_hos_3rd_cr_e';
end

staylength_hos_3rd_cr_e_mean = mean(staylength_hos_3rd_cr_e_all,1);
staylength_hos_3rd_cr_e_upper  = prctile (staylength_hos_3rd_cr_e_all,97.5,1);
staylength_hos_3rd_cr_e_lower  = prctile (staylength_hos_3rd_cr_e_all,2.5,1);

plot(x,staylength_hos_3rd_cr_e_mean,'LineWidth',linesize,'Color',[0.9255 0.1686 0.1412]);
hold on;

patch([x,flip(x)],[staylength_hos_3rd_cr_e_lower,flip(staylength_hos_3rd_cr_e_upper)],...
    [0.9255 0.1686 0.1412],'EdgeColor','None','FaceAlpha',0.1);
hold on;


xlabel('Days since the last injection');
% ylabel('LOS','Units','normalized','Position',[label_offset,0.5,0])
set(gca,'FontName','Times New Roman','FontSize',fontsize1);
ylim([1,21]);

xlim([1,200]);
xticks([1, 50, 100, 150, 200]);
xticklabels({'1','50','100','150','200'});


% legend('elderly (\geq 80 years)','Interpreter','tex',...,
%     'Box', 'off','FontName','Times New Roman','FontSize',fontsize1);
% uistack(legend, 'bottom');
text(abcd_offset2,1,{'L'},'Units','normalized','FontWeight','bold','HorizontalAlignment','center',...,
    'VerticalAlignment','top','FontName','Times New Roman','FontSize',fontsize1);
box on 


savefig(fig3, 'Journal_Figure6_LOS_260728.fig');
exportgraphics(fig3, 'Journal_Figure6_LOS_260728.png', ...
    'Resolution', 800, 'BackgroundColor', 'white');
fprintf('✅ 图片6已保存\n');



fig4 = figure('Position', [100, 50, 2000, 1900], 'Units', 'pixels'); 
set(fig4, 'DefaultAxesLooseInset', [0.1, 0.2, 0.05, 0.05]);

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
% ===== 图A: 年轻人 non-critical =====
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

% ===== 图B: 年轻人 critical =====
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

% ===== 图C: 中年人 non-critical =====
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

% ===== 图D: 中年人 critical =====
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




% ===== 图E: 老年人 non-critical =====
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



% ===== 图F: 老年人 critical =====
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


savefig(fig4, 'Figure1_6sub_protection_260829.fig');
exportgraphics(fig4, 'Figure1_6sub_protection_260829.png', ...
    'Resolution', 800, 'BackgroundColor', 'white');
fprintf('✅ Figure1_6sub_protection_260829已保存\n');




fig5 = figure('Position', [100, 50, 2000, 1900], 'Units', 'pixels');
set(fig5, 'DefaultAxesLooseInset', [0.1, 0.2, 0.05, 0.05]);

posA = [0.120, 0.73, 0.38, 0.25];  % A:young non‑critical(ax1+ax7)
posB = [0.590, 0.73, 0.38, 0.25];  % B:young critical(ax4+ax10)
posC = [0.120, 0.40, 0.38, 0.25];  % C:middle non‑critical(ax2+ax8)
posD = [0.590, 0.40, 0.38, 0.25];  % D:middle critical(ax5+ax11)
posE = [0.120, 0.07, 0.38, 0.25];  % E:elderly non‑critical(ax3+ax9)
posF = [0.590, 0.07, 0.38, 0.25];  % F:elderly critical(ax6+ax12)

color_yellow = [1 0.7882 0.0471];
color_blue   = [0.3804 0.6039 0.9647];
color_red    = [0.9255 0.1686 0.1412];

x2 = 1:200;
x3 = 201:400;   %三针对应横坐标，偏移+200

linesize  = 4;
fontsize3 = 32;

%% ========= A young non‑critical ax1+ax7 =========
axA = axes('Position', posA); axes(axA); hold on;
label_offset_A = -0.08;
abcd_offset_A = -0.2;

plot(x2, staylength_hos_2nd_mo_y_mean, 'LineWidth', linesize, 'Color', color_yellow, 'LineStyle', '-');
patch([x2, fliplr(x2)], [staylength_hos_2nd_mo_y_lower, fliplr(staylength_hos_2nd_mo_y_upper)], ...
    color_yellow, 'EdgeColor', 'none', 'FaceAlpha', 0.1);

plot(x3, staylength_hos_3rd_mo_y_mean, 'LineWidth', linesize, 'Color', color_yellow, 'LineStyle', '-');
patch([x3, fliplr(x3)], [staylength_hos_3rd_mo_y_lower, fliplr(staylength_hos_3rd_mo_y_upper)], ...
    color_yellow, 'EdgeColor', 'none', 'FaceAlpha', 0.1);

xline(200, '--k', 'LineWidth', 2.5);
text(200, 9, 'Booster', 'HorizontalAlignment', 'center', 'FontName', 'Times New Roman', 'FontSize', fontsize3-2);

ylabel({'LOS for'; 'hospitalization aged 0‑49'}, 'Units', 'normalized', ...
    'Position', [label_offset_A, 0.5, 0], 'FontName', 'Times New Roman', 'FontSize', fontsize3);
set(gca, 'FontName', 'Times New Roman', 'FontSize', fontsize3);

xlim([1, 400]);
xticks([1, 100, 200, 300, 400]);
xticklabels({'1','100','200(1)','100','200'});
ylim([2, 10]);
yticks([3,6,9]);

legend('Non-critical', 'Box', 'off', 'FontName', 'Times New Roman', ...
    'FontSize', fontsize3, 'Location', 'northeast');
text(axA, abcd_offset_A, 1, {'A'}, 'Units', 'normalized', 'FontSize', fontsize3, 'FontWeight', 'bold', ...
    'HorizontalAlignment', 'left', 'VerticalAlignment', 'top', 'FontName', 'Times New Roman');
box on;

%% ========= B young critical ax4+ax10 =========
axB = axes('Position', posB); axes(axB); hold on;
label_offset_B = -0.08;
abcd_offset_B = -0.2;

plot(x2, staylength_hos_2nd_cr_y_mean, 'LineWidth', linesize, 'Color', color_yellow, 'LineStyle', '-');
patch([x2, fliplr(x2)], [staylength_hos_2nd_cr_y_lower, fliplr(staylength_hos_2nd_cr_y_upper)], ...
    color_yellow, 'EdgeColor', 'none', 'FaceAlpha', 0.1);

plot(x3, staylength_hos_3rd_cr_y_mean, 'LineWidth', linesize, 'Color', color_yellow, 'LineStyle', '-');
patch([x3, fliplr(x3)], [staylength_hos_3rd_cr_y_lower, fliplr(staylength_hos_3rd_cr_y_upper)], ...
    color_yellow, 'EdgeColor', 'none', 'FaceAlpha', 0.1);

xline(200, '--k', 'LineWidth', 2.5);
text(200, 9, 'Booster', 'HorizontalAlignment', 'center', 'FontName', 'Times New Roman', 'FontSize', fontsize3-2);

set(gca, 'FontName', 'Times New Roman', 'FontSize', fontsize3);
xlim([1, 400]);
xticks([1, 100, 200, 300, 400]);
xticklabels({'1','100','200(1)','100','200'});
ylim([2, 10]);
yticks([3,6,9,12]);

legend('Critical', 'Box', 'off', 'FontName', 'Times New Roman', 'FontSize', fontsize3, 'Location', 'northeast');
text(axB, abcd_offset_B, 1, {'B'}, 'Units', 'normalized', 'FontSize', fontsize3, 'FontWeight', 'bold', ...
    'HorizontalAlignment', 'left', 'VerticalAlignment', 'top', 'FontName', 'Times New Roman');
box on;

%% ========= C middle non‑critical ax2+ax8 =========
axC = axes('Position', posC); axes(axC); hold on;
label_offset_C = -0.08;
abcd_offset_C = -0.2;

plot(x2, staylength_hos_2nd_mo_m_mean, 'LineWidth', linesize, 'Color', color_blue, 'LineStyle', '-');
patch([x2, fliplr(x2)], [staylength_hos_2nd_mo_m_lower, fliplr(staylength_hos_2nd_mo_m_upper)], ...
    color_blue, 'EdgeColor', 'none', 'FaceAlpha', 0.1);

plot(x3, staylength_hos_3rd_mo_m_mean, 'LineWidth', linesize, 'Color', color_blue, 'LineStyle', '-');
patch([x3, fliplr(x3)], [staylength_hos_3rd_mo_m_lower, fliplr(staylength_hos_3rd_mo_m_upper)], ...
    color_blue, 'EdgeColor', 'none', 'FaceAlpha', 0.1);

xline(200, '--k', 'LineWidth', 2.5);
text(200, 12, 'Booster', 'HorizontalAlignment', 'center', 'FontName', 'Times New Roman', 'FontSize', fontsize3-2);

ylabel({'LOS for'; 'hospitalization aged 50‑79'}, 'Units', 'normalized', ...
    'Position', [label_offset_C, 0.5, 0], 'FontName', 'Times New Roman', 'FontSize', fontsize3);
set(gca, 'FontName', 'Times New Roman', 'FontSize', fontsize3);
xlim([1, 400]);
xticks([1, 100, 200, 300, 400]);
xticklabels({'1','100','200(1)','100','200'});
ylim([3, 13]);
yticks([4, 8, 12]);

% legend('2‑dose', '3‑dose', 'Box', 'off', 'FontName', 'Times New Roman', 'FontSize', fontsize3, 'Location', 'northeast');
text(axC, abcd_offset_C, 1, {'C'}, 'Units', 'normalized', 'FontSize', fontsize3, 'FontWeight', 'bold', ...
    'HorizontalAlignment', 'left', 'VerticalAlignment', 'top', 'FontName', 'Times New Roman');
box on;

%% ========= D middle critical ax5+ax11 =========
axD = axes('Position', posD); axes(axD); hold on;
label_offset_D = -0.08;
abcd_offset_D = -0.2;

plot(x2, staylength_hos_2nd_cr_m_mean, 'LineWidth', linesize, 'Color', color_blue, 'LineStyle', '-');
patch([x2, fliplr(x2)], [staylength_hos_2nd_cr_m_lower, fliplr(staylength_hos_2nd_cr_m_upper)], ...
    color_blue, 'EdgeColor', 'none', 'FaceAlpha', 0.1);

plot(x3, staylength_hos_3rd_cr_m_mean, 'LineWidth', linesize, 'Color', color_blue, 'LineStyle', '-');
patch([x3, fliplr(x3)], [staylength_hos_3rd_cr_m_lower, fliplr(staylength_hos_3rd_cr_m_upper)], ...
    color_blue, 'EdgeColor', 'none', 'FaceAlpha', 0.1);

xline(200, '--k', 'LineWidth', 2.5);
text(200, 12, 'Booster', 'HorizontalAlignment', 'center', 'FontName', 'Times New Roman', 'FontSize', fontsize3-2);

set(gca, 'FontName', 'Times New Roman', 'FontSize', fontsize3);
xlim([1, 400]);
xticks([1, 100, 200, 300, 400]);
xticklabels({'1','100','200(1)','100','200'});
ylim([3, 13]);
yticks([4, 8, 12]);

% legend('2‑dose', '3‑dose', 'Box', 'off', 'FontName', 'Times New Roman', 'FontSize', fontsize3, 'Location', 'northeast');
text(axD, abcd_offset_D, 1, {'D'}, 'Units', 'normalized', 'FontSize', fontsize3, 'FontWeight', 'bold', ...
    'HorizontalAlignment', 'left', 'VerticalAlignment', 'top', 'FontName', 'Times New Roman');
box on;

%% ========= E elderly non‑critical ax3+ax9 =========
axE = axes('Position', posE); axes(axE); hold on;
label_offset_E = -0.08;
abcd_offset_E = -0.2;

plot(x2, staylength_hos_2nd_mo_e_mean, 'LineWidth', linesize, 'Color', color_red, 'LineStyle', '-');
patch([x2, fliplr(x2)], [staylength_hos_2nd_mo_e_lower, fliplr(staylength_hos_2nd_mo_e_upper)], ...
    color_red, 'EdgeColor', 'none', 'FaceAlpha', 0.1);

plot(x3, staylength_hos_3rd_mo_e_mean, 'LineWidth', linesize, 'Color', color_red, 'LineStyle', '-');
patch([x3, fliplr(x3)], [staylength_hos_3rd_mo_e_lower, fliplr(staylength_hos_3rd_mo_e_upper)], ...
    color_red, 'EdgeColor', 'none', 'FaceAlpha', 0.1);

xline(200, '--k', 'LineWidth', 2.5);
text(200, 19, 'Booster', 'HorizontalAlignment', 'center', 'FontName', 'Times New Roman', 'FontSize', fontsize3-2);

xlabel('Days since the 2nd and 3rd injection', 'FontName', 'Times New Roman', 'FontSize', fontsize3);
ylabel({'LOS for'; 'hospitalization aged \geq 80'}, 'Units', 'normalized', ...
    'Interpreter','tex','Position', [label_offset_E, 0.5, 0], ...
    'FontName', 'Times New Roman', 'FontSize', fontsize3);
set(gca, 'FontName', 'Times New Roman', 'FontSize', fontsize3);
xlim([1, 400]);
xticks([1, 100, 200, 300, 400]);
xticklabels({'1','100','200(1)','100','200'});
ylim([3, 20]);
yticks([5, 10, 15, 20]);

% legend('2‑dose', '3‑dose', 'Box', 'off', 'FontName', 'Times New Roman', 'FontSize', fontsize3, 'Location', 'northeast');
text(axE, abcd_offset_E, 1, {'E'}, 'Units', 'normalized', 'FontSize', fontsize3, 'FontWeight', 'bold', ...
    'HorizontalAlignment', 'left', 'VerticalAlignment', 'top', 'FontName', 'Times New Roman');
box on;

%% ========= F elderly critical ax6+ax12 =========
axF = axes('Position', posF); axes(axF); hold on;
label_offset_F = -0.08;
abcd_offset_F = -0.2;

plot(x2, staylength_hos_2nd_cr_e_mean, 'LineWidth', linesize, 'Color', color_red, 'LineStyle', '-');
patch([x2, fliplr(x2)], [staylength_hos_2nd_cr_e_lower, fliplr(staylength_hos_2nd_cr_e_upper)], ...
    color_red, 'EdgeColor', 'none', 'FaceAlpha', 0.1);

plot(x3, staylength_hos_3rd_cr_e_mean, 'LineWidth', linesize, 'Color', color_red, 'LineStyle', '-');
patch([x3, fliplr(x3)], [staylength_hos_3rd_cr_e_lower, fliplr(staylength_hos_3rd_cr_e_upper)], ...
    color_red, 'EdgeColor', 'none', 'FaceAlpha', 0.1);

xline(200, '--k', 'LineWidth', 2.5);
text(200, 19, 'Booster', 'HorizontalAlignment', 'center', 'FontName', 'Times New Roman', 'FontSize', fontsize3-2);

xlabel('Days since the 2nd and 3rd injection', 'FontName', 'Times New Roman', 'FontSize', fontsize3);
set(gca, 'FontName', 'Times New Roman', 'FontSize', fontsize3);
xlim([1, 400]);
xticks([1, 100, 200, 300, 400]);
xticklabels({'1','100','200(1)','100','200'});
ylim([3, 20]);
yticks([5, 10, 15, 20]);

% legend('2‑dose', '3‑dose', 'Box', 'off', 'FontName', 'Times New Roman', 'FontSize', fontsize3, 'Location', 'northeast');
text(axF, abcd_offset_F, 1, {'F'}, 'Units', 'normalized', 'FontSize', fontsize3, 'FontWeight', 'bold', ...
    'HorizontalAlignment', 'left', 'VerticalAlignment', 'top', 'FontName', 'Times New Roman');
box on;


savefig(fig5, 'Figure2_6sub_LOS_260829.fig');
exportgraphics(fig5, 'FFigure2_6sub_LOS_260829.png', ...
    'Resolution', 800, 'BackgroundColor', 'white');
fprintf('✅ Figure2_6sub_LOS_260829已保存\n');

