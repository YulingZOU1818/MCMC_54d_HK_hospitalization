
clear all

load hos_mo_y_all.mat
load hos_mo_m_all.mat
load hos_mo_e_all.mat

hos_mo_y_mean = mean(hos_mo_y_all,1);
hos_mo_m_mean = mean(hos_mo_m_all,1);
hos_mo_e_mean = mean(hos_mo_e_all,1);



load hos_cr_y_all.mat
load hos_cr_m_all.mat
load hos_cr_e_all.mat

hos_cr_y_mean = mean(hos_cr_y_all,1);
hos_cr_m_mean = mean(hos_cr_m_all,1);
hos_cr_e_mean = mean(hos_cr_e_all,1);

hos_y_total = hos_mo_y_mean + hos_cr_y_mean;
hos_m_total = hos_mo_m_mean + hos_cr_m_mean;
hos_e_total = hos_mo_e_mean + hos_cr_e_mean;


fig = figure('Position', [100, 50, 1900, 950], 'Units', 'pixels'); 
set(fig, 'DefaultAxesLooseInset', [0.1, 0.2, 0.05, 0.05]); 


% 子图位置参数（归一化单位，[左 下 宽 高]）
pos1 = [0.18, 0.58, 0.28, 0.39]; % 子图1（每十万人的总occupancy，分年龄层
pos2 = [0.56, 0.58, 0.28, 0.39]; % 子图2（每十万人的critical occupancy，分年龄层
pos3 = [0.18, 0.09, 0.28, 0.39]; % 子图3 （不同年龄层的住院总人数的占床比例
pos4 = [0.56, 0.09, 0.28, 0.39]; % 子图4 （不同年龄层的critical住院的占床比例


% 统一位置参数（保证ABCD和Y轴标签对齐）
label_offset = -0.12; % Y轴标签偏移（相对于坐标轴）
label_offset1 = -0.14; % Y轴标签偏移（相对于坐标轴）
abcd_offset = -0.24;
fontsize = 23;


 Sc_y = 40.477 ;     Sc_m = 30.315;     Sc_e = 3.934;     Sc = 74.726; 

% 年轻人： 404.77万    40.477十万     54.17%
% 中年人： 303.15万    30.315十万     40.57%
% 老年人： 39.34万     3.934 十万     5.26%
 %人口总数 747.26万

T  = datetime('2021-02-22','Format','dd-MM-yyyy')+caldays(0:800);
day1= datetime('2022-01-01','Format','dd-MM-yyyy')+caldays(0:400);


ax1 = axes('Position', pos1); 
axes(ax1)

occupancy_y_total = hos_y_total/Sc_y;
occupancy_m_total = hos_m_total/Sc_m;
occupancy_e_total = hos_y_total/Sc_e;
occupancy_total   = (hos_y_total+hos_m_total+hos_y_total)/Sc;

plot(T,occupancy_y_total,'LineWidth',2,'Color',[1 0.7882 0.0471])
hold on
plot(T,occupancy_m_total,'LineWidth',2,'Color',[0.3804 0.6039 0.9647])
hold on
plot(T,occupancy_e_total,'LineWidth',2,'Color',[0.9255 0.1686 0.1412])
hold on
plot(T,occupancy_total,  'LineWidth',2,'Color',[0 0 0])
hold on


%4月21到10月31日
xlim([day1(111),day1(304)]);
ylim([0,350])

ylabel({'Total occupancy per';'10^5 age‑specific individuals'},'Interpreter','tex','FontSize',fontsize,...,
    'Units','normalized','Position',[label_offset,0.5,0],'FontName','Times New Roman');
% xlabel('Date (2022)')
legend('aged 0-49 years','aged 50-79 years','aged \geq 80 years',...,
    'overall population','FontSize',fontsize,'FontName','Times New Roman','box','off') 
xticks([day1(152) day1(213) day1(274)]);
 set(gca,'xticklabel',{'Jun','Aug','Oct'},...,
     'FontSize',fontsize,'FontName','Times New Roman');
    set(gca,'FontSize',fontsize,'FontName','Times New Roman')

yticks([0,100,200,300]);
yticklabels({'0','100','200','300'});
% text(0.15, 1.07, '\times10^{3}','Units','normalized', ...
%      'HorizontalAlignment','right','VerticalAlignment','middle', ...
%      'FontSize',fontsize, 'FontName','Times New Roman');

text(abcd_offset,1,{'A'},'Units','normalized','FontSize',fontsize,'FontWeight','bold','FontName','Times New Roman',...,
    'HorizontalAlignment','center','VerticalAlignment','top');
box on 

ax2 = axes('Position', pos2); 
axes(ax2)

occupancy_y_critcial = hos_cr_y_mean/Sc_y;
occupancy_m_critcial = hos_cr_m_mean/Sc_m;
occupancy_e_critcial = hos_cr_e_mean/Sc_e;
occupancy_critcial   = (hos_cr_y_mean + hos_cr_m_mean + hos_cr_e_mean)/Sc;

plot(T,occupancy_y_critcial,'LineWidth',2,'Color',[1 0.7882 0.0471])
hold on
plot(T,occupancy_m_critcial,'LineWidth',2,'Color',[0.3804 0.6039 0.9647])
hold on
plot(T,occupancy_e_critcial,'LineWidth',2,'Color',[0.9255 0.1686 0.1412])
hold on
plot(T,occupancy_critcial,  'LineWidth',2,'Color',[0 0 0])
hold on


%4月21到10月31日
xlim([day1(111),day1(304)]);
ylim([0,50])
y_range = ylim();


ylabel({'Critical occupancy per';'10^5 age‑specific individuals'},'Interpreter','tex','FontSize',fontsize,...,
    'Units','normalized','Position',[label_offset,0.5,0],'FontName','Times New Roman');
% xlabel('Date (2022)')
legend('aged 0-49 years','aged 50-79 years','aged \geq 80 years',...,
    'overall population','FontSize',fontsize,'FontName','Times New Roman','box','off') 
xticks([day1(152) day1(213) day1(274)]);
 set(gca,'xticklabel',{'Jun','Aug','Oct'},...,
     'FontSize',fontsize,'FontName','Times New Roman');
    set(gca,'FontSize',fontsize,'FontName','Times New Roman')

yticks([0,10,20,30,40,50]);
yticklabels({'0','10','20','30','40','50'});

text(abcd_offset,1,{'B'},'Units','normalized','FontSize',fontsize,'FontWeight','bold','FontName','Times New Roman',...,
    'HorizontalAlignment','center','VerticalAlignment','top','FontName','Times New Roman');
box on 



current_hospital=xlsread('实际数据V1_260409.xlsx', 'Sheet1', 'F3:Q307');
current_hospital_young_total = current_hospital(:,9);
current_hospital_middle_aged_total = current_hospital(:,10);
current_hospital_elderly_total = current_hospital(:,11);
current_hospital_total_total = current_hospital(:,12);

current_hospital_young_critical = current_hospital(:,5);
current_hospital_middle_aged_critical = current_hospital(:,6);
current_hospital_elderly_critical = current_hospital(:,7);
current_hospital_total_critical = current_hospital(:,8);



ax3 = axes('Position', pos3); 
axes(ax3)

proportion_y_total = hos_y_total./(hos_y_total + hos_m_total + hos_e_total);
proportion_m_total = hos_m_total./(hos_y_total + hos_m_total + hos_e_total);
proportion_e_total = hos_e_total./(hos_y_total + hos_m_total + hos_e_total);


plot(T,proportion_y_total,'LineWidth',2,'Color',[1 0.7882 0.0471])
hold on
plot(T,proportion_m_total,'LineWidth',2,'Color',[0.3804 0.6039 0.9647])
hold on
plot(T,proportion_e_total,'LineWidth',2,'Color',[0.9255 0.1686 0.1412])
hold on

% T0 = datetime('2022-03-31','Format','dd-MM-yyyy')+caldays(0:304);
% ob_proportion_y_total = current_hospital_young_total./current_hospital_total_total;
% ob_proportion_m_total = current_hospital_middle_aged_total./current_hospital_total_total;
% ob_proportion_e_total = current_hospital_elderly_total./current_hospital_total_total;
% 
% plot(T0,ob_proportion_y_total,'k.','MarkerSize',8,'Color',[1 0.7882 0.0471]);
% hold on
% plot(T0,ob_proportion_m_total,'k.','MarkerSize',8,'Color',[0.3804 0.6039 0.9647])
% hold on
% plot(T0,ob_proportion_e_total,'k.','MarkerSize',8,'Color',[0.9255 0.1686 0.1412])
% hold on

%4月21到10月31日
xlim([day1(111),day1(304)]);
ylim([0,1])

ylabel({'Age distributions';'of total occupancy'},'Interpreter','tex','FontSize',fontsize,...,
    'Units','normalized','Position',[label_offset1,0.5,0],'FontName','Times New Roman');
xlabel('Date (2022)')
legend('aged 0-49 years','aged 50-79 years','aged \geq 80 years',...,
    'FontSize',fontsize,'FontName','Times New Roman','box','off') 
xticks([day1(152) day1(213) day1(274)]);
 set(gca,'xticklabel',{'Jun','Aug','Oct'},...,
     'FontSize',fontsize,'FontName','Times New Roman');
    set(gca,'FontSize',fontsize,'FontName','Times New Roman')

yticks([0,0.2,0.4,0.6,0.8,1]);
yticklabels({'0','20%','40%','60%','80%','100%'});
% text(0.15, 1.07, '\times10^{3}','Units','normalized', ...
%      'HorizontalAlignment','right','VerticalAlignment','middle', ...
%      'FontSize',fontsize, 'FontName','Times New Roman');

text(abcd_offset,1,{'C'},'Units','normalized','FontSize',fontsize,'FontWeight','bold','FontName','Times New Roman',...,
    'HorizontalAlignment','center','VerticalAlignment','top');
box on 




ax4 = axes('Position', pos4); 
axes(ax4)

proportion_y_critical = hos_cr_y_mean./(hos_cr_y_mean + hos_cr_m_mean + hos_cr_e_mean);
proportion_m_critical = hos_cr_m_mean./(hos_cr_y_mean + hos_cr_m_mean + hos_cr_e_mean);
proportion_e_critical = hos_cr_e_mean./(hos_cr_y_mean + hos_cr_m_mean + hos_cr_e_mean);


plot(T,proportion_y_critical,'LineWidth',2,'Color',[1 0.7882 0.0471])
hold on
plot(T,proportion_m_critical,'LineWidth',2,'Color',[0.3804 0.6039 0.9647])
hold on
plot(T,proportion_e_critical,'LineWidth',2,'Color',[0.9255 0.1686 0.1412])
hold on

% T0 = datetime('2022-03-31','Format','dd-MM-yyyy')+caldays(0:304);
% ob_proportion_y_critical = current_hospital_young_critical./current_hospital_total_critical;
% ob_proportion_m_critical = current_hospital_middle_aged_critical./current_hospital_total_critical;
% ob_proportion_e_critical = current_hospital_elderly_critical./current_hospital_total_critical;
% 
% plot(T0,ob_proportion_y_critical,'k.','MarkerSize',8,'Color',[1 0.7882 0.0471])
% hold on
% plot(T0,ob_proportion_m_critical,'k.','MarkerSize',8,'Color',[0.3804 0.6039 0.9647])
% hold on
% plot(T0,ob_proportion_e_critical,'k.','MarkerSize',8,'Color',[0.9255 0.1686 0.1412])
% hold on


%4月21到10月31日
xlim([day1(111),day1(304)]);
ylim([0,1])

ylabel({'Age distributions';'of critical occupancy'},'Interpreter','tex','FontSize',fontsize,...,
    'Units','normalized','Position',[label_offset1,0.5,0],'FontName','Times New Roman');
xlabel('Date (2022)')
legend('aged 0-49 years','aged 50-79 years','aged \geq 80 years',...,
    'FontSize',fontsize,'FontName','Times New Roman','box','off') 
xticks([day1(152) day1(213) day1(274)]);
 set(gca,'xticklabel',{'Jun','Aug','Oct'},...,
     'FontSize',fontsize,'FontName','Times New Roman');
    set(gca,'FontSize',fontsize,'FontName','Times New Roman')

yticks([0,0.2,0.4,0.6,0.8,1]);
yticklabels({'0','20%','40%','60%','80%','100%'});
% text(0.15, 1.07, '\times10^{3}','Units','normalized', ...
%      'HorizontalAlignment','right','VerticalAlignment','middle', ...
%      'FontSize',fontsize, 'FontName','Times New Roman');

text(abcd_offset,1,{'D'},'Units','normalized','FontSize',fontsize,'FontWeight','bold','FontName','Times New Roman',...,
    'HorizontalAlignment','center','VerticalAlignment','top');
box on 

savefig(fig, 'occupancy_rate_260728.fig');
exportgraphics(fig, 'occupancy_rate_260728.png','Resolution', 800, 'BackgroundColor', 'white');
fprintf('✅ occupancy_rate_260728已保存\n');