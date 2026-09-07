function [para]=initial_parameter_54d()

   rou = 0.3573e-4;
   ggg = 50.75;

%% 给定一些已知参数的固定值：
  
%da1代表最小时间单位：1天
       da1=1; da2=1; da3=1;    
    para.da1=1;    para.da2=1;     para.da3=1;  
%  "para." 表示结构体para的一个字段（field）其值为变量da1的值，表示一种参数集合
%   para是一个结构体（struct），通过点符号（.）动态添加字段，para.da1表示结构体中名为da1的字段
    dt = 1;
    para.dt=dt;
    C=16.876;  %平均每日接触人数
    para.C=C;
    M=1;       %mobility rate
    para.M=M;
    W=1;       %weather factor
    para.W=W;
    %疫苗覆盖率
    pro1=1;            pro2=0.95;          pro3=0.7;     
    para.pro1=pro1;    para.pro2=pro2;     para.pro3=pro3;
    %疫苗注射间隔
    TT = 800;% %study period
    para.TT=TT;
    t=1:801;
    a1max = 30;          a2max = 200;  a3max = 200;   a4max = TT-a1max-a2max-a3max;
    para.a1max=a1max;    para.a2max=a2max;
    para.a3max=a3max;    para.a4max=a4max;
    Nt = para.TT/para.dt;
    
      %BA.2的transmisson parameter 实际的还要乘以人口总数，在代码中以万为单位，因为matlab只能估算小数点后四位，在文本中应该是beta000_文本/N=beta000)
    para.rou=rou;
    beta00 = C*M*W*rou; 
    para.beta00=para.C*para.M*para.W*para.rou;
   
    beta01 = beta00;            beta02 = beta00;           beta03 = beta00;
    para.beta01=beta01;         para.beta02=beta02;        para.beta03=beta03;
    
    rou_B = rou*1.45;   
    para.rou_B=rou_B;

    beta00_B = C*M*W*rou_B; 
    para.beta00_B=para.C*para.M*para.W*para.rou_B;

    beta01_B = beta00_B;        beta02_B = beta00_B;       beta03_B = beta00_B;
    para.beta01_B=beta01_B;     para.beta02_B=beta02_B;    para.beta03_B=beta03_B;

    xx = 1:da1:a1max;
    para.xx=xx;

    yy = ones(1,30);
    para.yy=yy;
    
    xx2 = 1:da2:a2max;
    para.xx2=xx2;

    yy1 = (1-exp(-(log(50)/6)*(xx-1))).*exp(-log(2)/29*(xx-1));
    para.yy1 = yy1;

    yy2_BNT = (1-exp(-(log(50)/6)*(xx2-1))).*exp(-log(2)/149*(xx2-1));
    para.yy2_BNT=yy2_BNT;

    yy2_Sinovac = (1-exp(-(log(50)/6)*(xx2-1))).*exp(-log(2)/149*(xx2-1));
    para.yy2_Sinovac=yy2_Sinovac;



    yy22= ones(1,200);
    yy222=zeros(1,200);

    xx3 = 1:da3:a3max;
    para.xx3=xx3;

    yy3_BNT = (1-exp(-(log(50)/6)*(xx3-1))).*exp(-log(5/3)/149*(xx3-1));
    para.yy3_BNT=yy3_BNT;
    yy3_Sinovac = (1-exp(-(log(50)/6)*(xx3-1))).*exp(-log(2.5)/149*(xx3-1));
    para.yy3_Sinovac=yy3_Sinovac;

    yy333=zeros(1,200);
    
 
   
   %定义疫苗对BA.2的保护力
    p2=0.566*0.1818*yy2_BNT+0.434*0.0554*yy2_Sinovac;
    para.p2=p2;

    p3=0.566*0.4981*yy3_BNT+0.434*0.4248*yy3_Sinovac;
    para.p3=p3;

    p2_mutation=0-0*yy2_BNT;
    para.p2_mutation=p2_mutation;

    p3_mutation=0.1962*yy3_BNT;  
    para.p3_mutation=p3_mutation;


    %改变疫苗政策之后的保护力
    p22=[p2(1,1:90) p3(1,1:110)];
    para.p22=p22;

    p33=[p3(1,111:200) zeros(1,110)];
    para.p33=p33;

    p22_mutation=[zeros(1,90) p3_mutation(1,1:110)];
    para.p22_mutation=p22_mutation;

    p33_mutation=[p3_mutation(1,111:200) zeros(1,110)];
    para.p33_mutation=p33_mutation;

    %改变之后的疫苗【平均】保护力(因为并不是所有人都会提前缩短interval)
    p2_change=0.9*p22+0.1*p2;
    para.p2_change=p2_change;

    p3_change=0.9*p33+0.1*p3;
    para.p3_change=p3_change;
    
    p2_mutation_change=0.9*p22_mutation+0.1*p2_mutation;
    para.p2_mutation_change=p2_mutation_change;

    p3_mutation_change=0.9*p33_mutation+0.1*p3_mutation;
    para.p3_mutation_change=p3_mutation_change;



    beta10 = C*M*W*rou*(0.5+0.5*yy); 
    para.beta10 = beta10;
    beta11 = beta10;   beta12 = beta10;   beta13 = beta10;
    para.beta11 = beta11;   para.beta12 = beta12;   para.beta13 = beta13;

    beta10_B = C*M*W*rou_B*(0.5+0.5*yy);
    para.beta10_B = beta10_B;
    beta11_B = beta10_B;   beta12_B = beta10_B;  beta13_B = beta10_B;
    para.beta11_B = beta11_B;  para.beta12_B = beta12_B;   para.beta13_B = beta13_B;
  
    beta20 = C*M*W*rou*(1-p2*pro2);
    para.beta20 = beta20;
    beta21 = beta20;   beta22 = beta20;   beta23 = beta20;
    para.beta21 = beta21;  para.beta22 = beta22;   para.beta23 = beta23;
    
    beta20_B = C*M*W*rou_B*(1-p2_mutation*pro2);
    para.beta20_B = beta20_B;
    beta21_B = beta20_B;   beta22_B = beta20_B;   beta23_B = beta20_B;
    para.beta21_B = beta21_B;  para.beta22_B = beta22_B;   para.beta23_B = beta23_B;
    
    beta30 = C*M*W*rou*(1-p3*pro3);
    para.beta30 = beta30;
    beta31 = beta30;   beta32 = beta30;   beta33 = beta30;
    para.beta31 = beta31;  para.beta32 = beta32;   para.beta33 = beta33;

    beta30_B = C*M*W*rou_B*(1-p3_mutation*pro3);
    para.beta30_B = beta30_B;
    beta31_B = beta30_B;  beta32_B = beta30_B; beta33_B = beta30_B;
    para.beta31_B = beta31_B;   para.beta32_B = beta32_B;    para.beta33_B = beta33_B;

    %incubation period
    delta0 = 1/3;   delta1 = 1/3;   delta2 = 1/3;  delta3 = 1/3;
    para.delta0 = delta0;    para.delta1 = delta1;
    para.delta2 = delta2;    para.delta3 = delta3;
   
      
    %康复率
    gamma0 = 1/8.9;    gamma1 = 1/2.7;   gamma2 = 1/2.7;  gamma3 = 1/2.7;
    para.gamma0 = gamma0;     para.gamma1 = gamma1;
    para.gamma2 = gamma2;     para.gamma3 = gamma3;

%定义疫苗的interval
    a1 = 1:da1:a1max;    a2 = 1:da2:a2max;    a3 = 1:da3:a3max; 
    para.a1 = a1;        para.a2 = a2;        para.a3 = a3;

    Na1 = length(para.a1);    Na2 = length(para.a2);    Na3 = length(para.a3);
    para.Na1 = Na1;           para.Na2 = Na2;           para.Na3 = Na3;


 %% 模型中要用到的其他流动数据

% 每天不同的mobility index 来自total_new_data.xlsx'
          load Mobility.mat
         % 每天不同的温度，来自total_new_data.xlsx，文件名weather，代码名WW
          load weather.mat
       
          para.Mobility = Mobility;
          para.WW = WW;

          %定义分段的温度影响因子函数  
          Weather=zeros(800,1);
          for day=1:1:800
              if WW(day,1)<26


          weather_f=ggg*10^(-4).*(WW(day,1)-5).*(WW(day,1)-20).*(WW(day,1)-26)+1;

              else 
                  weather_f=-exp(ggg*10^(-4)*128*(26-WW(day,1)))+2;
              end
              Weather(day,1)= weather_f;
          end


%0-49岁属于年轻人（young），50-79岁属于中老年人（middle-aged），80岁以上属于老年人（eldly）

load observed.mat;
load vaccine_1st_young.mat; 
load vaccine_1st_middle_aged.mat;
load vaccine_1st_eldly.mat;

para.vaccine_1st_young = vaccine_1st_young; 
para.vaccine_1st_middle_aged = vaccine_1st_middle_aged;
para.vaccine_1st_eldly = vaccine_1st_eldly;
para.observed = observed;



alpha_N_y  = 0.002;    alpha_N_m  = 0.01;     alpha_N_e  = 0.01;  
alpha_C_y  = 2e-4;    alpha_C_m  = 8e-4;     alpha_C_e  = 0.004;  
lambd_N0_y = 10;      lambd_N0_m = 10;        lambd_N0_e = 20;
lambd_C0_y = 20;      lambd_C0_m = 20;        lambd_C0_e = 20;


kappa_N1_y = 0;       kappa_N1_m = 0;     kappa_N1_e = 0; 
kappa_C1_y = 0;       kappa_C1_m = 0;     kappa_C1_e = 0;
lambd_N1_y = 0;         lambd_N1_m = 0;       lambd_N1_e = 0;
lambd_C1_y = 0;        lambd_C1_m = 0;      lambd_C1_e = 0;


kappa_N2_y = 0.65;      kappa_N2_m = 0.7;      kappa_N2_e = 0.75; 
kappa_C2_y = 0.75;      kappa_C2_m = 0.8;      kappa_C2_e = 0.85;
lambd_N2_y = 5;         lambd_N2_m = 5;        lambd_N2_e = 5;
lambd_C2_y = 10;        lambd_C2_m = 10;       lambd_C2_e = 10;


kappa_N3_y=0.85;       kappa_N3_m=0.85;     kappa_N3_e=0.9; 
kappa_C3_y=0.9;       kappa_C3_m=0.95;     kappa_C3_e=0.95;
lambd_N3_y=7;         lambd_N3_m=7;       lambd_N3_e=7;
lambd_C3_y=10;        lambd_C3_m=10;      lambd_C3_e=10;

ad_mo_y = 1;  ad_mo_m = 1; ad_mo_e = 1;
ad_cr_y = 1;  ad_cr_m = 1; ad_cr_e = 1;

% 假设一针的住院保护力衰减不分年龄组,因为时间只有30天，太短
% 该参数表示在第30天时保护力还剩多少
waning_rate_N1 = 0;
waning_rate_C1 = 0;

% 二三针要分年龄组，一共是2*3*2 = 12个 新增14个参数
% 该参数表示在第90天时保护力还剩多少
waning_rate_N2_y = 0.7; waning_rate_N2_m = 0.7; waning_rate_N2_e = 0.7;
waning_rate_C2_y = 0.7; waning_rate_C2_m = 0.7; waning_rate_C2_e = 0.7;

waning_rate_N3_y = 0.7; waning_rate_N3_m = 0.7; waning_rate_N3_e = 0.7;
waning_rate_C3_y = 0.7; waning_rate_C3_m = 0.7; waning_rate_C3_e = 0.7;


%% 需要估计的参数，一共有2*4*3*2=48个

para.parameter=[alpha_N_y, alpha_N_m, alpha_N_e, alpha_C_y, alpha_C_m, alpha_C_e, ...
lambd_N0_y, lambd_N0_m, lambd_N0_e, lambd_C0_y, lambd_C0_m, lambd_C0_e, ...
kappa_N2_y, kappa_N2_m, kappa_N2_e, kappa_C2_y, kappa_C2_m, kappa_C2_e, ...
lambd_N2_y, lambd_N2_m, lambd_N2_e, lambd_C2_y, lambd_C2_m, lambd_C2_e, ...
kappa_N3_y, kappa_N3_m, kappa_N3_e, kappa_C3_y, kappa_C3_m, kappa_C3_e, ...
lambd_N3_y, lambd_N3_m, lambd_N3_e, lambd_C3_y, lambd_C3_m, lambd_C3_e, ...
waning_rate_N2_y, waning_rate_N2_m, waning_rate_N2_e,... 
waning_rate_C2_y, waning_rate_C2_m, waning_rate_C2_e,...
waning_rate_N3_y, waning_rate_N3_m, waning_rate_N3_e,...
waning_rate_C3_y, waning_rate_C3_m, waning_rate_C3_e,...
ad_mo_y, ad_mo_m, ad_mo_e, ad_cr_y, ad_cr_m, ad_cr_e];



%% 模型输出的计算结果，用来与已知数据进行拟合


% para.y0=0.38*[delta0*(rE_y+rE_B_y)+delta1*(rE1_y+rE1_B_y+rE2_y+rE2_B_y+rE3_y+rE3_B_y),... 
% delta0*(rE_m+rE_B_m)+delta1*(rE1_m+rE1_B_m+rE2_m+rE2_B_m+rE3_m+rE3_B_m),...
% delta0*(rE_e+rE_B_e)+delta1*(rE1_e+rE1_B_e+rE2_e+rE3_B_e+rE3_e+rE3_B_e),...
% rHN_y+rHN1_y+rHN2_y+rHN3_y+rHN_B_y+rHN1_B_y+rHN2_B_y+rHN3_B_y,...
% rHN_m+rHN1_m+rHN2_m+rHN3_m+rHN_B_m+rHN1_B_m+rHN2_B_m+rHN3_B_m,...        
% rHN_e+rHN1_e+rHN2_e+rHN3_e+rHN_B_e+rHN1_B_e+rHN2_B_e+rHN3_B_e,...
%       rHC_y+rHC1_y+rHC2_y+rHC3_y+rHC_B_y+rHC1_B_y+rHC2_B_y+rHC3_B_y,...
%       rHC_m+rHC1_m+rHC2_m+rHC3_m+rHC_B_m+rHC1_B_m+rHC2_B_m+rHC3_B_m,...        
%       rHC_e+rHC1_e+rHC2_e+rHC3_e+rHC_B_e+rHC1_B_e+rHC2_B_e+rHC3_B_e];
% 
% para.y0(301,1)=0.0001;
%para.y0=[年轻人/中年人/老人感染人数，年轻人/中年人/老人当前轻症住院人数，
%年轻人/中年人/老人当前重症住院人数]一共9个output，从2022年3月31日开始

%关于感染者的打针数，没有相关数据支持,住院人数和打针的关系也未知

%delta0=delta1=delta2=delta3


%用住院人数预测f，用住院和出院人数两个数据预测miu，但每日新增出院人数有很多负数？？？


para.t=t;

para.startdate='22/02/2021';
para.firstcase='28/12/2021';
para.model=[];


end