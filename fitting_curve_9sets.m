clear all;
kappa_1st_mo_y = 0;  kappa_1st_mo_m = 0;  kappa_1st_mo_e = 0; 
kappa_1st_cr_y = 0;  kappa_1st_cr_m = 0;  kappa_1st_cr_e = 0;
lambda_1st_mo_y= 0;    lambda_1st_mo_m= 0;    lambda_1st_mo_e= 0;
lambda_1st_cr_y= 0;    lambda_1st_cr_m= 0;    lambda_1st_cr_e= 0;
omega_1st_mo = 0.5;
omega_1st_cr = 0.5;


%  load('D:\hospitalization_MCMC_project_20260829\result\20260831_001\PosteriorSamples_全样本_20260831_001_143331.mat');
% 
% n_draw = 500;
% x=1:1:200;
% n_time = x;
% idx = randperm(size(PosteriorSamples,1),n_draw);
% sample_selected = PosteriorSamples(idx,:);

load('D:\hospitalization_MCMC_project_20260829\vaccine_strategy_95CI_260831\S9_data\sample_selected.mat')
n_draw = 500;
x=1:1:200;




hos_mo_y_all = zeros(n_draw,801);
hos_mo_m_all = zeros(n_draw,801);
hos_mo_e_all = zeros(n_draw,801);
hos_cr_y_all = zeros(n_draw,801);
hos_cr_m_all = zeros(n_draw,801);
hos_cr_e_all = zeros(n_draw,801);
daily_out_y_all = zeros(n_draw,801);
daily_out_m_all = zeros(n_draw,801);
daily_out_e_all = zeros(n_draw,801);



tic
for k = 1:n_draw
    p_fit = sample_selected(k,:);
alpha_mo_y  = p_fit{1,1};  alpha_mo_m  = p_fit{1,2};  alpha_mo_e  = p_fit{1,3}; 
alpha_cr_y  = p_fit{1,4};  alpha_cr_m  = p_fit{1,5};  alpha_cr_e  = p_fit{1,6}; 
lambda_0_mo_y = p_fit{1,7};  lambda_0_mo_m = p_fit{1,8};  lambda_0_mo_e = p_fit{1,9};
lambda_0_cr_y = p_fit{1,10};  lambda_0_cr_m = p_fit{1,11};  lambda_0_cr_e = p_fit{1,12};

kappa_2nd_mo_y = p_fit{1,13};  kappa_2nd_mo_m = p_fit{1,14};  kappa_2nd_mo_e = p_fit{1,15};
kappa_2nd_cr_y =p_fit{1,16};  kappa_2nd_cr_m = p_fit{1,17};   kappa_2nd_cr_e = p_fit{1,18};
lambda_2nd_mo_y= p_fit{1,19};    lambda_2nd_mo_m= p_fit{1,20};    lambda_2nd_mo_e= p_fit{1,21};
lambda_2nd_cr_y= p_fit{1,22};    lambda_2nd_cr_m= p_fit{1,23};    lambda_2nd_cr_e= p_fit{1,24};

kappa_3rd_mo_y = p_fit{1,25};  kappa_3rd_mo_m = p_fit{1,26};  kappa_3rd_mo_e = p_fit{1,27}; 
kappa_3rd_cr_y = p_fit{1,28};  kappa_3rd_cr_m = p_fit{1,29};  kappa_3rd_cr_e = p_fit{1,30};
lambda_3rd_mo_y= p_fit{1,31};  lambda_3rd_mo_m = p_fit{1,32};    lambda_3rd_mo_e= p_fit{1,33};
lambda_3rd_cr_y= p_fit{1,34};  lambda_3rd_cr_m = p_fit{1,35};    lambda_3rd_cr_e= p_fit{1,36};

omega_2nd_mo_y = p_fit{1,37};    omega_2nd_mo_m = p_fit{1,38};   omega_2nd_mo_e = p_fit{1,39};
omega_2nd_cr_y = p_fit{1,40};    omega_2nd_cr_m = p_fit{1,41};   omega_2nd_cr_e = p_fit{1,42};
omega_3rd_mo_y = p_fit{1,43};    omega_3rd_mo_m = p_fit{1,44};   omega_3rd_mo_e = p_fit{1,45};
omega_3rd_cr_y = p_fit{1,46};    omega_3rd_cr_m = p_fit{1,47};   omega_3rd_cr_e = p_fit{1,48};
ad_mo_y = p_fit{1,49};     ad_mo_m = p_fit{1,50};   ad_mo_e = p_fit{1,51};
ad_cr_y = p_fit{1,52};     ad_cr_m = p_fit{1,53};   ad_cr_e = p_fit{1,54};

da1 = 1; da2 = da1;da3 = da1;    %da1代表最小时间单位：1天
dt = 1;
C=16.876;  %contact number
M=1;       %mobility rate
    W=1;       %weather factor
    pro1=1;    pro2=0.95;    pro3=0.7; 
    pro3_y = 0.7; 
    pro3_m = 0.7; 
    pro3_e = 0.7;


    TT = 800;% %study period

    a1max = 30;   a2max = 200;  a3max = 200;
    a4max = TT-a1max-a2max-a3max;
    
    Nt = TT/dt;

    rou = 0.3573e-4;   % BA.2的transmisson parameter 实际的还要×人口总数，在代码中以万为单位，因为matlab只能估算小数点后四位，在文本中应该是beta000_文本/N=beta000)
    % 这里总人数我们改成747.26
    beta00 = C*M*W*rou;  beta01 = C*M*W*rou;
    beta02 = C*M*W*rou;  beta03 = C*M*W*rou;
   
    rou_B = rou*1.45;   
    beta00_B = C*M*W*rou_B;  beta01_B = C*M*W*rou_B;
    beta02_B = C*M*W*rou_B;  beta03_B = C*M*W*rou_B;
  
   %incubation period
    delta0 = 1/3; delta1 = 1/3; delta2 = 1/3; delta3 = 1/3;
 
    %康复率
    gamma0 = 1/8.9;
    gamma1 = 1/2.7; gamma2 = 1/2.7; gamma3 = 1/2.7;


 %% 随时间衰减的疫苗保护力
    xx = 1:da1:a1max;
    yy = ones(1,30);
   

    % 假设boosting部分的函数在第7天达到峰值98% (1-1/50）*100%,住院保护力也不变
    xx2 = 1:da2:a2max;

    boosting_2 = 1-exp(-(log(50)/6)*(xx2-1));
    WaningFunction_inf_2_BNT = exp(-log(4)/89*(xx2-1));%保护力在第90天时还剩1/4
    waningFunction_inf_2_Sinovac = exp(-log(4)/89*(xx2-1));

    yy2_BNT = boosting_2.* WaningFunction_inf_2_BNT;
    yy2_Sinovac = boosting_2.*waningFunction_inf_2_Sinovac;



    xx3 = 1:da3:a3max;
    boosting_3 = 1-exp(-(log(50)/6)*(xx3-1));
    WaningFunction_inf_3_BNT = exp(-log(3)/89*(xx3-1));% 保护力在第90天时还剩1/3
    WaningFunction_inf_3_Sinovac = exp(-log(4)/89*(xx3-1)); %保护力在第90天时还剩1/4

    yy3_BNT = boosting_3.*WaningFunction_inf_3_BNT;
    yy3_Sinovac = boosting_3.*WaningFunction_inf_3_Sinovac;

   
   %定义疫苗对BA.2的保护力
    p2=0.566*0.1818*yy2_BNT+0.434*0.0554*yy2_Sinovac;
    p3=0.566*0.4981*yy3_BNT+0.434*0.4248*yy3_Sinovac;

    p2_mutation=0-0*yy2_BNT;
    p3_mutation=0.1962*yy3_BNT;  
   

    %改变疫苗政策之后的保护力
    p22=[p2(1,1:90) p3(1,1:110)];
    p33=[p3(1,111:200) zeros(1,110)];

    p22_mutation=[zeros(1,90) p3_mutation(1,1:110)];
    p33_mutation=[p3_mutation(1,111:200) zeros(1,110)];

    %改变之后的疫苗【平均】保护力(因为并不是所有人都会提前缩短interval)
    p2_change=0.9*p22+0.1*p2;
    p3_change=0.9*p33+0.1*p3;
    
    p2_mutation_change=0.9*p22_mutation+0.1*p2_mutation;
    p3_mutation_change=0.9*p33_mutation+0.1*p3_mutation;

    beta10 = C*M*W*rou*(0.5+0.5*yy);
    beta11 = beta10;  beta12 = beta10;  beta13 = beta10;
   
    beta10_B = C*M*W*rou_B*(0.5+0.5*yy);
    beta11_B = beta10_B;  beta12_B = beta10_B; beta13_B = beta10_B;
    
    beta20 = C*M*W*rou*(1-p2*pro2);
    beta21 = beta20;  beta22 = beta20;  beta23 = beta20;
    
    beta20_B = C*M*W*rou_B*(1-p2_mutation*pro2);
    beta21_B = beta20_B;  beta22_B = beta20_B;  beta23_B = beta20_B;
      
    beta30 = C*M*W*rou*(1-p3*pro3);
    beta31 = beta30;  beta32 = beta30; beta33 = beta30;

    beta30_y = C*M*W*rou*(1-p3*pro3_y);
    beta31_y = beta30_y;  beta32_y = beta30_y; beta33_y = beta30_y;

    beta30_m = C*M*W*rou*(1-p3*pro3_m);
    beta31_m = beta30_m;  beta32_m = beta30_m; beta33_m = beta30_m;

    beta30_e = C*M*W*rou*(1-p3*pro3_e);
    beta31_e = beta30_e;  beta32_e = beta30_e; beta33_e = beta30_e;

    beta30_B = C*M*W*rou_B*(1-p3_mutation*pro3);
    beta31_B = beta30_B;  beta32_B = beta30_B;  beta33_B = beta30_B;
    

 beta30_B_y = C*M*W*rou_B*(1-p3_mutation*pro3_y);
 beta31_B_y = beta30_B_y;  beta32_B_y = beta30_B_y;  beta33_B_y = beta30_B_y;

 beta30_B_m = C*M*W*rou_B*(1-p3_mutation*pro3_m);
 beta31_B_m = beta30_B_m;  beta32_B_m = beta30_B_m;  beta33_B_m = beta30_B_m;

 beta30_B_e = C*M*W*rou_B*(1-p3_mutation*pro3_e);
 beta31_B_e = beta30_B_e;  beta32_B_e = beta30_B_e;  beta33_B_e = beta30_B_e;


%% 定义打1针时候的感染概率和住院天数的极大值，分年龄层以及严重程度
    
    boosting_1 = 1-exp(-(log(50)/6)*(xx-1));
    WaningFunction_hos_N1 = exp(log(omega_1st_mo)*((xx-1)/29).^0.8);  %住院保护力在第30天还保留50%
    WaningFunction_hos_C1 = exp(log(omega_1st_cr)*((xx-1)/29).^0.8);
    
    yy1_hos_N1 = boosting_1.*WaningFunction_hos_N1;
    yy1_hos_C1 = boosting_1.*WaningFunction_hos_C1;

    Kappa_N1_y_F = kappa_1st_mo_y * yy1_hos_N1;
    Kappa_N1_m_F = kappa_1st_mo_m * yy1_hos_N1;
    Kappa_N1_e_F = kappa_1st_mo_e * yy1_hos_N1;
  
    Kappa_C1_y_F = kappa_1st_cr_y * yy1_hos_C1;
    Kappa_C1_m_F = kappa_1st_cr_m * yy1_hos_C1;
    Kappa_C1_e_F = kappa_1st_cr_e * yy1_hos_C1;

    Lambd_N1_y_F = -lambda_1st_mo_y * yy1_hos_N1 + lambda_0_mo_y;   
    Lambd_N1_m_F = -lambda_1st_mo_m * yy1_hos_N1 + lambda_0_mo_m;
    Lambd_N1_e_F = -lambda_1st_mo_e * yy1_hos_N1 + lambda_0_mo_e;
   
    Lambd_C1_y_F = -lambda_1st_cr_y * yy1_hos_C1 + lambda_0_cr_y;
    Lambd_C1_m_F = -lambda_1st_cr_m * yy1_hos_C1 + lambda_0_cr_m;
    Lambd_C1_e_F = -lambda_1st_cr_e * yy1_hos_C1 + lambda_0_cr_e;


%% 定义打2针时候的感染概率和住院天数的极大值，分年龄层以及严重程度
%住院情况均不考虑品牌，估算出来的结果就是人群的平均值
                              
    WaningFunction_hos_N2_y = exp(log(omega_2nd_mo_y)*((xx2-1)/89).^0.8);
    WaningFunction_hos_N2_m = exp(log(omega_2nd_mo_m)*((xx2-1)/89).^0.8);
    WaningFunction_hos_N2_e = exp(log(omega_2nd_mo_e)*((xx2-1)/89).^0.8);
    WaningFunction_hos_C2_y = exp(log(omega_2nd_cr_y)*((xx2-1)/89).^0.8);
    WaningFunction_hos_C2_m = exp(log(omega_2nd_cr_m)*((xx2-1)/89).^0.8);
    WaningFunction_hos_C2_e = exp(log(omega_2nd_cr_e)*((xx2-1)/89).^0.8);


    Kappa_N2_y_F = pro2*kappa_2nd_mo_y.* boosting_2.* WaningFunction_hos_N2_y;
    Kappa_N2_m_F = pro2*kappa_2nd_mo_m.* boosting_2.* WaningFunction_hos_N2_m;
    Kappa_N2_e_F = pro2*kappa_2nd_mo_e.* boosting_2.* WaningFunction_hos_N2_e;
    Kappa_C2_y_F = pro2*kappa_2nd_cr_y.* boosting_2.* WaningFunction_hos_C2_y;
    Kappa_C2_m_F = pro2*kappa_2nd_cr_m.* boosting_2.* WaningFunction_hos_C2_m;
    Kappa_C2_e_F = pro2*kappa_2nd_cr_e.* boosting_2.* WaningFunction_hos_C2_e;
    



    WaningFunction_LOS_N2_y = exp(log(ad_mo_y*omega_2nd_mo_y)*((xx2-1)/89).^0.8);
    WaningFunction_LOS_N2_m = exp(log(ad_mo_m*omega_2nd_mo_m)*((xx2-1)/89).^0.8);
    WaningFunction_LOS_N2_e = exp(log(ad_mo_e*omega_2nd_mo_e)*((xx2-1)/89).^0.8);
    WaningFunction_LOS_C2_y = exp(log(ad_cr_y*omega_2nd_cr_y)*((xx2-1)/89).^0.8);
    WaningFunction_LOS_C2_m = exp(log(ad_cr_m*omega_2nd_cr_m)*((xx2-1)/89).^0.8);
    WaningFunction_LOS_C2_e = exp(log(ad_cr_e*omega_2nd_cr_e)*((xx2-1)/89).^0.8);


    Lambd_N2_y_F = -pro2*lambda_2nd_mo_y.* boosting_2.* WaningFunction_LOS_N2_y+lambda_0_mo_y;
    Lambd_N2_m_F = -pro2*lambda_2nd_mo_m.* boosting_2.* WaningFunction_LOS_N2_m+lambda_0_mo_m;
    Lambd_N2_e_F = -pro2*lambda_2nd_mo_e.* boosting_2.* WaningFunction_LOS_N2_e+lambda_0_mo_e;
    Lambd_C2_y_F = -pro2*lambda_2nd_cr_y.* boosting_2.* WaningFunction_LOS_C2_y+lambda_0_cr_y;
    Lambd_C2_m_F = -pro2*lambda_2nd_cr_m.* boosting_2.* WaningFunction_LOS_C2_m+lambda_0_cr_m;
    Lambd_C2_e_F = -pro2*lambda_2nd_cr_e.* boosting_2.* WaningFunction_LOS_C2_e+lambda_0_cr_e;


%% 定义打3针时候的感染概率和住院天数的极大值，分年龄层以及严重程度
                           
    WaningFunction_hos_N3_y = exp(log(omega_3rd_mo_y)*((xx3-1)/89).^0.8);
    WaningFunction_hos_N3_m = exp(log(omega_3rd_mo_m)*((xx3-1)/89).^0.8);
    WaningFunction_hos_N3_e = exp(log(omega_3rd_mo_e)*((xx3-1)/89).^0.8);
    WaningFunction_hos_C3_y = exp(log(omega_3rd_cr_y)*((xx3-1)/89).^0.8);
    WaningFunction_hos_C3_m = exp(log(omega_3rd_cr_m)*((xx3-1)/89).^0.8);
    WaningFunction_hos_C3_e = exp(log(omega_3rd_cr_e)*((xx3-1)/89).^0.8);


     HP_N2_y_200 = Kappa_N2_y_F(1,200);
     HP_N2_m_200 = Kappa_N2_m_F(1,200);
     HP_N2_e_200 = Kappa_N2_e_F(1,200);
     HP_C2_y_200 = Kappa_C2_y_F(1,200);
     HP_C2_m_200 = Kappa_C2_m_F(1,200);
     HP_C2_e_200 = Kappa_C2_e_F(1,200);


% ========== 分别计算各组 B_init 【0‑1钳位】 ==========
% Non‑critical hospitalisation N
B_init_Ny = min( max( HP_N2_y_200 ./ kappa_3rd_mo_y , 0 ), 1 );
B_init_Nm = min( max( HP_N2_m_200 ./ kappa_3rd_mo_m , 0 ), 1 );
B_init_Ne = min( max( HP_N2_e_200 ./ kappa_3rd_mo_e , 0 ), 1 );

% Critical hospitalisation C
B_init_Cy = min( max( HP_C2_y_200 ./ kappa_3rd_cr_y , 0 ), 1 );
B_init_Cm = min( max( HP_C2_m_200 ./ kappa_3rd_cr_m , 0 ), 1 );
B_init_Ce = min( max( HP_C2_e_200 ./ kappa_3rd_cr_e , 0 ), 1 );



 % ========== 各组独立 boosting （xx3：第三针后天数向量） ==========
boosting_Ny = B_init_Ny + (1-B_init_Ny)*( 1-exp(-(log(50)/6)*(xx3-1)) );
boosting_Nm = B_init_Nm + (1-B_init_Nm)*( 1-exp(-(log(50)/6)*(xx3-1)) );
boosting_Ne = B_init_Ne + (1-B_init_Ne)*( 1-exp(-(log(50)/6)*(xx3-1)) );
boosting_Cy = B_init_Cy + (1-B_init_Cy)*( 1-exp(-(log(50)/6)*(xx3-1)) );
boosting_Cm = B_init_Cm + (1-B_init_Cm)*( 1-exp(-(log(50)/6)*(xx3-1)) );
boosting_Ce = B_init_Ce + (1-B_init_Ce)*( 1-exp(-(log(50)/6)*(xx3-1)) );


% ========== 总保护力，原有pro3_*、Waning函数全部保留不变 ==========
Kappa_N3_y_F = pro3_y*kappa_3rd_mo_y .* boosting_Ny .* WaningFunction_hos_N3_y;
Kappa_N3_m_F = pro3_m*kappa_3rd_mo_m .* boosting_Nm .* WaningFunction_hos_N3_m;
Kappa_N3_e_F = pro3_e*kappa_3rd_mo_e .* boosting_Ne .* WaningFunction_hos_N3_e;
Kappa_C3_y_F = pro3_y*kappa_3rd_cr_y .* boosting_Cy .* WaningFunction_hos_C3_y;
Kappa_C3_m_F = pro3_m*kappa_3rd_cr_m .* boosting_Cm .* WaningFunction_hos_C3_m;
Kappa_C3_e_F = pro3_e*kappa_3rd_cr_e .* boosting_Ce .* WaningFunction_hos_C3_e;



     LOS_N2_y_200 = Lambd_N2_y_F(1,200);
     LOS_N2_m_200 = Lambd_N2_m_F(1,200);
     LOS_N2_e_200 = Lambd_N2_e_F(1,200);
     LOS_C2_y_200 = Lambd_C2_y_F(1,200);
     LOS_C2_m_200 = Lambd_C2_m_F(1,200);
     LOS_C2_e_200 = Lambd_C2_e_F(1,200);

    WaningFunction_LOS_N3_y = exp(log(ad_mo_y*omega_3rd_mo_y)*((xx3-1)/89).^0.8);
    WaningFunction_LOS_N3_m = exp(log(ad_mo_m*omega_3rd_mo_m)*((xx3-1)/89).^0.8);
    WaningFunction_LOS_N3_e = exp(log(ad_mo_e*omega_3rd_mo_e)*((xx3-1)/89).^0.8);
    WaningFunction_LOS_C3_y = exp(log(ad_cr_y*omega_3rd_cr_y)*((xx3-1)/89).^0.8);
    WaningFunction_LOS_C3_m = exp(log(ad_cr_m*omega_3rd_cr_m)*((xx3-1)/89).^0.8);
    WaningFunction_LOS_C3_e = exp(log(ad_cr_m*omega_3rd_cr_e)*((xx3-1)/89).^0.8);



 Lambd_N3_y_F = -pro3_y*lambda_3rd_mo_y.* boosting_3.* WaningFunction_LOS_N3_y + LOS_N2_y_200;
 Lambd_N3_m_F = -pro3_m*lambda_3rd_mo_m.* boosting_3.* WaningFunction_LOS_N3_m + LOS_N2_m_200;
 Lambd_N3_e_F = -pro3_e*lambda_3rd_mo_e.* boosting_3.* WaningFunction_LOS_N3_e + LOS_N2_e_200;   
 Lambd_C3_y_F = -pro3_y*lambda_3rd_cr_y.* boosting_3.* WaningFunction_LOS_C3_y + LOS_C2_y_200;
 Lambd_C3_m_F = -pro3_m*lambda_3rd_cr_m.* boosting_3.* WaningFunction_LOS_C3_m + LOS_C2_m_200;
 Lambd_C3_e_F = -pro3_e*lambda_3rd_cr_e.* boosting_3.* WaningFunction_LOS_C3_e + LOS_C2_e_200;



% 改变策略以后的保护率

    Kappa_N22_y_F = [Kappa_N2_y_F(1,1:90),Kappa_N3_y_F(1,1:110)];
    Kappa_N22_m_F = [Kappa_N2_m_F(1,1:90),Kappa_N3_m_F(1,1:110)];
    Kappa_N22_e_F = [Kappa_N2_e_F(1,1:90),Kappa_N3_e_F(1,1:110)];

    Kappa_C22_y_F = [Kappa_C2_y_F(1,1:90),Kappa_C3_y_F(1,1:110)];
    Kappa_C22_m_F = [Kappa_C2_m_F(1,1:90),Kappa_C3_m_F(1,1:110)];
    Kappa_C22_e_F = [Kappa_C2_e_F(1,1:90),Kappa_C3_e_F(1,1:110)];

    Kappa_N33_y_F = [Kappa_N3_y_F(1,111:200),zeros(1,110)];
    Kappa_N33_m_F = [Kappa_N3_m_F(1,111:200),zeros(1,110)];
    Kappa_N33_e_F = [Kappa_N3_e_F(1,111:200),zeros(1,110)];
   
    Kappa_C33_y_F = [Kappa_C3_y_F(1,111:200),zeros(1,110)];
    Kappa_C33_m_F = [Kappa_C3_m_F(1,111:200),zeros(1,110)];
    Kappa_C33_e_F = [Kappa_C3_e_F(1,111:200),zeros(1,110)];

    Lambd_N22_y_F = [Lambd_N2_y_F(1,1:90),Lambd_N3_y_F(1,1:110)];
    Lambd_N22_m_F = [Lambd_N2_m_F(1,1:90),Lambd_N3_m_F(1,1:110)];
    Lambd_N22_e_F = [Lambd_N2_e_F(1,1:90),Lambd_N3_e_F(1,1:110)];

    Lambd_C22_y_F = [Lambd_C2_y_F(1,1:90),Lambd_C3_y_F(1,1:110)];
    Lambd_C22_m_F = [Lambd_C2_m_F(1,1:90),Lambd_C3_m_F(1,1:110)];
    Lambd_C22_e_F = [Lambd_C2_e_F(1,1:90),Lambd_C3_e_F(1,1:110)];  

    Lambd_N33_y_F = [Lambd_N3_y_F(1,111:200),lambda_0_mo_y*ones(1,110)];
    Lambd_N33_m_F = [Lambd_N3_m_F(1,111:200),lambda_0_mo_m*ones(1,110)];
    Lambd_N33_e_F = [Lambd_N3_e_F(1,111:200),lambda_0_mo_e*zeros(1,110)];

    Lambd_C33_y_F = [Lambd_C3_y_F(1,111:200),lambda_0_cr_y*zeros(1,110)];
    Lambd_C33_m_F = [Lambd_C3_m_F(1,111:200),lambda_0_cr_m*zeros(1,110)];
    Lambd_C33_e_F = [Lambd_C3_e_F(1,111:200),lambda_0_cr_e*zeros(1,110)];


% 平均保护力

    Kappa_N2_y_F_change = 0.9*Kappa_N22_y_F+0.1*Kappa_N2_y_F;
    Kappa_N2_m_F_change = 0.9*Kappa_N22_m_F+0.1*Kappa_N2_m_F;
    Kappa_N2_e_F_change = 0.9*Kappa_N22_e_F+0.1*Kappa_N2_e_F;
    
    Kappa_C2_y_F_change = 0.9*Kappa_C22_y_F+0.1*Kappa_C2_y_F;
    Kappa_C2_m_F_change = 0.9*Kappa_C22_m_F+0.1*Kappa_C2_m_F;
    Kappa_C2_e_F_change = 0.9*Kappa_C22_e_F+0.1*Kappa_C2_e_F;
   
    Kappa_N3_y_F_change = 0.9*Kappa_N33_y_F+0.1*Kappa_N3_y_F;
    Kappa_N3_m_F_change = 0.9*Kappa_N33_m_F+0.1*Kappa_N3_m_F;
    Kappa_N3_e_F_change = 0.9*Kappa_N33_e_F+0.1*Kappa_N3_e_F;
    
    Kappa_C3_y_F_change = 0.9*Kappa_C33_y_F+0.1*Kappa_C3_y_F;
    Kappa_C3_m_F_change = 0.9*Kappa_C33_m_F+0.1*Kappa_C3_m_F;
    Kappa_C3_e_F_change = 0.9*Kappa_C33_e_F+0.1*Kappa_C3_e_F;



    Lambd_N2_y_F_change = 0.9*Lambd_N22_y_F+0.1*Lambd_N2_y_F;
    Lambd_N2_m_F_change = 0.9*Lambd_N22_m_F+0.1*Lambd_N2_m_F;
    Lambd_N2_e_F_change = 0.9*Lambd_N22_e_F+0.1*Lambd_N2_e_F;

    Lambd_C2_y_F_change = 0.9*Lambd_C22_y_F+0.1*Lambd_C2_y_F;
    Lambd_C2_m_F_change = 0.9*Lambd_C22_m_F+0.1*Lambd_C2_m_F;
    Lambd_C2_e_F_change = 0.9*Lambd_C22_e_F+0.1*Lambd_C2_e_F;
   
    Lambd_N3_y_F_change = 0.9*Lambd_N33_y_F+0.1*Lambd_N3_y_F;
    Lambd_N3_m_F_change = 0.9*Lambd_N33_m_F+0.1*Lambd_N3_m_F;
    Lambd_N3_e_F_change = 0.9*Lambd_N33_e_F+0.1*Lambd_N3_e_F;
   
    Lambd_C3_y_F_change = 0.9*Lambd_C33_y_F+0.1*Lambd_C3_y_F;
    Lambd_C3_m_F_change = 0.9*Lambd_C33_m_F+0.1*Lambd_C3_m_F;
    Lambd_C3_e_F_change = 0.9*Lambd_C33_e_F+0.1*Lambd_C3_e_F;


  

%% 网络数据下载


    % 每天不同的mobility index      
    load Mobility.mat

         % 每天不同的温度
         % WW= xlsread('total_new_data.xlsx', 'Sheet1', 'H303:H1102');
             load weather.mat
             
          %定义分段的温度影响因子函数  
          Weather=zeros(800,1);
          for day=1:1:800
              if WW(day,1)<26
                  
                  ggg= 50.75;

          weather_f= ggg*10^(-4).*(WW(day,1)-5).*(WW(day,1)-20).*(WW(day,1)-26)+1;

              else 
                  weather_f=-exp(ggg*10^(-4)*128*(26-WW(day,1)))+2;
              end
              Weather(day,1)= weather_f;
          end

load vaccine_1st_young.mat; 
load vaccine_1st_middle_aged.mat;
load vaccine_1st_eldly.mat;

% load vaccine_injected_1st.mat

vaccine_1st = vaccine_1st_young + vaccine_1st_middle_aged + vaccine_1st_eldly;
    %% initial condition
    
    %定义疫苗的interval

    a1 = 1:da1:a1max;  a2 = 1:da2:a2max;  a3 = 1:da3:a3max;
        
    Na1 = length(a1);  Na2 = length(a2); Na3 = length(a3);
    
    Sc_y = 404.77;          Sc_m = 303.15;         Sc_e = 39.34;
    % 分别占比  54.17%       40.57%       5.26%
    Sc = 747.26; %人口总数，以万为单位

    %创立一个矩阵，记录每一天第一针的30个subgroup，初始状态都为0    
    
    V1c_y = zeros(1,Na1);     V1c_m = zeros(1,Na1);     V1c_e = zeros(1,Na1);
    V1c = zeros(1,Na1);      
    V2c_y = zeros(1,Na2);     V2c_m = zeros(1,Na2);     V2c_e = zeros(1,Na2);
    V2c = zeros(1,Na2);  
    V3c_y = zeros(1,Na3);     V3c_m = zeros(1,Na3);     V3c_e = zeros(1,Na3); 
    V3c = zeros(1,Na3);
    
    %创立矩阵记录E（BA.2）的subgroup，初始状态是全部为0

    Ec_y  = 0;                Ec_m  = 0;                Ec_e  = 0;
    Ec = 0;     
    E1c_y = zeros(1,Na1);     E1c_m = zeros(1,Na1);     E1c_e = zeros(1,Na1);
    E1c = zeros(1,Na1);    
    E2c_y = zeros(1,Na2);     E2c_m = zeros(1,Na2);     E2c_e = zeros(1,Na2);
    E2c = zeros(1,Na2);   
    E3c_y = zeros(1,Na3);     E3c_m = zeros(1,Na3);     E3c_e = zeros(1,Na3);
    E3c = zeros(1,Na3);

    %_B表示变种mutation的情况，下同

 Ec_B_y  = 0;              Ec_B_m  = 0;              Ec_B_e  = 0;
 Ec_B = 0;
 E1c_B_y = zeros(1,Na1);   E1c_B_m = zeros(1,Na1);   E1c_B_e = zeros(1,Na1);
 E1c_B = zeros(1,Na1); 
 E2c_B_y = zeros(1,Na2);   E2c_B_m = zeros(1,Na2);   E2c_B_e = zeros(1,Na2);
 E2c_B = zeros(1,Na2); 
 E3c_B_y = zeros(1,Na3);   E3c_B_m = zeros(1,Na3);   E3c_B_e = zeros(1,Na3);
 E3c_B = zeros(1,Na3);

     %创立矩阵记录I的subgroup，初始状态是全部为0
 
 Ic_y  = 0;                Ic_m  = 0;                Ic_e  = 0;
 Ic = 0;
 I1c_y = zeros(1,Na1);     I1c_m = zeros(1,Na1);     I1c_e = zeros(1,Na1);
 I1c = zeros(1,Na1);
 I2c_y = zeros(1,Na2);     I2c_m = zeros(1,Na2);     I2c_e = zeros(1,Na2);
 I2c = zeros(1,Na2);
 I3c_y = zeros(1,Na3);     I3c_m = zeros(1,Na3);     I3c_e = zeros(1,Na3);
 I3c = zeros(1,Na3); 

 Ic_B = 0;
 Ic_B_y  = 0;              Ic_B_m  = 0;              Ic_B_e  = 0;
 I1c_B = zeros(1,Na1);
 I1c_B_y = zeros(1,Na1);   I1c_B_m = zeros(1,Na1);   I1c_B_e = zeros(1,Na1);
 I2c_B = zeros(1,Na2);
 I2c_B_y = zeros(1,Na2);   I2c_B_m = zeros(1,Na2);   I2c_B_e = zeros(1,Na2);
 I3c_B = zeros(1,Na3);
 I3c_B_y = zeros(1,Na3);   I3c_B_m = zeros(1,Na3);   I3c_B_e = zeros(1,Na3);


 %创立矩阵记录H的subgroup，初始状态是全部为0
  
 HNc_y  = 0;               HNc_m  = 0;               HNc_e  = 0;
 HNc = 0;
 HN1c_y = zeros(1,Na1);    HN1c_m = zeros(1,Na1);    HN1c_e = zeros(1,Na1);
 HN1c = zeros(1,Na1);
 HN2c_y = zeros(1,Na2);    HN2c_m = zeros(1,Na2);    HN2c_e = zeros(1,Na2);
 HN2c = zeros(1,Na2);
 HN3c_y = zeros(1,Na3);    HN3c_m = zeros(1,Na3);    HN3c_e = zeros(1,Na3);
 HN3c = zeros(1,Na3); 

 HNc_B_y  = 0;             HNc_B_m = 0;              HNc_B_e  = 0;
 HNc_B = 0;
 HN1c_B_y = zeros(1,Na1);  HN1c_B_m = zeros(1,Na1);  HN1c_B_e = zeros(1,Na1);
 HN1c_B   = zeros(1,Na1);
 HN2c_B_y = zeros(1,Na2);  HN2c_B_m = zeros(1,Na2);  HN2c_B_e = zeros(1,Na2);
 HN2c_B   = zeros(1,Na2);
 HN3c_B_y = zeros(1,Na3);  HN3c_B_m = zeros(1,Na3);  HN3c_B_e = zeros(1,Na3);
 HN3c_B   = zeros(1,Na3);   
 
 HCc = 0;
 HCc_y  = 0;               HCc_m  = 0;               HCc_e  = 0;
 HC1c = zeros(1,Na1);
 HC1c_y = zeros(1,Na1);    HC1c_m = zeros(1,Na1);    HC1c_e = zeros(1,Na1);
 HC2c = zeros(1,Na2);
 HC2c_y = zeros(1,Na2);    HC2c_m = zeros(1,Na2);    HC2c_e = zeros(1,Na2);
 HC3c = zeros(1,Na3);
 HC3c_y = zeros(1,Na3);    HC3c_m = zeros(1,Na3);    HC3c_e = zeros(1,Na3);
    

 HCc_B = 0;
 HCc_B_y  = 0;             HCc_B_m  = 0;             HCc_B_e  = 0;
 HC1c_B = zeros(1,Na1);
 HC1c_B_y = zeros(1,Na1);  HC1c_B_m = zeros(1,Na1);  HC1c_B_e = zeros(1,Na1);
 HC2c_B = zeros(1,Na2);
 HC2c_B_y = zeros(1,Na2);  HC2c_B_m = zeros(1,Na2);  HC2c_B_e = zeros(1,Na2);
 HC3c_B = zeros(1,Na3);
 HC3c_B_y = zeros(1,Na3);  HC3c_B_m = zeros(1,Na3);  HC3c_B_e = zeros(1,Na3);

OUT_y = zeros(TT+1,1);
OUT_m = zeros(TT+1,1);
OUT_e = zeros(TT+1,1);
 %% 开始累计

    dt_record = 1;
    Nt_record = floor(Nt/dt_record)+1;

    rS_y = zeros(Nt_record,1); rS_m = zeros(Nt_record,1); rS_e = zeros(Nt_record,1);    
    rS = zeros(Nt_record,1);
    

    rE_y  = zeros(Nt_record,1);rE_m = zeros(Nt_record,1); rE_e  = zeros(Nt_record,1);
    rE  = zeros(Nt_record,1);
    rE1_y  = zeros(Nt_record,1);rE1_m = zeros(Nt_record,1); rE1_e  = zeros(Nt_record,1);
    rE1 = zeros(Nt_record,1);
    rE2_y  = zeros(Nt_record,1);rE2_m = zeros(Nt_record,1); rE2_e  = zeros(Nt_record,1);
    rE2 = zeros(Nt_record,1);
    rE3_y  = zeros(Nt_record,1);rE3_m = zeros(Nt_record,1); rE3_e  = zeros(Nt_record,1);
    rE3 = zeros(Nt_record,1);
    
    rE_B_y  = zeros(Nt_record,1);rE_B_m = zeros(Nt_record,1); rE_B_e  = zeros(Nt_record,1);
    rE_B  = zeros(Nt_record,1);
    rE1_B_y  = zeros(Nt_record,1);rE1_B_m = zeros(Nt_record,1); rE1_B_e  = zeros(Nt_record,1);
    rE1_B = zeros(Nt_record,1);
    rE2_B_y  = zeros(Nt_record,1);rE2_B_m = zeros(Nt_record,1); rE2B_e  = zeros(Nt_record,1);
    rE2_B = zeros(Nt_record,1);
    rE3_B_y  = zeros(Nt_record,1);rE3_B_m = zeros(Nt_record,1); rE3_B_e  = zeros(Nt_record,1);
    rE3_B = zeros(Nt_record,1);
    

    rV1_y = zeros(Nt_record,1); rV1_m = zeros(Nt_record,1); rV1_e = zeros(Nt_record,1);
    rV1 = zeros(Nt_record,1);
    rV2_y = zeros(Nt_record,1); rV2_m = zeros(Nt_record,1); rV2_e = zeros(Nt_record,1);
    rV2 = zeros(Nt_record,1);
    rV3_y = zeros(Nt_record,1); rV3_m = zeros(Nt_record,1); rV3_e = zeros(Nt_record,1);
    rV3 = zeros(Nt_record,1);


    rdV1_y = zeros(Nt_record,1);rdV1_m = zeros(Nt_record,1);rdV1_e = zeros(Nt_record,1);
    rdV1 = zeros(Nt_record,1);
    rdV2_y = zeros(Nt_record,1);rdV2_m = zeros(Nt_record,1);rdV2_e = zeros(Nt_record,1);
    rdV2 = zeros(Nt_record,1);
    rdV3_y = zeros(Nt_record,1);rdV3_m = zeros(Nt_record,1);rdV3_e = zeros(Nt_record,1);
    rdV3 = zeros(Nt_record,1);
    

    rI_y = zeros(Nt_record,1);rI_m = zeros(Nt_record,1);rI_e = zeros(Nt_record,1);
    rI = zeros(Nt_record,1);
    rI1_y = zeros(Nt_record,1);rI1_m = zeros(Nt_record,1);rI1_e = zeros(Nt_record,1);
    rI1 = zeros(Nt_record,1);
    rI2_y = zeros(Nt_record,1);rI2_m = zeros(Nt_record,1);rI2_e = zeros(Nt_record,1);
    rI2 = zeros(Nt_record,1);
    rI3_y = zeros(Nt_record,1);rI3_m = zeros(Nt_record,1);rI3_e = zeros(Nt_record,1);
    rI3 = zeros(Nt_record,1);

    rI_B_y = zeros(Nt_record,1);rI_B_m = zeros(Nt_record,1);rI_B_e = zeros(Nt_record,1);
    rI_B = zeros(Nt_record,1);
    rI1_B_y = zeros(Nt_record,1);rI1_B_m = zeros(Nt_record,1);rI1_B_e = zeros(Nt_record,1);
    rI1_B = zeros(Nt_record,1);
    rI2_B_y = zeros(Nt_record,1);rI2_B_m = zeros(Nt_record,1);rI2_B_e = zeros(Nt_record,1);
    rI2_B = zeros(Nt_record,1);
    rI3_B_y = zeros(Nt_record,1);rI3_B_m = zeros(Nt_record,1);rI3_B_e = zeros(Nt_record,1);
    rI3_B = zeros(Nt_record,1);


    rHN_y  = zeros(Nt_record,1);rHN_m  = zeros(Nt_record,1);rHN_e  = zeros(Nt_record,1);
    rHN  = zeros(Nt_record,1);
    rHN1_y  = zeros(Nt_record,1);rHN1_m  = zeros(Nt_record,1);rHN1_e  = zeros(Nt_record,1);
    rHN1 = zeros(Nt_record,1);
    rHN2_y  = zeros(Nt_record,1);rHN2_m  = zeros(Nt_record,1);rHN2_e  = zeros(Nt_record,1);
    rHN2 = zeros(Nt_record,1); 
    rHN3_y  = zeros(Nt_record,1);rHN3_m  = zeros(Nt_record,1);rHN3_e  = zeros(Nt_record,1);
    rHN3 = zeros(Nt_record,1);


    rHC_y  = zeros(Nt_record,1);rHC_m  = zeros(Nt_record,1);rHC_e  = zeros(Nt_record,1);
    rHC  = zeros(Nt_record,1);
    rHC1_y  = zeros(Nt_record,1);rHC1_m  = zeros(Nt_record,1);rHC1_e  = zeros(Nt_record,1);
    rHC1 = zeros(Nt_record,1);
    rHC2_y  = zeros(Nt_record,1);rHC2_m  = zeros(Nt_record,1);rHC2_e  = zeros(Nt_record,1);
    rHC2 = zeros(Nt_record,1);
    rHC3_y  = zeros(Nt_record,1);rHC3_m  = zeros(Nt_record,1);rHC3_e  = zeros(Nt_record,1);
    rHC3 = zeros(Nt_record,1);

    

    %累计加和不同状态的数量，得到每一天对应状态的总人数

 rS_y(1) = Sc_y;                    rS_m(1) = Sc_m;          rS_e(1) = Sc_e;
 rS(1) = Sc;
 

 rE_y(1)  = Ec_y;    rE_m(1)  = Ec_m;                 rE_e(1)  = Ec_e;
 rE(1)  = Ec;
 rE1_y(1) = sum(E1c_y)*da1;        rE1_m(1) = sum(E1c_m)*da1;       rE1_e(1) = sum(E1c_e)*da1;
 rE1(1) = sum(E1c)*da1;
 rE2_y(1) = sum(E2c_y)*da1;        rE2_m(1) = sum(E2c_m)*da1;       rE2_e(1) = sum(E2c_e)*da1; 
 rE2(1) = sum(E2c)*da2;    
 rE3_y(1) = sum(E3c_y)*da1;        rE3_m(1) = sum(E3c_m)*da1;       rE3_e(1) = sum(E3c_e)*da1;             
 rE3(1) = sum(E3c)*da3;
 

 rE_B_y(1)  = Ec_B_y;              rE_B_m(1)  = Ec_B_m;              rE_B_e(1)  = Ec_B_e;
 rE_B(1)  = Ec_B;
 rE1_B_y(1) = sum(E1c_B_y)*da1;    rE1_B_m(1) = sum(E1c_B_m)*da1;    rE1_B_e(1) = sum(E1c_B_e)*da1;
 rE1_B(1) = sum(E1c_B)*da1;
 rE2_B_y(1) = sum(E2c_B_y)*da2;    rE2_B_m(1) = sum(E2c_B_m)*da2;    rE2_B_e(1) = sum(E2c_B_e)*da2;
 rE2_B(1) = sum(E2c_B)*da2;
 rE3_B_y(1) = sum(E3c_B_y)*da3;    rE3_B_m(1) = sum(E3c_B_m)*da3;    rE3_B_e(1) = sum(E3c_B_e)*da3;
 rE3_B(1) = sum(E3c_B)*da3;

             
%定义如何计算每天的感染人数

rI_y(1) = Ic_y;          rI_m(1) = Ic_m;        rI_e(1) = Ic_e;
rI(1)   = Ic;
rI1_y(1) = sum(I1c_y)*da1;       rI1_m(1) = sum(I1c_m)*da1;      rI1_e(1) = sum(I1c_e)*da1;
rI1(1)   = sum(I1c)*da1;
rI2_y(1) = sum(I2c_y)*da2;       rI2_m(1) = sum(I2c_m)*da2;      rI2_e(1) = sum(I2c_e)*da2;
rI2(1)   = sum(I2c)*da2;
rI3_y(1) = sum(I3c_y)*da3;       rI3_m(1) = sum(I3c_m)*da3;      rI3_e(1) = sum(I3c_e)*da3;
rI3(1)   = sum(I3c)*da3;               
                            
                          
rI_B_y(1) = Ic_B_y;              rI_B_m(1) = Ic_B_m;             rI_B_e(1) = Ic_B_e;
rI_B(1) = Ic_B;
rI1_B_y(1) = sum(I1c_B_y)*da1;   rI1_B_m(1) = sum(I1c_B_m)*da1;  rI1_B_e(1) = sum(I1c_B_e)*da1;
rI1_B(1) = sum(I1c_B)*da1;
rI2_B_y(1) = sum(I2c_B_y)*da2;   rI2_B_m(1) = sum(I2c_B_m)*da2;  rI2_B_e(1) = sum(I2c_B_e)*da2;
rI2_B(1) = sum(I2c_B)*da2;
rI3_B_y(1) = sum(I3c_B_y)*da3;   rI3_B_m(1) = sum(I3c_B_m)*da3;  rI3_B_e(1) = sum(I3c_B_e)*da3;
rI3_B(1) = sum(I3c_B)*da3;                  
              
               
 rV1_y(1) = sum(V1c_y)*da1;        rV1_m(1) = sum(V1c_m)*da1;       rV1_e(1) = sum(V1c_e)*da1;
 rV1(1)   = sum(V1c)*da1;
 rV2_y(1) = sum(V2c_y)*da2;        rV2_m(1) = sum(V2c_m)*da2;       rV2_e(1) = sum(V2c_e)*da2;
 rV2(1)   = sum(V2c)*da2;
 rV3_y(1) = sum(V3c_y)*da3;        rV3_m(1) = sum(V3c_m)*da3;       rV3_e(1) = sum(V3c_e)*da3;             
 rV3(1)   = sum(V3c)*da3;               
               
                          
 %用TIS这个term来代替后文中较长的项目

 TIS = beta00*Ic + sum(I1c'*beta01)*da1 + sum(I2c'*beta02)*da2+ sum(I3c'*beta03)*da3;
TIS1 = beta10*Ic + sum(I1c'*beta11)*da1 + sum(I2c'*beta12)*da2+ sum(I3c'*beta13)*da3;
TIS2 = beta20*Ic + sum(I1c'*beta21)*da1 + sum(I2c'*beta22)*da2+ sum(I3c'*beta23)*da3;

% TIS3 = beta30*Ic + sum(I1c'*beta31)*da1 + sum(I2c'*beta32)*da2+ sum(I3c'*beta33)*da3;
TIS3 = (beta30_y*Ic_y+beta30_m*Ic_m+beta30_e*Ic_e)+..., 
sum(I1c_y'*beta31_y+I1c_m'*beta31_m+I1c_e'*beta31_e)*da1+...,
sum(I2c_y'*beta32_y+I2c_m'*beta32_m+I2c_e'*beta32_e)*da2+...,
sum(I3c_y'*beta33_y+I3c_m'*beta33_m+I3c_e'*beta33_e)*da3;


TIS_B  = beta00_B*Ic_B + sum(I1c_B'*beta01_B)*da1 + sum(I2c_B'*beta02_B)*da2 + sum(I3c_B'*beta03_B)*da3;
TIS1_B = beta10_B*Ic_B + sum(I1c_B'*beta11_B)*da1 + sum(I2c_B'*beta12_B)*da2 + sum(I3c_B'*beta13_B)*da3;
TIS2_B = beta20_B*Ic_B + sum(I1c_B'*beta21_B)*da1 + sum(I2c_B'*beta22_B)*da2 + sum(I3c_B'*beta23_B)*da3;            
% TIS3_B = beta30_B*Ic_B + sum(I1c_B'*beta31_B)*da1 + sum(I2c_B'*beta32_B)*da2 + sum(I3c_B'*beta33_B)*da3;

TIS3_B = (beta30_B_y*Ic_B_y + beta30_B_m*Ic_B_m + beta30_B_e*Ic_B_e) + ...,
    sum(I1c_B_y'*beta31_B_y+I1c_B_m'*beta31_B_m+I1c_B_e'*beta31_B_e)*da1 +...,
    sum(I2c_B_y'*beta32_B_y+I2c_B_m'*beta32_B_m+I2c_B_e'*beta32_B_e)*da2 +...,
    sum(I3c_B_y'*beta33_B_y+I3c_B_m'*beta33_B_m+I3c_B_e'*beta33_B_e)*da3;


   %定义每天注射第一针，第二针，第三针的人数
   inj_vac_y = vaccine_1st_young(1,1) ;
   inj_vac_m = vaccine_1st_middle_aged(1,1);
   inj_vac_e = vaccine_1st_eldly(1,1);
   inj_vac   = inj_vac_y + inj_vac_m + inj_vac_e;

   rdV1_y(1) = inj_vac_y;
   rdV1_m(1) = inj_vac_m;
   rdV1_e(1) = inj_vac_e;
   rdV1  (1) = inj_vac  ;

   rdV2_y(1) = V1c_y(Na1)*(1-TIS1(Na1)-TIS1_B(Na1));
   rdV2_m(1) = V1c_m(Na1)*(1-TIS1(Na1)-TIS1_B(Na1));
   rdV2_e(1) = V1c_e(Na1)*(1-TIS1(Na1)-TIS1_B(Na1));
   rdV2(1)   = V1c  (Na1)*(1-TIS1(Na1)-TIS1_B(Na1));

   rdV3_y(1) = V2c_y(Na2)*(1-TIS2(Na2)-TIS2_B(Na2));
   rdV3_m(1) = V2c_m(Na2)*(1-TIS2(Na2)-TIS2_B(Na2));
   rdV3_e(1) = V2c_e(Na2)*(1-TIS2(Na2)-TIS2_B(Na2)); 
   rdV3(1)   = V2c  (Na2)*(1-TIS2(Na2)-TIS2_B(Na2));            
               
 
%%%计算每天的住院人数
rHN_y(1)= HNc_y;                 rHN_m(1)= HNc_m;                rHN_e(1)= HNc_e;
rHN(1)= HNc;
rHN1_y(1) = sum(HN1c_y)*da1;     rHN1_m(1) = sum(HN1c_m)*da1;    rHN1_e(1) = sum(HN1c_e)*da1;
rHN1(1) = sum(HN1c)*da1;
rHN2_y(1) = sum(HN2c_y)*da2;     rHN2_m(1) = sum(HN2c_m)*da2;    rHN2_e(1) = sum(HN2c_e)*da2;
rHN2(1) = sum(HN2c)*da2;
rHN3_y(1) = sum(HN3c_y)*da3;     rHN3_m(1) = sum(HN3c_m)*da3;    rHN3_e(1) = sum(HN3c_e)*da3;
rHN3(1) = sum(HN3c)*da3;


% rHN_B_y(1)= HNc_B_y;             rHN_B_m(1)= HNc_B_m;             rHN_B_e(1)= HNc_B_e;
% rHN_B  (1)= HNc_B;
% rHN1_B_y(1) = sum(HN1c_B_y)*da1; rHN1_B_m(1) = sum(HN1c_B_m)*da1; rHN1_B_e(1) = sum(HN1c_B_e)*da1;
% rHN1_B  (1) = sum(HN1c_B)*da1;
% rHN2_B_y(1) = sum(HN2c_B_y)*da2; rHN2_B_m(1) = sum(HN2c_B_m)*da2; rHN2_B_e(1) = sum(HN2c_B_e)*da2;
% rHN2_B  (1) = sum(HN2c_B)*da2;
% rHN3_B_y(1) = sum(HN3c_B_y)*da3; rHN3_B_m(1) = sum(HN3c_B_m)*da3; rHN3_B_e(1) = sum(HN3c_B_e)*da3;           
% rHN3_B  (1) = sum(HN3c_B)*da3;       
               

rHC_y(1)= HCc_y;                  rHC_m(1)=HCc_m;                 rHC_e(1)=HCc_e;
rHC(1)=HCc;
rHC1_y(1) = sum(HC1c_y)*da1;     rHC1_m(1) = sum(HC1c_m)*da1;    rHC1_e(1) = sum(HC1c_e)*da1;
rHC1(1) = sum(HC1c)*da1;
rHC2_y(1) = sum(HC2c_y)*da2;      rHC2_m(1) = sum(HC2c_m)*da2;    rHC2_e(1) = sum(HC2c_e)*da2;
rHC2(1) = sum(HC2c)*da2;
rHC3_y(1) = sum(HC3c_y)*da3;     rHC3_m(1) = sum(HC3c_m)*da3;    rHC3_e(1) = sum(HC3c_e)*da3;
rHC3(1) = sum(HC3c)*da3;


rHC_B_y(1) = HCc_B_y;           rHC_B_m(1) = HCc_B_m;               rHC_B_e(1)=HCc_B_e;
rHC_B  (1) = HCc_B;
rHC1_B_y(1) = sum(HC1c_B_y)*da1; rHC1_B_m(1) = sum(HC1c_B_m)*da1;  rHC1_B_e(1) = sum(HC1c_B_e)*da1;
rHC1_B (1) = sum(HC1c_B)*da1;
rHC2_B_y(1) = sum(HC2c_B_y)*da2;  rHC2_B_m(1) = sum(HC2c_B_m)*da2;  rHC2_B_e(1) = sum(HC2c_B_e)*da2;
rHC2_B  (1) = sum(HC2c_B)*da2;
rHC3_B_y(1) = sum(HC3c_B_y)*da3; rHC3_B_m(1) = sum(HC3c_B_m)*da3;  rHC3_B_e(1) = sum(HC3c_B_e)*da3;
rHC3_B  (1) = sum(HC3c_B)*da3;              
               

 %%       External increase of infection
  special_inf_y = zeros(Nt,1);     special_inf_m = zeros(Nt,1);      special_inf_e = zeros(Nt,1);
  special_inf = special_inf_y + special_inf_m + special_inf_e;  
 
   special_inf_y(310) = 0.0001;     special_inf_y(450:end) = 0;
   special_inf_m(310) = 0;          special_inf_m(450:end) = 0;       
   special_inf_e(310) = 0;          special_inf_e(450:end) = 0;


   special_inf_B_y = zeros(Nt,1);   special_inf_B_m = zeros(Nt,1);    special_inf_B_e = zeros(Nt,1);   
   
   special_inf_B = special_inf_B_y + special_inf_B_m + special_inf_B_e;   
   special_inf_B_y(465) = 0.0020;    special_inf_B_y(600:end) = 0; 
   special_inf_B_m(465) = 0;    special_inf_B_m(600:end) = 0;
   special_inf_B_e(465) = 0;        special_inf_B_e(600:end) = 0;


    %% 387天后改变疫苗注射策略
        ii = 1;


         for i = 1:Nt
             if i > 387
                 p2=p2_change;
                 p3=p3_change;
                 p2_mutation=p2_mutation_change;
                 p3_mutation=p3_mutation_change;


    Kappa_N2_y_F = Kappa_N2_y_F_change;
    Kappa_N2_m_F = Kappa_N2_m_F_change;
    Kappa_N2_e_F = Kappa_N2_e_F_change;
    Kappa_C2_y_F = Kappa_C2_y_F_change;
    Kappa_C2_m_F = Kappa_C2_m_F_change;
    Kappa_C2_e_F = Kappa_C2_e_F_change;

    Kappa_N3_y_F = Kappa_N3_y_F_change;
    Kappa_N3_m_F = Kappa_N3_m_F_change;
    Kappa_N3_e_F = Kappa_N3_e_F_change;
    Kappa_C3_y_F = Kappa_C3_y_F_change;
    Kappa_C3_m_F = Kappa_C3_m_F_change;
    Kappa_C3_e_F = Kappa_C3_e_F_change;

    Lambd_N2_y_F = Lambd_N2_y_F_change;
    Lambd_N2_m_F = Lambd_N2_m_F_change;
    Lambd_N2_e_F = Lambd_N2_e_F_change;
    Lambd_C2_y_F = Lambd_C2_y_F_change;
    Lambd_C2_m_F = Lambd_C2_m_F_change;
    Lambd_C2_e_F = Lambd_C2_e_F_change;

    Lambd_N3_y_F = Lambd_N3_y_F_change;
    Lambd_N3_m_F = Lambd_N3_m_F_change;
    Lambd_N3_e_F = Lambd_N3_e_F_change;
    Lambd_C3_y_F = Lambd_C3_y_F_change;
    Lambd_C3_m_F = Lambd_C3_m_F_change;
    Lambd_C3_e_F = Lambd_C3_e_F_change;

    else

    p2=0.566*0.1694*yy2_BNT+0.434*0.0554*yy2_Sinovac;
    p3=0.566*0.4981*yy3_BNT+0.434*0.4248*yy3_Sinovac;

    p2_mutation=0-0*yy2_BNT;
    p3_mutation=0.1962*yy3_BNT;  
 

  
    Kappa_N2_y_F = pro2*kappa_2nd_mo_y.* boosting_2.* WaningFunction_hos_N2_y;
    Kappa_N2_m_F = pro2*kappa_2nd_mo_m.* boosting_2.* WaningFunction_hos_N2_m;
    Kappa_N2_e_F = pro2*kappa_2nd_mo_e.* boosting_2.* WaningFunction_hos_N2_e;
    Kappa_C2_y_F = pro2*kappa_2nd_cr_y.* boosting_2.* WaningFunction_hos_C2_y;
    Kappa_C2_m_F = pro2*kappa_2nd_cr_m.* boosting_2.* WaningFunction_hos_C2_m;
    Kappa_C2_e_F = pro2*kappa_2nd_cr_e.* boosting_2.* WaningFunction_hos_C2_e;
  

    Lambd_N2_y_F = -pro2*lambda_2nd_mo_y.* boosting_2.* WaningFunction_LOS_N2_y+lambda_0_mo_y;
    Lambd_N2_m_F = -pro2*lambda_2nd_mo_m.* boosting_2.* WaningFunction_LOS_N2_m+lambda_0_mo_m;
    Lambd_N2_e_F = -pro2*lambda_2nd_mo_e.* boosting_2.* WaningFunction_LOS_N2_e+lambda_0_mo_e;
    Lambd_C2_y_F = -pro2*lambda_2nd_cr_y.* boosting_2.* WaningFunction_LOS_C2_y+lambda_0_cr_y;
    Lambd_C2_m_F = -pro2*lambda_2nd_cr_m.* boosting_2.* WaningFunction_LOS_C2_m+lambda_0_cr_m;
    Lambd_C2_e_F = -pro2*lambda_2nd_cr_e.* boosting_2.* WaningFunction_LOS_C2_e+lambda_0_cr_e;


Kappa_N3_y_F = pro3_y*kappa_3rd_mo_y .* boosting_Ny .* WaningFunction_hos_N3_y;
Kappa_N3_m_F = pro3_m*kappa_3rd_mo_m .* boosting_Nm .* WaningFunction_hos_N3_m;
Kappa_N3_e_F = pro3_e*kappa_3rd_mo_e .* boosting_Ne .* WaningFunction_hos_N3_e;
Kappa_C3_y_F = pro3_y*kappa_3rd_cr_y .* boosting_Cy .* WaningFunction_hos_C3_y;
Kappa_C3_m_F = pro3_m*kappa_3rd_cr_m .* boosting_Cm .* WaningFunction_hos_C3_m;
Kappa_C3_e_F = pro3_e*kappa_3rd_cr_e .* boosting_Ce .* WaningFunction_hos_C3_e;


 Lambd_N3_y_F = -pro3_y*lambda_3rd_mo_y.* boosting_3.* WaningFunction_LOS_N3_y + LOS_N2_y_200;
 Lambd_N3_m_F = -pro3_m*lambda_3rd_mo_m.* boosting_3.* WaningFunction_LOS_N3_m + LOS_N2_m_200;
 Lambd_N3_e_F = -pro3_e*lambda_3rd_mo_e.* boosting_3.* WaningFunction_LOS_N3_e + LOS_N2_e_200;   
 Lambd_C3_y_F = -pro3_y*lambda_3rd_cr_y.* boosting_3.* WaningFunction_LOS_C3_y + LOS_C2_y_200;
 Lambd_C3_m_F = -pro3_m*lambda_3rd_cr_m.* boosting_3.* WaningFunction_LOS_C3_m + LOS_C2_m_200;
 Lambd_C3_e_F = -pro3_e*lambda_3rd_cr_e.* boosting_3.* WaningFunction_LOS_C3_e + LOS_C2_e_200;

             end
      
      WWW=Mobility.*Weather;

          
if i <= 301
    % 第1种情况
    M = 1;
    
elseif i > 301 && i < 465
    % 第2种情况：302 ~ 464
    M = WWW(i - 301, 1);
    beta_change_1;
    
else
    % 第3种情况：i >= 465  第465天是2022年6月1日
    M = WWW(i - 301, 1);
    beta_change_pro_change;
end
 %% SEIR model totally      
        % 1-dose vaccine
       
if i<=397
      inj_vac_y = vaccine_1st_young(i+1,1);  
      inj_vac_m = vaccine_1st_middle_aged(i+1,1); 
      inj_vac_e = vaccine_1st_eldly(i+1,1); 
      inj_vac   = inj_vac_y + inj_vac_m + inj_vac_e; 
else

    %第397天之后，假设每天的S群体中有1%的人注射第一剂疫苗    
      inj_vac_y = 0.01*Sc_y;        inj_vac_m = 0.01*Sc_m;      inj_vac_e = 0.01*Sc_e;
      inj_vac   = inj_vac_y + inj_vac_m + inj_vac_e; 
end


 % 0针
   TIS    = beta00  *Ic +   sum(I1c' * beta01)  *da1 + sum(I2c'*  beta02)*  da2 + sum(I3c'  *beta03)  *da3;
   TIS_B  = beta00_B*Ic_B + sum(I1c_B'*beta01_B)*da1 + sum(I2c_B'*beta02_B)*da2 + sum(I3c_B'*beta03_B)*da3;

   Sn_y = Sc_y + Sc_y*(-TIS-TIS_B)-inj_vac_y - special_inf_y(i);
   Sn_m = Sc_m + Sc_m*(-TIS-TIS_B)-inj_vac_m - special_inf_m(i);
   Sn_e = Sc_e + Sc_e*(-TIS-TIS_B)-inj_vac_e - special_inf_e(i);

   En_y = Sc_y*(TIS) + (1-delta0)*Ec_y + special_inf_y(i);
   En_m = Sc_m*(TIS) + (1-delta0)*Ec_m + special_inf_m(i);
   En_e = Sc_e*(TIS) + (1-delta0)*Ec_e + special_inf_e(i);

   En_B_y = Sc_y*(TIS_B) + (1-delta0)*Ec_B_y + special_inf_B_y(i);
   En_B_m = Sc_m*(TIS_B) + (1-delta0)*Ec_B_m + special_inf_B_m(i);
   En_B_e = Sc_e*(TIS_B) + (1-delta0)*Ec_B_e + special_inf_B_e(i);


  In_y = delta0*Ec_y + (1-gamma0)*Ic_y;
  In_m = delta0*Ec_m + (1-gamma0)*Ic_m;
  In_e = delta0*Ec_e + (1-gamma0)*Ic_e;

  In_B_y = delta0*Ec_B_y + (1-gamma0)*Ic_B_y;
  In_B_m = delta0*Ec_B_m + (1-gamma0)*Ic_B_m;
  In_B_e = delta0*Ec_B_e + (1-gamma0)*Ic_B_e;

  
  HNn_y = HNc_y + alpha_mo_y.*(Ic_y+Ic_B_y)-(1/lambda_0_mo_y).*HNc_y;
  HNn_m = HNc_m + alpha_mo_m.*(Ic_m+Ic_B_m)-(1/lambda_0_mo_m).*HNc_m;
  HNn_e = HNc_e + alpha_mo_e.*(Ic_e+Ic_B_e)-(1/lambda_0_mo_e).*HNc_e;

  HCn_y = HCc_y + alpha_cr_y.*(Ic_y+Ic_B_y)-(1/lambda_0_cr_y).*HCc_y;
  HCn_m = HCc_m + alpha_cr_m.*(Ic_m+Ic_B_m)-(1/lambda_0_cr_m).*HCc_m;
  HCn_e = HCc_e + alpha_cr_e.*(Ic_e+Ic_B_e)-(1/lambda_0_cr_e).*HCc_e;


  % 每日新增0针出院人数
  % 年轻人
  OUTN_y_0 = (1/lambda_0_mo_y).*HNc_y+(1/lambda_0_cr_y).*HCc_y;
  % 中年人
  OUTN_m_0 = (1/lambda_0_mo_m).*HNc_m+(1/lambda_0_cr_m).*HCc_m;
  % 老年人
  OUTN_e_0 = (1/lambda_0_mo_e).*HNc_e+(1/lambda_0_cr_e).*HCc_e;

        
% 1针疫苗
  TIS1 = beta10*Ic + sum(I1c'*beta11)*da1 + sum(I2c'*beta12)*da2+ sum(I3c'*beta13)*da3; 
  TIS1_B = beta10_B*Ic_B + sum(I1c_B'*beta11_B)*da1 + sum(I2c_B'*beta12_B)*da2 + sum(I3c_B'*beta13_B)*da3;

  V1n_y = [inj_vac_y V1c_y(1:(Na1-1)).*(1-TIS1(1:(Na1-1))-TIS1_B(1:(Na1-1)))];
  V1n_m = [inj_vac_m V1c_m(1:(Na1-1)).*(1-TIS1(1:(Na1-1))-TIS1_B(1:(Na1-1)))];
  V1n_e = [inj_vac_e V1c_e(1:(Na1-1)).*(1-TIS1(1:(Na1-1))-TIS1_B(1:(Na1-1)))];
  V1n   = V1n_y + V1n_m + V1n_e;

  E1n_y = V1c_y.*(TIS1) + (1-delta1)*E1c_y;
  E1n_m = V1c_m.*(TIS1) + (1-delta1)*E1c_m;
  E1n_e = V1c_e.*(TIS1) + (1-delta1)*E1c_e;

  E1n_B_y = V1c_y.*(TIS1_B) + (1-delta1)*E1c_B_y;
  E1n_B_m = V1c_m.*(TIS1_B) + (1-delta1)*E1c_B_m;
  E1n_B_e = V1c_e.*(TIS1_B) + (1-delta1)*E1c_B_e;


  I1n_y = delta1*E1c_y + (1- gamma1)*I1c_y;
  I1n_m = delta1*E1c_m + (1- gamma1)*I1c_m;
  I1n_e = delta1*E1c_e + (1- gamma1)*I1c_e;

  I1n_B_y = delta1*E1c_B_y + (1- gamma1)*I1c_B_y;
  I1n_B_m = delta1*E1c_B_m + (1- gamma1)*I1c_B_m;
  I1n_B_e = delta1*E1c_B_e + (1- gamma1)*I1c_B_e;
      
        
  HN1n_y =   HN1c_y+alpha_mo_y .*(1-Kappa_N1_y_F).*(I1c_y+I1c_B_y)-(1./Lambd_N1_y_F).*HN1c_y;
  HN1n_m =   HN1c_m+alpha_mo_m .*(1-Kappa_N1_m_F).*(I1c_m+I1c_B_m)-(1./Lambd_N1_m_F).*HN1c_m;
  HN1n_e =   HN1c_e+alpha_mo_e .*(1-Kappa_N1_e_F).*(I1c_e+I1c_B_e)-(1./Lambd_N1_e_F).*HN1c_e;

  HC1n_y =   HC1c_y+alpha_cr_y .* (1-Kappa_C1_y_F).*(I1c_y+I1c_B_y)-(1./Lambd_C1_y_F).*HC1c_y;
  HC1n_m =   HC1c_m+alpha_cr_m .* (1-Kappa_C1_m_F).*(I1c_m+I1c_B_m)-(1./Lambd_C1_m_F).*HC1c_m;
  HC1n_e =   HC1c_e+alpha_cr_e .* (1-Kappa_C1_e_F).*(I1c_e+I1c_B_e)-(1./Lambd_C1_e_F).*HC1c_e;

  % 每日新增1针出院人数
  % 年轻人
  OUTN_y_1 = (1./Lambd_N1_y_F).*HN1c_y+(1./Lambd_C1_y_F).*HC1c_y;
  % 中年人
  OUTN_m_1 = (1./Lambd_N1_m_F).*HN1c_m+(1./Lambd_C1_m_F).*HC1c_m;
  % 老年人
  OUTN_e_1 = (1./Lambd_N1_e_F).*HN1c_e+(1./Lambd_C1_e_F).*HC1c_e;
         
        
        
  % 2-dose
TIS2 =   beta20*Ic + sum(I1c'*beta21)*da1 + sum(I2c'*beta22)*da2+ sum(I3c'*beta23)*da3;
TIS2_B = beta20_B*Ic_B + sum(I1c_B'*beta21_B)*da1 + sum(I2c_B'*beta22_B)*da2 + sum(I3c_B'*beta23_B)*da3;            


  V2n_y = [V1c_y(Na1)*(1-TIS1(Na1)-TIS1_B(Na1)) V2c_y(1:(Na2-1)).*(1-TIS2(1:(Na2-1))-TIS2_B(Na2-1))];
  V2n_m = [V1c_m(Na1)*(1-TIS1(Na1)-TIS1_B(Na1)) V2c_m(1:(Na2-1)).*(1-TIS2(1:(Na2-1))-TIS2_B(Na2-1))];
  V2n_e = [V1c_e(Na1)*(1-TIS1(Na1)-TIS1_B(Na1)) V2c_e(1:(Na2-1)).*(1-TIS2(1:(Na2-1))-TIS2_B(Na2-1))];

  E2n_y = V2c_y.*(TIS2) + (1-delta2)*E2c_y;
  E2n_m = V2c_m.*(TIS2) + (1-delta2)*E2c_m;
  E2n_e = V2c_e.*(TIS2) + (1-delta2)*E2c_e;

  E2n_B_y = V2c_y.*(TIS2_B) + (1-delta2)*E2c_B_y;
  E2n_B_m = V2c_m.*(TIS2_B) + (1-delta2)*E2c_B_m;
  E2n_B_e = V2c_e.*(TIS2_B) + (1-delta2)*E2c_B_e;


  I2n_y = delta2*E2c_y + (1- gamma2)*I2c_y;
  I2n_m = delta2*E2c_m + (1- gamma2)*I2c_m;
  I2n_e = delta2*E2c_e + (1- gamma2)*I2c_e;

  I2n_B_y = delta2*E2c_B_y + (1- gamma2)*I2c_B_y;
  I2n_B_m = delta2*E2c_B_m + (1- gamma2)*I2c_B_m;
  I2n_B_e = delta2*E2c_B_e + (1- gamma2)*I2c_B_e;

        
  HN2n_y =   HN2c_y + alpha_mo_y.*(1-Kappa_N2_y_F).*(I2c_y+I2c_B_y)-(1./Lambd_N2_y_F).*HN2c_y;
  HN2n_m =   HN2c_m + alpha_mo_m.*(1-Kappa_N2_m_F).*(I2c_m+I2c_B_m)-(1./Lambd_N2_m_F).*HN2c_m;
  HN2n_e =   HN2c_e + alpha_mo_e.*(1-Kappa_N2_e_F).*(I2c_e+I2c_B_e)-(1./Lambd_N2_e_F).*HN2c_e;

  HC2n_y =   HC2c_y + alpha_cr_y.*(1-Kappa_C2_y_F).*(I2c_y+I2c_B_y)-(1./Lambd_C2_y_F).*HC2c_y;
  HC2n_m =   HC2c_m + alpha_cr_m.*(1-Kappa_C2_m_F).*(I2c_m+I2c_B_m)-(1./Lambd_C2_m_F).*HC2c_m;
  HC2n_e =   HC2c_e + alpha_cr_e.*(1-Kappa_C2_e_F).*(I2c_e+I2c_B_e)-(1./Lambd_C2_e_F).*HC2c_e;

% 每日新增2针出院人数
  % 年轻人
  OUTN_y_2 = (1./Lambd_N2_y_F).*HN2c_y + (1./Lambd_C2_y_F).*HC2c_y;
  % 中年人
  OUTN_m_2 = (1./Lambd_N2_m_F).*HN2c_m + (1./Lambd_C2_m_F).*HC2c_m;
  % 老年人
  OUTN_e_2 = (1./Lambd_N2_e_F).*HN2c_e + (1./Lambd_C2_e_F).*HC2c_e;




 % 3-dose
              
% TIS3 = beta30*Ic + sum(I1c'*beta31)*da1 + sum(I2c'*beta32)*da2+ sum(I3c'*beta33)*da3;

% TIS3_B = beta30_B*Ic_B + sum(I1c_B'*beta31_B)*da1 + sum(I2c_B'*beta32_B)*da2 + sum(I3c_B'*beta33_B)*da3;

TIS3 = (beta30_y*Ic_y+beta30_m*Ic_m+beta30_e*Ic_e)+..., 
sum(I1c_y'*beta31_y+I1c_m'*beta31_m+I1c_e'*beta31_e)*da1+...,
sum(I2c_y'*beta32_y+I2c_m'*beta32_m+I2c_e'*beta32_e)*da2+...,
sum(I3c_y'*beta33_y+I3c_m'*beta33_m+I3c_e'*beta33_e)*da3;

TIS3_B = (beta30_B_y*Ic_B_y + beta30_B_m*Ic_B_m + beta30_B_e*Ic_B_e) + ...,
    sum(I1c_B_y'*beta31_B_y+I1c_B_m'*beta31_B_m+I1c_B_e'*beta31_B_e)*da1 +...,
    sum(I2c_B_y'*beta32_B_y+I2c_B_m'*beta32_B_m+I2c_B_e'*beta32_B_e)*da2 +...,
    sum(I3c_B_y'*beta33_B_y+I3c_B_m'*beta33_B_m+I3c_B_e'*beta33_B_e)*da3;



  V3n_y = [V2c_y(Na2)*(1-TIS2(Na2)-TIS2_B(Na2)) V3c_y(1:(Na3-1)).*(1-TIS3(1:(Na3-1))-TIS3_B(Na3-1))];
  V3n_m = [V2c_m(Na2)*(1-TIS2(Na2)-TIS2_B(Na2)) V3c_m(1:(Na3-1)).*(1-TIS3(1:(Na3-1))-TIS3_B(Na3-1))];
  V3n_e = [V2c_e(Na2)*(1-TIS2(Na2)-TIS2_B(Na2)) V3c_e(1:(Na3-1)).*(1-TIS3(1:(Na3-1))-TIS3_B(Na3-1))];


  E3n_y = V3c_y.*(TIS3) + (1-delta3)*E3c_y;
  E3n_m = V3c_m.*(TIS3) + (1-delta3)*E3c_m;
  E3n_e = V3c_e.*(TIS3) + (1-delta3)*E3c_e;

  E3n_B_y = V3c_y.*(TIS3_B) + (1-delta3)*E3c_B_y;
  E3n_B_m = V3c_m.*(TIS3_B) + (1-delta3)*E3c_B_m;
  E3n_B_e = V3c_e.*(TIS3_B) + (1-delta3)*E3c_B_e;


  I3n_y = delta3*E3c_y + (1- gamma3)*I3c_y;
  I3n_m = delta3*E3c_m + (1- gamma3)*I3c_m;
  I3n_e = delta3*E3c_e + (1- gamma3)*I3c_e;

  I3n_B_y = delta3*E3c_B_y + (1- gamma3)*I3c_B_y;
  I3n_B_m = delta3*E3c_B_m + (1- gamma3)*I3c_B_m;
  I3n_B_e = delta3*E3c_B_e + (1- gamma3)*I3c_B_e;
  
        
  HN3n_y  =  HN3c_y + alpha_mo_y.*(1-Kappa_N3_y_F).*(I3c_y+I3c_B_y)-(1./Lambd_N3_y_F).*HN3c_y;
  HN3n_m  =  HN3c_m + alpha_mo_m.*(1-Kappa_N3_m_F).*(I3c_m+I3c_B_m)-(1./Lambd_N3_m_F).*HN3c_m;
  HN3n_e  =  HN3c_e + alpha_mo_e.*(1-Kappa_N3_e_F).*(I3c_e+I3c_B_e)-(1./Lambd_N3_e_F).*HN3c_e;

  HC3n_y  =  HC3c_y + alpha_cr_y.*(1-Kappa_C3_y_F).*(I3c_y+I3c_B_y)-(1./Lambd_C3_y_F).*HC3c_y;
  HC3n_m  =  HC3c_m + alpha_cr_m.*(1-Kappa_C3_m_F).*(I3c_m+I3c_B_m)-(1./Lambd_C3_m_F).*HC3c_m;
  HC3n_e  =  HC3c_e + alpha_cr_e.*(1-Kappa_C3_e_F).*(I3c_e+I3c_B_e)-(1./Lambd_C3_e_F).*HC3c_e;

% 每日新增3针出院人数
  % 年轻人
  OUTN_y_3 = (1./Lambd_N3_y_F).*HN3c_y + (1./Lambd_C3_y_F).*HC3c_y;
  % 中年人
  OUTN_m_3 = (1./Lambd_N3_m_F).*HN3c_m + (1./Lambd_C3_m_F).*HC3c_m;
  % 老年人
  OUTN_e_3 = (1./Lambd_N3_e_F).*HN3c_e + (1./Lambd_C3_e_F).*HC3c_e;


 % 本日所有新增的出院人数（分年龄层）
 OUTN_y = OUTN_y_0 + sum(OUTN_y_1)+sum(OUTN_y_2)+sum(OUTN_y_3); 
 OUTN_m = OUTN_m_0 + sum(OUTN_m_1)+sum(OUTN_m_2)+sum(OUTN_m_3); 
 OUTN_e = OUTN_m_0 + sum(OUTN_e_1)+sum(OUTN_e_2)+sum(OUTN_e_3); 

  %%=================================================================
Sc_y = Sn_y;                Sc_m = Sn_m;               Sc_e = Sn_e;
Sc = Sc_y + Sc_m + Sc_e;


V1c_y = V1n_y;              V1c_m = V1n_m;             V1c_e = V1n_e;  
V1c   = V1c_y + V1c_m + V1c_e;
V2c_y = V2n_y;              V2c_m = V2n_m;             V2c_e = V2n_e;  
V2c   = V2c_y + V2c_m + V2c_e;
V3c_y = V3n_y;              V3c_m = V3n_m;             V3c_e = V3n_e;
V3c   = V3c_y + V3c_m + V3c_e;


Ic_y = In_y;                Ic_m = In_m;               Ic_e = In_e;
Ic = Ic_y + Ic_m + Ic_e;  
I1c_y = I1n_y;              I1c_m = I1n_m;             I1c_e = I1n_e;
I1c = I1c_y + I1c_m + I1c_e;  
I2c_y = I2n_y;              I2c_m = I2n_m;             I2c_e = I2n_e;
I2c = I2c_y + I2c_m + I2c_e;    
I3c_y = I3n_y;              I3c_m = I3n_m;             I3c_e = I3n_e;
I3c = I3c_y + I3c_m + I3c_e;


  Ic_B_y = In_B_y;            Ic_B_m = In_B_m;           Ic_B_e = In_B_e;
  Ic_B = Ic_B_y + Ic_B_m + Ic_B_e;  
  I1c_B_y = I1n_B_y;          I1c_B_m = I1n_B_m;         I1c_B_e = I1n_B_e;
  I1c_B   = I1c_B_y + I1c_B_m + I1c_B_e; 
  I2c_B_y = I2n_B_y;          I2c_B_m = I2n_B_m;         I2c_B_e = I2n_B_e;
  I2c_B   = I2c_B_y + I2c_B_m + I2c_B_e; 
  I3c_B_y = I3n_B_y;          I3c_B_m = I3n_B_m;         I3c_B_e = I3n_B_e;
  I3c_B   = I3c_B_y + I3c_B_m + I3c_B_e;         
         
    

  Ec_y  = En_y;               Ec_m  = En_m;              Ec_e  = En_e;
  Ec    = Ec_y + Ec_m + Ec_e;
  E1c_y = E1n_y;              E1c_m = E1n_m;             E1c_e = E1n_e;
  E1c   = E1c_y + E1c_m + E1c_e;
  E2c_y = E2n_y;              E2c_m = E2n_m;             E2c_e = E2n_e;
  E2c   = E2c_y + E2c_m + E2c_e;
  E3c_y = E3n_y;              E3c_m = E3n_m;             E3c_e = E3n_e;
  E3c   = E3c_y + E3c_m + E3c_e;

  Ec_B_y  = En_B_y;           Ec_B_m  = En_B_m;          Ec_B_e  = En_B_e;  
  Ec_B    = Ec_B_y + Ec_B_m + Ec_B_e;
  E1c_B_y = E1n_B_y;          E1c_B_m = E1n_B_m;         E1c_B_e = E1n_B_e;
  E1c_B   = E1c_B_y + E1c_B_m + E1c_B_e;
  E2c_B_y = E2n_B_y;           E2c_B_m = E2n_B_m;         E2c_B_e = E2n_B_e;     
  E2c_B   = E2c_B_y + E2c_B_m + E2c_B_e;
  E3c_B_y = E3n_B_y;           E3c_B_m = E3n_B_m;         E3c_B_e = E3n_B_e;
  E3c_B   = E3c_B_y + E3c_B_m + E3c_B_e;        
           

  HNc_y  = HNn_y;             HNc_m  = HNn_m;            HNc_e  = HNn_e;
  HNc    = HNc_y + HNc_m + HNc_e;
  HN1c_y = HN1n_y;            HN1c_m = HN1n_m;           HN1c_e = HN1n_e;
  HN1c   = HN1c_y + HN1c_m + HN1c_e;
  HN2c_y = HN2n_y;            HN2c_m = HN2n_m;           HN2c_e = HN2n_e;
  HN2c   = HN2c_y + HN2c_m + HN2c_e;
  HN3c_y = HN3n_y;            HN3c_m = HN3n_m;           HN3c_e = HN3n_e;
  HN3c   = HN3c_y + HN3c_m + HN3c_e;
          
          
  HCc_y  = HCn_y;             HCc_m  = HCn_m;            HCc_e  = HCn_e;   
  HCc    = HCc_y + HCc_m + HCc_e;
  HC1c_y = HC1n_y;            HC1c_m = HC1n_m;           HC1c_e = HC1n_e;
  HC1c   = HC1c_y + HC1c_m + HC1c_e;
  HC2c_y = HC2n_y;            HC2c_m = HC2n_m;           HC2c_e = HC2n_e;
  HC2c   = HC2c_y + HC2c_m + HC2c_e;
  HC3c_y = HC3n_y;            HC3c_m = HC3n_m;           HC3c_e = HC3n_e;
  HC3c   = HC3c_y + HC3c_m + HC3c_e;




  %% recording

   if mod(i,dt_record) == 0
      ii = ii + 1;

   rS_y(ii) = Sc_y;                rS_m(ii) = Sc_m;                 rS_e(ii) = Sc_e;
       
%每一天现存的，在第一/二/三针状态的人数
   rV1_y(ii) = sum(V1c_y)*da1;     rV1_m(ii) = sum(V1c_m)*da1;      rV1_e(ii) = sum(V1c_e)*da1;
   rV2_y(ii) = sum(V2c_y)*da2;     rV2_m(ii) = sum(V2c_m)*da2;      rV2_e(ii) = sum(V2c_e)*da2;
   rV3_y(ii) = sum(V3c_y)*da3;     rV3_m(ii) = sum(V3c_m)*da3;      rV3_e(ii) = sum(V3c_e)*da3;
              
    %媒体新增的打一/二/三针的人数          
   rdV1_y(ii) = inj_vac_y;         
   rdV1_m(ii) = inj_vac_m;          
   rdV1_e(ii) = inj_vac_e; 
   
   rdV2_y(ii) = V1c_y(Na1)*(1-TIS1(Na1)-TIS1_B(Na1));
   rdV2_m(ii) = V1c_m(Na1)*(1-TIS1(Na1)-TIS1_B(Na1));
   rdV2_e(ii) = V1c_e(Na1)*(1-TIS1(Na1)-TIS1_B(Na1));
   
   rdV3_y(ii) = V2c_y(Na2)*(1-TIS2(Na2)-TIS2_B(Na2));
   rdV3_m(ii) = V2c_m(Na2)*(1-TIS2(Na2)-TIS2_B(Na2));             
   rdV3_e(ii) = V2c_e(Na2)*(1-TIS2(Na2)-TIS2_B(Na2));

   % rE_y 是每天新增的exposed人群
   rE_y(ii)  = Ec_y;                rE_m(ii)  = Ec_m;                rE_e(ii)  = Ec_e;
   rE1_y(ii) = sum(E1c_y)*da1;      rE1_m(ii) = sum(E1c_m)*da1;      rE1_e(ii) = sum(E1c_e)*da1;
   rE2_y(ii) = sum(E2c_y)*da2;      rE2_m(ii) = sum(E2c_m)*da2;      rE2_e(ii) = sum(E2c_e)*da2;
   rE3_y(ii) = sum(E3c_y)*da3;      rE3_m(ii) = sum(E3c_m)*da3;      rE3_e(ii) = sum(E3c_e)*da3;
               
   rE_B_y(ii)  = Ec_B_y;            rE_B_m(ii)  = Ec_B_m;            rE_B_e(ii)  = Ec_B_e;
   rE1_B_y(ii) = sum(E1c_B_y)*da1;  rE1_B_m(ii) = sum(E1c_B_m)*da1;  rE1_B_e(ii) = sum(E1c_B_e)*da1;
   rE2_B_y(ii) = sum(E2c_B_y)*da2;  rE2_B_m(ii) = sum(E2c_B_m)*da2;  rE2_B_e(ii) = sum(E2c_B_e)*da2;
   rE3_B_y(ii) = sum(E3c_B_y)*da3;  rE3_B_m(ii) = sum(E3c_B_m)*da3;  rE3_B_e(ii) = sum(E3c_B_e)*da3;


  rI_y(ii) = Ic_y;                  rI_m(ii) = Ic_m;                 rI_e(ii) = Ic_e; 
  rI1_y(ii) = sum(I1c_y)*da1;       rI1_m(ii) = sum(I1c_m)*da1;      rI1(ii) = sum(I1c_e)*da1; 
  rI2_y(ii) = sum(I2c_y)*da2;       rI2_m(ii) = sum(I2c_m)*da2;      rI2(ii) = sum(I2c_e)*da2;
  rI3_y(ii) = sum(I3c_y)*da3;       rI3_m(ii) = sum(I3c_m)*da3;      rI3(ii) = sum(I3c_e)*da3;
  

  rI_B_y(ii) = Ic_B_y;              rI_B_m(ii) = Ic_B_m;             rI_B_e(ii) = Ic_B_e;
  rI1_B_y(ii) = sum(I1c_B_y)*da1;   rI1_B_m(ii) = sum(I1c_B_m)*da1;  rI1_B_e(ii) = sum(I1c_B_e)*da1;
  rI2_B_y(ii) = sum(I2c_B_y)*da2;   rI2_B_m(ii) = sum(I2c_B_m)*da2;  rI2_B_e(ii) = sum(I2c_B_e)*da2;
  rI3_B_y(ii) = sum(I3c_B_y)*da3;   rI3_B_m(ii) = sum(I3c_B_m)*da3;  rI3_B_e(ii) = sum(I3c_B_e)*da3; 

  % rHN_y应该是每日新增的住院normal人群            
  rHN_y(ii)=HNc_y;                  rHN_m(ii)=HNc_m;                 rHN_e(ii)=HNc_e;
  rHN1_y(ii)=sum(HN1c_y)*da1;       rHN1_m(ii)=sum(HN1c_m)*da1;      rHN1_e(ii)=sum(HN1c_e)*da1;
  rHN2_y(ii)=sum(HN2c_y)*da2;       rHN2_m(ii)=sum(HN2c_m)*da2;      rHN2_e(ii)=sum(HN2c_e)*da2; 
  rHN3_y(ii)=sum(HN3c_y)*da3;       rHN3_m(ii)=sum(HN3c_m)*da3;      rHN3_e(ii)=sum(HN3c_e)*da3;

  rHC_y(ii)=HCc_y;                  rHC_m(ii)=HCc_m;                 rHC_e(ii)=HCc_e;
  rHC1_y(ii)=sum(HC1c_y)*da1;       rHC1_m(ii)=sum(HC1c_m)*da1;      rHC1_e(ii)=sum(HC1c_e)*da1; 
  rHC2_y(ii)=sum(HC2c_y)*da2;       rHC2_m(ii)=sum(HC2c_m)*da2;      rHC2_e(ii)=sum(HC2c_e)*da2;
  rHC3_y(ii)=sum(HC3c_y)*da3;       rHC3_m(ii)=sum(HC3c_m)*da3;      rHC3_e(ii)=sum(HC3c_e)*da3;

  
OUT_y(ii) = OUTN_y;
OUT_m(ii) = OUTN_m;
OUT_e(ii) = OUTN_e;

% 加上每日新增出院人数。年轻人/中年人/老人出院


  end
         end

detected_ratio= 0.38;

daily_infected_y = detected_ratio*(delta0*(rE_y+rE_B_y)+delta1*(rE1_y+rE1_B_y+rE2_y+rE2_B_y+rE3_y+rE3_B_y));
daily_infected_m = detected_ratio*(delta0*(rE_m+rE_B_m)+delta1*(rE1_m+rE1_B_m+rE2_m+rE2_B_m+rE3_m+rE3_B_m));
daily_infected_e = detected_ratio*(delta0*(rE_e+rE_B_e)+delta1*(rE1_e+rE1_B_e+rE2_e+rE3_B_e+rE3_e+rE3_B_e));
daily_infected_total = daily_infected_y + daily_infected_m + daily_infected_e;

hos_mo_y = 10000*detected_ratio*(rHN_y+rHN1_y+rHN2_y+rHN3_y);
hos_mo_m = 10000*detected_ratio*(rHN_m+rHN1_m+rHN2_m+rHN3_m);       
hos_mo_e = 10000*detected_ratio*(rHN_e+rHN1_e+rHN2_e+rHN3_e);

hos_cr_y = 10000*detected_ratio*(rHC_y+rHC1_y+rHC2_y+rHC3_y);
hos_cr_m = 10000*detected_ratio*(rHC_m+rHC1_m+rHC2_m+rHC3_m);        
hos_cr_e = 10000*detected_ratio*(rHC_e+rHC1_e+rHC2_e+rHC3_e);

daily_out_y = 10000*detected_ratio*OUT_y;
daily_out_m = 10000*detected_ratio*OUT_m;
daily_out_e = 10000*detected_ratio*OUT_e;

Y_predicted_original = [daily_infected_y,daily_infected_m,daily_infected_e,...
    hos_mo_y,hos_mo_m,hos_mo_e,hos_cr_y,hos_cr_m,hos_cr_e,daily_out_y,daily_out_m,daily_out_e];

DD=[0;0;0;0;0;0];   
hos_mo_y_all(k,:)  = [DD;hos_mo_y(1:795,1)]';
hos_mo_m_all(k,:)  = [DD;hos_mo_m(1:795,1)]';
hos_mo_e_all(k,:)  = [DD;hos_mo_e(1:795,1)]';

hos_cr_y_all(k,:)  = [DD;hos_cr_y(1:795,1)]';
hos_cr_m_all(k,:) = [DD;hos_cr_m(1:795,1)]';
hos_cr_e_all(k,:) = [DD;hos_cr_e(1:795,1)]';

daily_out_y_all(k,:) = [DD;daily_out_y(1:795,1)]';
daily_out_m_all(k,:) = [DD;daily_out_m(1:795,1)]';
daily_out_e_all(k,:) = [DD;daily_out_e(1:795,1)]';

end
toc

save_path = 'D:\hospitalization_MCMC_project_20260829\'; 
save([save_path 'hos_mo_y_all'], 'hos_mo_y_all');
save([save_path 'hos_mo_m_all'], 'hos_mo_m_all');
save([save_path 'hos_mo_e_all'], 'hos_mo_e_all');

save([save_path 'hos_cr_y_all'], 'hos_cr_y_all');
save([save_path 'hos_cr_m_all'], 'hos_cr_m_all');
save([save_path 'hos_cr_e_all'], 'hos_cr_e_all');

save([save_path 'daily_out_y_all'], 'daily_out_y_all');
save([save_path 'daily_out_m_all'], 'daily_out_m_all');
save([save_path 'daily_out_e_all'], 'daily_out_e_all');



% load hos_mo_y_all.mat
% load hos_mo_m_all.mat
% load hos_mo_e_all.mat
% 
% load hos_cr_y_all.mat
% load hos_cr_m_all.mat
% load hos_cr_e_all.mat
% 
% load daily_out_y_all.mat
% load daily_out_m_all.mat
% load daily_out_e_all.mat




hos_mo_y_mean = mean(hos_mo_y_all,1);
hos_mo_y_upper = prctile(hos_mo_y_all,97.5,1);
hos_mo_y_lower = prctile(hos_mo_y_all,2.5,1);

hos_mo_m_mean = mean(hos_mo_m_all,1);
hos_mo_m_upper = prctile(hos_mo_m_all,97.5,1);
hos_mo_m_lower = prctile(hos_mo_m_all,2.5,1);

hos_mo_e_mean = mean(hos_mo_e_all,1);
hos_mo_e_upper = prctile(hos_mo_e_all,97.5,1);
hos_mo_e_lower = prctile(hos_mo_e_all,2.5,1);

Y_M=sum(hos_mo_y_mean(:,617-480))/(617-480);   %计算从6月16日到10月31日的平均在院人数
M_M=sum(hos_mo_m_mean(:,617-480))/(617-480);
E_M=sum(hos_mo_e_mean(:,617-480))/(617-480);
M_total = Y_M+M_M+E_M;

hos_cr_y_mean = mean(hos_cr_y_all,1);
hos_cr_y_upper = prctile(hos_cr_y_all,97.5,1);
hos_cr_y_lower = prctile(hos_cr_y_all,2.5,1);

hos_cr_m_mean = mean(hos_cr_m_all,1);
hos_cr_m_upper = prctile(hos_cr_m_all,97.5,1);
hos_cr_m_lower = prctile(hos_cr_m_all,2.5,1);

hos_cr_e_mean = mean(hos_cr_e_all,1);
hos_cr_e_upper = prctile(hos_cr_e_all,97.5,1);
hos_cr_e_lower = prctile(hos_cr_e_all,2.5,1);

Y_C=sum(hos_cr_y_mean(:,617-480))/(617-480);   %计算从6月16日到10月31日的平均在院人数
M_C=sum(hos_cr_m_mean(:,617-480))/(617-480);
E_C=sum(hos_cr_e_mean(:,617-480))/(617-480);
C_total = Y_C+M_C+E_C;

daily_out_y_mean = mean(daily_out_y_all,1);
daily_out_y_upper  = prctile(daily_out_y_all,97.5,1);
daily_out_y_lower  = prctile(daily_out_y_all,2.5,1);

daily_out_m_mean = mean(daily_out_m_all,1);
daily_out_m_upper  = prctile(daily_out_m_all,97.5,1);
daily_out_m_lower  = prctile(daily_out_m_all,2.5,1);

daily_out_e_mean = mean(daily_out_e_all,1);
daily_out_e_upper  = prctile(daily_out_e_all,97.5,1);
daily_out_e_lower  = prctile(daily_out_e_all,2.5,1);


load observed.mat

ob_hos_mo_y = observed(:,5);
ob_hos_mo_m = observed(:,6);
ob_hos_mo_e = observed(:,7);
ob_hos_mo_total = observed(:,8);

ob_hos_cr_y = observed(:,9);
ob_hos_cr_m = observed(:,10);
ob_hos_cr_e = observed(:,11);
ob_hos_cr_total = observed(:,12);

T  = datetime('2021-02-22','Format','dd-MM-yyyy')+caldays(0:800);
T0 = datetime('2022-03-31','Format','dd-MM-yyyy')+caldays(0:304);
day1= datetime('2022-01-01','Format','dd-MM-yyyy')+caldays(0:400);


%% ===============moderate cases==============
fig1 = figure('Position', [100, 50, 1900, 700], 'Units', 'pixels'); 

set(fig1, 'DefaultAxesLooseInset', [0.1, 0.2, 0.05, 0.05]);
% 子图位置参数（归一化单位，[左 下 宽 高]）
pos1 = [0.08, 0.25, 0.24, 0.6]; % 子图1（上左）
pos2 = [0.40, 0.25, 0.24, 0.6]; % 子图2（上中）
pos3 = [0.72, 0.25, 0.24, 0.6]; % 子图3（上右）

label_offset = -0.13; % Y轴标签偏移（相对于坐标轴）
abcd_offset = -0.26; % ABCD在Y轴标签左侧的偏移
fontsize = 22;

ax1 = axes('Position', pos1); 
axes(ax1)

% Y1=sum(hos_mo_y_1(418:617,:))/(617-418);   %计算从4月15日到10月31日的平均在院人数
% M1=sum(hos_mo_m_1(418:617,:))/(617-418);
% E1=sum(hos_mo_e_1(418:617,:))/(617-418);

patch([T,flip(T)], [hos_mo_y_lower,flip(hos_mo_y_upper)],[1 0.7882 0.0471],...,
    'EdgeColor','none','FaceAlpha',0.2);
hold on 
plot(T,hos_mo_y_mean,'LineWidth',2,'Color',[1 0.7882 0.0471])
hold on
plot(T0,ob_hos_mo_y, 'k.', 'MarkerSize', 8, 'LineWidth',1.5);
hold on
%4月21到10月31日
xlim([day1(111),day1(304)]);
ylim([0,4000]);

% y_range = ylim();
% plot([day1(166), day1(166)], y_range, '--', 'LineWidth', 2, 'Color', [0.5059,0.3725,0.5804]);

ylabel({'Moderate';'hospital occupancy'},'Units','normalized',...,
    'Position',[label_offset,0.5,0],'FontName','Times New Roman');
xlabel('Date (2022)')
legend('ensemble trajectories','fitted young','observed young','FontSize',fontsize,'FontName','Times New Roman') 
xticks([day1(152) day1(213) day1(274)]);
 set(gca,'xticklabel',{'Jun','Aug','Oct'},'FontSize',fontsize,'FontName','Times New Roman');
    set(gca,'FontSize',fontsize)

yticklabels({'0','1','2','3','4'});
text(0.15, 1.07, '\times10^{3}','Units','normalized', ...
     'HorizontalAlignment','right','VerticalAlignment','middle', ...
     'FontSize',fontsize, 'FontName','Times New Roman');

text(abcd_offset,1,{'A'},'Units','normalized','FontSize',fontsize,'FontWeight','bold','FontName','Times New Roman',...,
    'HorizontalAlignment','center','VerticalAlignment','top');

% annotation(fig1, 'textbox', [0.082, 0.212, 0.12, 0.35],'String',...,
%     'Training','EdgeColor','none','FontName','Times New Roman', 'FontSize',fontsize);
% 
% annotation(fig1, 'textbox', [0.172, 0.212, 0.12, 0.35],'String',...,
%     'Prediction','EdgeColor','none','FontName','Times New Roman', 'FontSize',fontsize);


box on 


ax2 = axes('Position', pos2); 
axes(ax2)

patch([T,flip(T)], [hos_mo_m_lower,flip(hos_mo_m_upper)],[0.3804 0.6039 0.9647],...,
    'EdgeColor','none','FaceAlpha',0.2);
hold on 
plot(T,hos_mo_m_mean,'LineWidth',2,'Color',[0.3804 0.6039 0.9647])
hold on
plot(T0,ob_hos_mo_m, 'k.', 'MarkerSize', 8, 'LineWidth',1.5);
hold on

%4月21到10月31日
xlim([day1(111),day1(304)]);
ylim([0,4000]);

% y_range = ylim();
% plot([day1(166), day1(166)], y_range, '--', 'LineWidth', 2, 'Color', [0.5059,0.3725,0.5804]);

ylabel({'non-critical';'hospital occupancy'},'Units','normalized',...,
    'Position',[label_offset,0.5,0],'FontSize',fontsize,'FontName','Times New Roman');
xlabel('Date (2022)')
legend('ensemble trajectories','fitted middle-aged','observed middle-aged','FontSize',fontsize,'FontName','Times New Roman') 
xticks([day1(152) day1(213) day1(274)]);
set(gca,'xticklabel',{'Jun','Aug','Oct'},...,
     'FontSize',fontsize,'FontName','Times New Roman');
    set(gca,'FontSize',fontsize,'FontName','Times New Roman')

    yticklabels({'0','1','2','3','4'});
text(0.15, 1.07, '\times10^{3}','Units','normalized', ...
     'HorizontalAlignment','right','VerticalAlignment','middle', ...
     'FontSize',fontsize, 'FontName','Times New Roman');

text(abcd_offset,1,{'B'},'Units','normalized','FontWeight','bold',...,
    'HorizontalAlignment','center','VerticalAlignment','top','FontSize',fontsize,'FontName','Times New Roman');

% annotation(fig1, 'textbox', [0.402, 0.212, 0.12, 0.35],'String',...,
%     'Training','EdgeColor','none','FontName','Times New Roman', 'FontSize',fontsize);
% 
% annotation(fig1, 'textbox', [0.492, 0.212, 0.12, 0.35],'String',...,
%     'Prediction','EdgeColor','none','FontName','Times New Roman', 'FontSize',fontsize);

box on 



ax3 = axes('Position', pos3); 
axes(ax3)

patch([T,flip(T)], [hos_mo_e_lower,flip(hos_mo_e_upper)],[0.9255 0.1686 0.1412],...,
    'EdgeColor','none','FaceAlpha',0.2);
hold on 
plot(T,hos_mo_e_mean,'LineWidth',2,'Color',[0.9255 0.1686 0.1412])
hold on
plot(T0,ob_hos_mo_e, 'k.', 'MarkerSize', 8, 'LineWidth',1.5);
hold on

%4月21到10月31日
xlim([day1(111),day1(304)]);
ylim([0,4000]);

% y_range = ylim();
% plot([day1(166), day1(166)], y_range, '--', 'LineWidth', 2, 'Color', [0.5059,0.3725,0.5804]);

ylabel({'Moderate';'hospital occupancy'},'Units','normalized',...,
    'Position',[label_offset,0.5,0],'FontSize',fontsize,'FontName','Times New Roman');
xlabel('Date (2022)')
legend('ensemble trajectories','fitted elderly','observed elderly','FontSize',fontsize,'FontName','Times New Roman') 
xticks([day1(152) day1(213) day1(274)]);
 set(gca,'xticklabel',{'Jun','Aug','Oct'},...,
     'FontSize',fontsize,'FontName','Times New Roman');
    set(gca,'FontSize',fontsize)

    yticklabels({'0','1','2','3','4'});
text(0.15, 1.07, '\times10^{3}','Units','normalized', ...
     'HorizontalAlignment','right','VerticalAlignment','middle', ...
     'FontSize',fontsize, 'FontName','Times New Roman');

text(abcd_offset,1,{'C'},'Units','normalized','FontWeight','bold',...,
    'HorizontalAlignment','center','VerticalAlignment','top','FontSize',fontsize,'FontName','Times New Roman');
box on 

% annotation(fig1, 'textbox', [0.722, 0.212, 0.12, 0.35],'String',...,
%     'Training','EdgeColor','none','FontName','Times New Roman', 'FontSize',fontsize);
% 
% annotation(fig1, 'textbox', [0.812, 0.212, 0.12, 0.35],'String',...,
%     'Prediction','EdgeColor','none','FontName','Times New Roman', 'FontSize',fontsize);


savefig(fig1, 'fitting_curve_moderate.fig');
exportgraphics(fig1, 'fitting_curve_moderate.png', ...
    'Resolution', 800, 'BackgroundColor', 'white');
fprintf('✅ 图片1已保存\n');




%% ================critical cases============

fig2 = figure('Position', [100, 50, 1900, 700], 'Units', 'pixels'); 
set(fig2, 'DefaultAxesLooseInset', [0.1, 0.2, 0.05, 0.05]);
% 子图位置参数（归一化单位，[左 下 宽 高]）
pos1 = [0.08, 0.25, 0.24, 0.6]; % 子图1（上左）
pos2 = [0.40, 0.25, 0.24, 0.6]; % 子图2（上中）
pos3 = [0.72, 0.25, 0.24, 0.6]; % 子图3（上右）

label_offset = -0.13; % Y轴标签偏移（相对于坐标轴）
abcd_offset = -0.26; % ABCD在Y轴标签左侧的偏移
fontsize = 24;

ax1 = axes('Position', pos1); 
axes(ax1)


patch([T,flip(T)], [hos_cr_y_lower,flip(hos_cr_y_upper)],[1 0.7882 0.0471],...,
    'EdgeColor','none','FaceAlpha',0.2);
hold on 
plot(T,hos_cr_y_mean,'LineWidth',2,'Color',[1 0.7882 0.0471])
hold on
plot(T0,ob_hos_cr_y, 'k.', 'MarkerSize', 8, 'LineWidth',1.5);
hold on

%4月22到10月31日
xlim([day1(111),day1(304)]);
ylim([0,40]);

% y_range = ylim();
% plot([day1(166), day1(166)], y_range, '--', 'LineWidth', 2, 'Color', [0.5059,0.3725,0.5804]); 

ylabel(ax1,{'Critical';'hospital occupancy'},'Units','normalized',...,
    'Position',[label_offset,0.5,0],'FontSize',fontsize,'FontName','Times New Roman');
xlabel('Date (2022)')
legend('ensemble trajectories','fitted young','observed young','FontSize',fontsize,'FontName','Times New Roman') 
xticks([day1(152) day1(213) day1(274)]);
 set(gca,'xticklabel',{'Jun','Aug','Oct'},...,
     'FontSize',fontsize,'FontName','Times New Roman');
    set(gca,'FontSize',fontsize)
text(ax1,abcd_offset,1,{'A'},'Units','normalized','FontWeight','bold',...,
    'HorizontalAlignment','center','VerticalAlignment','top','FontSize',fontsize,'FontName','Times New Roman');

% annotation(fig2, 'textbox', [0.082, 0.212, 0.12, 0.35],'String',...,
%     'Training','EdgeColor','none','FontName','Times New Roman', 'FontSize',fontsize);
% annotation(fig2, 'textbox', [0.172, 0.212, 0.12, 0.35],'String',...,
%     'Prediction','EdgeColor','none','FontName','Times New Roman', 'FontSize',fontsize);

box on 


ax2 = axes('Position', pos2); 
axes(ax2)

patch([T,flip(T)], [hos_cr_m_lower,flip(hos_cr_m_upper)],[0.3804 0.6039 0.9647],...,
    'EdgeColor','none','FaceAlpha',0.2);
hold on 
plot(T,hos_cr_m_mean,'LineWidth',2,'Color',[0.3804 0.6039 0.9647])
hold on
plot(T0,ob_hos_cr_m, 'k.', 'MarkerSize', 8, 'LineWidth',1.5);
hold on

%4月22到10月31日
xlim([day1(111),day1(304)]);
ylim([0,290]);
% y_range = ylim();
% plot([day1(166), day1(166)], y_range, '--', 'LineWidth', 2, 'Color', [0.5059,0.3725,0.5804]);



ylabel(ax2,{'Critical';'hospital occupancy'},'Units','normalized',...,
    'Position',[label_offset,0.5,0],'FontSize',fontsize,'FontName','Times New Roman');
xlabel('Date (2022)')
legend('ensemble trajectories','fitted middle-aged','observed middle-aged','FontSize',fontsize,'FontName','Times New Roman') 
xticks([day1(152) day1(213) day1(274)]);


 set(gca,'xticklabel',{'Jun','Aug','Oct'},'FontSize',fontsize,'FontName','Times New Roman');
    
yticks([50 150 250]);
yticklabels({'50','150','250'});
set(gca,'FontSize',fontsize)

text(ax2,abcd_offset,1,{'B'},'Units','normalized','FontWeight','bold',...,
    'HorizontalAlignment','center','VerticalAlignment','top','FontSize',fontsize,'FontName','Times New Roman');

% annotation(fig2, 'textbox', [0.402, 0.212, 0.12, 0.35],'String',...,
%     'Training','EdgeColor','none','FontName','Times New Roman', 'FontSize',fontsize);
% 
% annotation(fig2, 'textbox', [0.492, 0.212, 0.12, 0.35],'String',...,
%     'Prediction','EdgeColor','none','FontName','Times New Roman', 'FontSize',fontsize);

box on 



ax3 = axes('Position', pos3); 
axes(ax3)

patch([T,flip(T)], [hos_cr_e_lower,flip(hos_cr_e_upper)],[0.9255 0.1686 0.1412],...,
    'EdgeColor','none','FaceAlpha',0.2);
hold on 
plot(T,hos_cr_e_mean,'LineWidth',2,'Color',[0.9255 0.1686 0.1412])
hold on
plot(T0,ob_hos_cr_e, 'k.', 'MarkerSize', 8, 'LineWidth',1.5);
hold on

%4月21到10月31日
xlim([day1(111),day1(304)]);
ylim([0,290]);
% y_range = ylim();
% plot([day1(166), day1(166)], y_range, '--', 'LineWidth', 2, 'Color', [0.5059,0.3725,0.5804]); 



ylabel(ax3,{'Critical';'hospital occupancy'},'Units','normalized',...,
    'Position',[label_offset,0.5,0],'FontSize',fontsize,'FontName','Times New Roman');
xlabel('Date (2022)')
legend('ensemble trajectories','fitted elderly','observed elderly','FontSize',fontsize,'FontName','Times New Roman') 
xticks([day1(152) day1(213) day1(274)]);
 set(gca,'xticklabel',{'Jun','Aug','Oct'},'FontSize',fontsize,'FontName','Times New Roman');

 yticks([50 150 250]);
yticklabels({'50','150','250'});
    set(gca,'FontSize',fontsize)
text(ax3,abcd_offset,1,{'C'},'Units','normalized','FontWeight','bold',...,
    'HorizontalAlignment','center','VerticalAlignment','top','FontSize',fontsize,'FontName','Times New Roman');
box on 

% annotation(fig2, 'textbox', [0.722, 0.212, 0.12, 0.35],'String',...,
%     'Training','EdgeColor','none','FontName','Times New Roman', 'FontSize',fontsize);
% 
% annotation(fig2, 'textbox', [0.812, 0.212, 0.12, 0.35],'String',...,
%     'Prediction','EdgeColor','none','FontName','Times New Roman', 'FontSize',fontsize);

savefig(fig2, 'fitting_curve_critical.fig');
exportgraphics(fig2, 'fitting_curve_critical.png', ...
    'Resolution', 800, 'BackgroundColor', 'white');
fprintf('✅ 图片2已保存\n');






%% ===============daily out fitting==========

table = xlsread('实际数据V1.xlsx','Sheet2','B3:M307');

ob_discharge_y = table(:,9);
ob_discharge_m = table(:,10);
ob_discharge_e = table(:,11);


ob_discharge_y_clean = ob_discharge_y;
ob_discharge_m_clean = ob_discharge_m;
ob_discharge_e_clean = ob_discharge_e;

if length(ob_discharge_y) >= 21
    ob_discharge_y_clean(21) = NaN;
    ob_discharge_m_clean(21) = NaN;
    ob_discharge_e_clean(21) = NaN;
end

ob_discharge_y_clean(ob_discharge_y_clean<0) = NaN;
ob_discharge_m_clean(ob_discharge_m_clean<0) = NaN;
ob_discharge_e_clean(ob_discharge_e_clean<0) = NaN;



fig3 = figure('Position', [100, 50, 1900, 700], 'Units', 'pixels'); 
set(fig3, 'DefaultAxesLooseInset', [0.1, 0.2, 0.05, 0.05]);
% 子图位置参数（归一化单位，[左 下 宽 高]）
pos1 = [0.08, 0.25, 0.24, 0.6]; % 子图1（上左）
pos2 = [0.40, 0.25, 0.24, 0.6]; % 子图2（上中）
pos3 = [0.72, 0.25, 0.24, 0.6]; % 子图3（上右）

label_offset = -0.15; % Y轴标签偏移（相对于坐标轴）
abcd_offset = -0.18; % ABCD在Y轴标签左侧的偏移
fontsize = 24;


ax1 = axes('Position', pos1); 
axes(ax1)

patch([T,flip(T)], [daily_out_y_lower,flip(daily_out_y_upper)],[1 0.7882 0.0471],...,
    'EdgeColor','none','FaceAlpha',0.2);
hold on 
plot(T,daily_out_y_mean,'LineWidth',2,'Color',[1 0.7882 0.0471])
hold on
plot(T0,ob_discharge_y_clean, 'k.', 'MarkerSize', 8, 'LineWidth',1.5);
hold on

%4月21到10月31日
xlim([day1(111),day1(304)]);
ylim([0,500]);
% y_range = ylim();
% plot([day1(166), day1(166)], y_range, '--', 'LineWidth', 2, 'Color', [0.5059,0.3725,0.5804]);

ylabel(ax1,'Daily discharges','Units','normalized',...,
    'Position',[label_offset,0.5,0],'FontSize',fontsize,'FontName','Times New Roman');
xlabel('Date (2022)')
legend('ensemble trajectories','fitted young','observed young','FontSize',fontsize,'FontName','Times New Roman') 
xticks([day1(152) day1(213) day1(274)]);
 set(gca,'xticklabel',{'Jun','Aug','Oct'},...,
     'FontSize',fontsize,'FontName','Times New Roman');
    set(gca,'FontSize',fontsize)
text(ax1,abcd_offset,1,{'A'},'Units','normalized','FontWeight','bold',...,
    'HorizontalAlignment','center','VerticalAlignment','top','FontSize',fontsize,'FontName','Times New Roman');

% annotation(fig3, 'textbox', [0.082, 0.212, 0.12, 0.35],'String',...,
%     'Training','EdgeColor','none','FontName','Times New Roman', 'FontSize',fontsize);
% 
% annotation(fig3, 'textbox', [0.172, 0.212, 0.12, 0.35],'String',...,
%     'Prediction','EdgeColor','none','FontName','Times New Roman', 'FontSize',fontsize);

box on 



ax2 = axes('Position', pos2); 
axes(ax2)

patch([T,flip(T)], [daily_out_m_lower,flip(daily_out_m_upper)],[0.3804 0.6039 0.9647],...,
    'EdgeColor','none','FaceAlpha',0.2);
hold on 
plot(T,daily_out_m_mean,'LineWidth',2,'Color',[0.3804 0.6039 0.9647])
hold on
plot(T0,ob_discharge_m_clean, 'k.', 'MarkerSize', 8, 'LineWidth',1.5);
hold on

%4月21到10月31日
xlim([day1(111),day1(304)]);
ylim([0,500]);
% y_range = ylim();
% plot([day1(166), day1(166)], y_range, '--', 'LineWidth', 2, 'Color', [0.5059,0.3725,0.5804]);


ylabel(ax2,'Daily discharges','Units','normalized',...,
    'Position',[label_offset,0.5,0],'FontSize',fontsize,'FontName','Times New Roman');
xlabel('Date (2022)')
legend('ensemble trajectories','fitted middle-aged','observed middle-aged','FontSize',fontsize,'FontName','Times New Roman') 
xticks([day1(152) day1(213) day1(274)]);
 set(gca,'xticklabel',{'Jun','Aug','Oct'},...,
     'FontSize',fontsize,'FontName','Times New Roman');
    set(gca,'FontSize',fontsize,'FontName','Times New Roman')
text(ax2,abcd_offset,1,{'B'},'Units','normalized','FontWeight','bold',...,
    'HorizontalAlignment','center','VerticalAlignment','top','FontSize',fontsize,'FontName','Times New Roman');

% annotation(fig3, 'textbox', [0.402, 0.212, 0.12, 0.35],'String',...,
%     'Training','EdgeColor','none','FontName','Times New Roman', 'FontSize',fontsize);
% 
% annotation(fig3, 'textbox', [0.492, 0.212, 0.12, 0.35],'String',...,
%     'Prediction','EdgeColor','none','FontName','Times New Roman', 'FontSize',fontsize);

box on 


ax3 = axes('Position', pos3); 
axes(ax3)

patch([T,flip(T)], [daily_out_e_lower,flip(daily_out_e_upper)],[0.9255 0.1686 0.1412],...,
    'EdgeColor','none','FaceAlpha',0.2);
hold on 
plot(T,daily_out_e_mean,'LineWidth',2,'Color',[0.9255 0.1686 0.1412])
hold on
plot(T0,ob_discharge_e_clean, 'k.', 'MarkerSize', 8, 'LineWidth',1.5);
hold on

%4月21到10月31日
xlim([day1(111),day1(304)]);
ylim([0,500]);

% y_range = ylim();
% plot([day1(166), day1(166)], y_range, '--', 'LineWidth', 2, 'Color', [0.5059,0.3725,0.5804]);


ylabel(ax3,'Daily discharges','Units','normalized',...,
    'Position',[label_offset,0.5,0],'FontSize',fontsize,'FontName','Times New Roman');
xlabel('Date (2022)')
legend('ensemble trajectories','fitted elderly','observed elderly','FontSize',fontsize,'FontName','Times New Roman') 
xticks([day1(152) day1(213) day1(274)]);
 set(gca,'xticklabel',{'Jun','Aug','Oct'},...,
     'FontSize',fontsize,'FontName','Times New Roman');
    set(gca,'FontSize',fontsize,'FontName','Times New Roman')
text(ax3,abcd_offset,1,{'C'},'Units','normalized','FontSize',fontsize,'FontWeight','bold',...,
    'HorizontalAlignment','center','VerticalAlignment','top','FontSize',fontsize,'FontName','Times New Roman');

% annotation(fig3, 'textbox', [0.722, 0.212, 0.12, 0.35],'String',...,
%     'Training','EdgeColor','none','FontName','Times New Roman', 'FontSize',fontsize);
% 
% annotation(fig3, 'textbox', [0.812, 0.212, 0.12, 0.35],'String',...,
%     'Prediction','EdgeColor','none','FontName','Times New Roman', 'FontSize',fontsize);

box on 

savefig(fig3, 'fitting_curve_discharge.fig');
exportgraphics(fig3, 'fitting_curve_discharge.png', ...
    'Resolution', 800, 'BackgroundColor', 'white');
fprintf('✅ 图片3已保存\n');



%%  9图合并

fig4 = figure('Position', [100, 50, 1900, 1500], 'Units', 'pixels'); 
set(fig4, 'DefaultAxesLooseInset', [0.1, 0.2, 0.05, 0.05]);
linesize = 3;
% 第一行
pos1 = [0.080, 0.71, 0.26, 0.26];  % 子图1
pos2 = [0.405, 0.71, 0.26, 0.26];  % 子图2
pos3 = [0.730, 0.71, 0.26, 0.26];  % 子图3

% 第二行
pos4 = [0.080, 0.39, 0.26, 0.26];  % 子图4
pos5 = [0.405, 0.39, 0.26, 0.26]; % 子图5
pos6 = [0.730, 0.39, 0.26, 0.26];  % 子图6

% 第三行
pos7 = [0.080, 0.07, 0.26, 0.26];  % 子图7
pos8 = [0.405, 0.07, 0.26, 0.26]; % 子图8
pos9 = [0.730, 0.07, 0.26, 0.26];  % 子图9

fontsize = 25;
label_offset = -0.16; % Y轴标签偏移（相对于坐标轴）
abcd_offset = -0.19; % ABCD在Y轴标签左侧的偏移



%% ===============moderate cases==============

ax1 = axes('Position', pos1); 
axes(ax1)

% Y1=sum(hos_mo_y_1(418:617,:))/(617-418);   %计算从4月15日到10月31日的平均在院人数
% M1=sum(hos_mo_m_1(418:617,:))/(617-418);
% E1=sum(hos_mo_e_1(418:617,:))/(617-418);

 
plot(T,hos_mo_y_mean,'LineWidth',linesize,'Color',[1 0.7882 0.0471])
hold on
plot(T0,ob_hos_mo_y, 'k.', 'MarkerSize', 8, 'LineWidth',1.5);
hold on

patch([T,flip(T)], [hos_mo_y_lower,flip(hos_mo_y_upper)],[1 0.7882 0.0471],...,
    'EdgeColor','none','FaceAlpha',0.2);
hold on


%4月21到10月31日
xlim([day1(111),day1(304)]);
ylim([0,4000]);
% y_range = ylim();
% plot([day1(166), day1(166)], y_range, '--', 'LineWidth', 2, 'Color', [0.5059,0.3725,0.5804]);

ylabel('non-critical occupancy','Units','normalized',...,
    'Position',[label_offset,0.5,0],'FontName','Times New Roman');
% xlabel('Date (2022)')
legend('fitted aged 0-49 years','observed aged 0-49 years','FontSize',fontsize,'FontName','Times New Roman') 
xticks([day1(152) day1(213) day1(274)]);
 set(gca,'xticklabel',{'Jun','Aug','Oct'},...,
     'FontSize',fontsize,'FontName','Times New Roman');
    set(gca,'FontSize',fontsize)

yticklabels({'0','1','2','3','4'});
text(0.15, 1.07, '\times10^{3}','Units','normalized', ...
     'HorizontalAlignment','right','VerticalAlignment','middle', ...
     'FontSize',fontsize, 'FontName','Times New Roman');

text(abcd_offset,1,{'A'},'Units','normalized','FontSize',fontsize,'FontWeight','bold','FontName','Times New Roman',...,
    'HorizontalAlignment','center','VerticalAlignment','top');

% annotation(fig4, 'textbox', [0.082, 0.83, 0.05, 0.05],'String',...,
%     'Training','EdgeColor','none','FontName','Times New Roman', 'FontSize',fontsize);
% 
% annotation(fig4, 'textbox', [0.172, 0.83, 0.05, 0.05],'String',...,
%     'Prediction','EdgeColor','none','FontName','Times New Roman', 'FontSize',fontsize);

box on 


ax2 = axes('Position', pos2); 
axes(ax2)


plot(T,hos_mo_m_mean,'LineWidth',linesize,'Color',[0.3804 0.6039 0.9647])
hold on
plot(T0,ob_hos_mo_m, 'k.', 'MarkerSize', 8, 'LineWidth',1.5);
hold on

patch([T,flip(T)], [hos_mo_m_lower,flip(hos_mo_m_upper)],[0.3804 0.6039 0.9647],...,
    'EdgeColor','none','FaceAlpha',0.2);
hold on 

%4月21到10月31日
xlim([day1(111),day1(304)]);
ylim([0,4000]);
% y_range = ylim();
% plot([day1(166), day1(166)], y_range, '--', 'LineWidth', 2, 'Color', [0.5059,0.3725,0.5804]);

% ylabel('Moderate occupancy','Units','normalized',...,
%     'Position',[label_offset,0.5,0],'FontSize',fontsize,'FontName','Times New Roman');
% xlabel('Date (2022)')
legend('fitted aged 50-79 years','observed aged 50-79 years',...,
    'FontSize',fontsize,'FontName','Times New Roman') 
xticks([day1(152) day1(213) day1(274)]);
set(gca,'xticklabel',{'Jun','Aug','Oct'},...,
     'FontSize',fontsize,'FontName','Times New Roman');
    set(gca,'FontSize',fontsize,'FontName','Times New Roman')

    yticklabels({'0','1','2','3','4'});
text(0.15, 1.07, '\times10^{3}','Units','normalized', ...
     'HorizontalAlignment','right','VerticalAlignment','middle', ...
     'FontSize',fontsize, 'FontName','Times New Roman');

text(abcd_offset,1,{'B'},'Units','normalized','FontWeight','bold',...,
    'HorizontalAlignment','center','VerticalAlignment','top','FontSize',fontsize,'FontName','Times New Roman');

% annotation(fig4, 'textbox', [0.412, 0.83, 0.05, 0.05],'String',...,
%     'Training','EdgeColor','none','FontName','Times New Roman', 'FontSize',fontsize);
% 
% annotation(fig4, 'textbox', [0.502, 0.83, 0.05, 0.05],'String',...,
%     'Prediction','EdgeColor','none','FontName','Times New Roman', 'FontSize',fontsize);
box on 



ax3 = axes('Position', pos3); 
axes(ax3)

 
plot(T,hos_mo_e_mean,'LineWidth',linesize,'Color',[0.9255 0.1686 0.1412])
hold on
plot(T0,ob_hos_mo_e, 'k.', 'MarkerSize', 8, 'LineWidth',1.5);
hold on

patch([T,flip(T)], [hos_mo_e_lower,flip(hos_mo_e_upper)],[0.9255 0.1686 0.1412],...,
    'EdgeColor','none','FaceAlpha',0.2);
hold on

%4月21到10月31日
xlim([day1(111),day1(304)]);
ylim([0,4000])
% y_range = ylim();
% plot([day1(166), day1(166)], y_range, '--', 'LineWidth', 2, 'Color', [0.5059,0.3725,0.5804]);

% ylabel('Moderate  occupancy','Units','normalized',...,
%     'Position',[label_offset,0.5,0],'FontSize',fontsize,'FontName','Times New Roman');
% xlabel('Date (2022)')
legend('fitted aged \geq 80 years','observed aged \geq 80 years',...,
    'FontSize',fontsize,'FontName','Times New Roman') 
xticks([day1(152) day1(213) day1(274)]);
 set(gca,'xticklabel',{'Jun','Aug','Oct'},...,
     'FontSize',fontsize,'FontName','Times New Roman');
    set(gca,'FontSize',fontsize)

    yticklabels({'0','1','2','3','4'});
text(0.15, 1.07, '\times10^{3}','Units','normalized', ...
     'HorizontalAlignment','right','VerticalAlignment','middle', ...
     'FontSize',fontsize, 'FontName','Times New Roman');

text(ax3,abcd_offset,1,{'C'},'Units','normalized','FontWeight','bold',...,
    'HorizontalAlignment','center','VerticalAlignment','top','FontSize',fontsize,'FontName','Times New Roman');


% annotation(fig4, 'textbox', [0.742, 0.83, 0.05, 0.05],'String',...,
%     'Training','EdgeColor','none','FontName','Times New Roman', 'FontSize',fontsize);
% 
% annotation(fig4, 'textbox', [0.832, 0.83, 0.05, 0.05],'String',...,
%     'Prediction','EdgeColor','none','FontName','Times New Roman', 'FontSize',fontsize);

box on 



ax4 = axes('Position', pos4); 
axes(ax4)

plot(T,hos_cr_y_mean,'LineWidth',linesize,'Color',[1 0.7882 0.0471])
hold on
plot(T0,ob_hos_cr_y, 'k.', 'MarkerSize', 8, 'LineWidth',1.5);
hold on

patch([T,flip(T)], [hos_cr_y_lower,flip(hos_cr_y_upper)],[1 0.7882 0.0471],...,
    'EdgeColor','none','FaceAlpha',0.2);
hold on 
%4月21到10月31日
xlim([day1(111),day1(304)]);
ylim([0,35]);

% y_range = ylim();
% plot([day1(166), day1(166)], y_range, '--', 'LineWidth', 2, 'Color', [0.5059,0.3725,0.5804]); 

ylabel(ax4,'Critical occupancy','Units','normalized',...,
    'Position',[label_offset,0.5,0],'FontSize',fontsize,'FontName','Times New Roman');
% xlabel('Date (2022)')
% legend('fitted young','observed young','FontSize',fontsize,'FontName','Times New Roman') 
xticks([day1(152) day1(213) day1(274)]);
 set(gca,'xticklabel',{'Jun','Aug','Oct'},...,
     'FontSize',fontsize,'FontName','Times New Roman');
    set(gca,'FontSize',fontsize)
text(ax4,abcd_offset,1,{'D'},'Units','normalized','FontWeight','bold',...,
    'HorizontalAlignment','center','VerticalAlignment','top','FontSize',fontsize,'FontName','Times New Roman');

% annotation(fig4, 'textbox', [0.082, 0.5, 0.05, 0.05],'String',...,
%     'Training','EdgeColor','none','FontName','Times New Roman', 'FontSize',fontsize);
% annotation(fig4, 'textbox', [0.172, 0.5, 0.05, 0.05],'String',...,
%     'Prediction','EdgeColor','none','FontName','Times New Roman', 'FontSize',fontsize);
box on 


ax5 = axes('Position', pos5); 
axes(ax5)


plot(T,hos_cr_m_mean,'LineWidth',linesize,'Color',[0.3804 0.6039 0.9647])
hold on
plot(T0,ob_hos_cr_m, 'k.', 'MarkerSize', 8, 'LineWidth',1.5);
hold on
patch([T,flip(T)], [hos_cr_m_lower,flip(hos_cr_m_upper)],[0.3804 0.6039 0.9647],...,
    'EdgeColor','none','FaceAlpha',0.2);
hold on 


%4月21到10月31日
xlim([day1(111),day1(304)]);
ylim([0,250]);
% y_range = ylim();
% plot([day1(166), day1(166)], y_range, '--', 'LineWidth', 2, 'Color', [0.5059,0.3725,0.5804]);



% ylabel(ax5,'Critical occupancy','Units','normalized',...,
%     'Position',[label_offset,0.5,0],'FontSize',fontsize,'FontName','Times New Roman');
% xlabel('Date (2022)')
% legend('fitted middle-aged','observed middle-aged','FontSize',fontsize,'FontName','Times New Roman') 
xticks([day1(152) day1(213) day1(274)]);
 set(gca,'xticklabel',{'Jun','Aug','Oct'},'FontSize',fontsize,'FontName','Times New Roman');

 yticks([50 150 250]);
yticklabels({'50','150','250'});

    set(gca,'FontSize',fontsize)
text(ax5,abcd_offset,1,{'E'},'Units','normalized','FontWeight','bold',...,
    'HorizontalAlignment','center','VerticalAlignment','top','FontSize',fontsize,'FontName','Times New Roman');

% annotation(fig4, 'textbox', [0.412, 0.5, 0.05, 0.05],'String',...,
%     'Training','EdgeColor','none','FontName','Times New Roman', 'FontSize',fontsize);
% annotation(fig4, 'textbox', [0.502, 0.5, 0.05, 0.05],'String',...,
%     'Prediction','EdgeColor','none','FontName','Times New Roman', 'FontSize',fontsize);

box on 



ax6 = axes('Position', pos6); 
axes(ax6)


plot(T,hos_cr_e_mean,'LineWidth',linesize,'Color',[0.9255 0.1686 0.1412])
hold on
plot(T0,ob_hos_cr_e, 'k.', 'MarkerSize', 8, 'LineWidth',1.5);
hold on

patch([T,flip(T)], [hos_cr_e_lower,flip(hos_cr_e_upper)],[0.9255 0.1686 0.1412],...,
    'EdgeColor','none','FaceAlpha',0.2);
hold on 
%4月21到10月31日
xlim([day1(111),day1(304)]);
ylim([0,250]);
% y_range = ylim();
% plot([day1(166), day1(166)], y_range, '--', 'LineWidth', 2, 'Color', [0.5059,0.3725,0.5804]); 



% ylabel(ax6,{'Critical occupancy'},'Units','normalized',...,
%     'Position',[label_offset,0.5,0],'FontSize',fontsize,'FontName','Times New Roman');
% xlabel('Date (2022)')
% legend('fitted elderly','observed elderly','FontSize',fontsize,'FontName','Times New Roman') 
xticks([day1(152) day1(213) day1(274)]);
 set(gca,'xticklabel',{'Jun','Aug','Oct'},'FontSize',fontsize,'FontName','Times New Roman');
 yticks([50 150 250]);
yticklabels({'50','150','250'});
    set(gca,'FontSize',fontsize)
text(ax6,abcd_offset,1,{'F'},'Units','normalized','FontWeight','bold',...,
    'HorizontalAlignment','center','VerticalAlignment','top','FontSize',fontsize,'FontName','Times New Roman');

% annotation(fig4, 'textbox', [0.742, 0.5, 0.05, 0.05],'String',...,
%     'Training','EdgeColor','none','FontName','Times New Roman', 'FontSize',fontsize);
% 
% annotation(fig4, 'textbox', [0.832, 0.5, 0.05, 0.05],'String',...,
%     'Prediction','EdgeColor','none','FontName','Times New Roman', 'FontSize',fontsize);

box on 





%% ===============daily out fitting==========

table = xlsread('实际数据V1.xlsx','Sheet2','B3:M307');

ob_discharge_y = table(:,9);
ob_discharge_m = table(:,10);
ob_discharge_e = table(:,11);


ob_discharge_y_clean = ob_discharge_y;
ob_discharge_m_clean = ob_discharge_m;
ob_discharge_e_clean = ob_discharge_e;

if length(ob_discharge_y) >= 21
    ob_discharge_y_clean(21) = NaN;
    ob_discharge_m_clean(21) = NaN;
    ob_discharge_e_clean(21) = NaN;
end

ob_discharge_y_clean(ob_discharge_y_clean<0) = NaN;
ob_discharge_m_clean(ob_discharge_m_clean<0) = NaN;
ob_discharge_e_clean(ob_discharge_e_clean<0) = NaN;


ax7 = axes('Position', pos7); 
axes(ax7)

 
plot(T,daily_out_y_mean,'LineWidth',linesize,'Color',[1 0.7882 0.0471])
hold on
plot(T0,ob_discharge_y_clean, 'k.', 'MarkerSize', 8, 'LineWidth',1.5);
hold on

patch([T,flip(T)], [daily_out_y_lower,flip(daily_out_y_upper)],[1 0.7882 0.0471],...,
    'EdgeColor','none','FaceAlpha',0.2);
hold on

%4月21到10月31日
xlim([day1(111),day1(304)]);
ylim([0,400]);
% y_range = ylim();
% plot([day1(166), day1(166)], y_range, '--', 'LineWidth', 2, 'Color', [0.5059,0.3725,0.5804]);

ylabel(ax7,'Daily discharges','Units','normalized',...,
    'Position',[label_offset,0.5,0],'FontSize',fontsize,'FontName','Times New Roman');
xlabel('Date (2022)')
% legend('fitted young','observed young','FontSize',fontsize,'FontName','Times New Roman') 
xticks([day1(152) day1(213) day1(274)]);
 set(gca,'xticklabel',{'Jun','Aug','Oct'},...,
     'FontSize',fontsize,'FontName','Times New Roman');
    set(gca,'FontSize',fontsize)
text(ax7,abcd_offset,1,{'G'},'Units','normalized','FontWeight','bold',...,
    'HorizontalAlignment','center','VerticalAlignment','top','FontSize',fontsize,'FontName','Times New Roman');

% annotation(fig4, 'textbox', [0.082, 0.17, 0.05, 0.05],'String',...,
%     'Training','EdgeColor','none','FontName','Times New Roman', 'FontSize',fontsize);
% annotation(fig4, 'textbox', [0.172, 0.17, 0.05, 0.05],'String',...,
%     'Prediction','EdgeColor','none','FontName','Times New Roman', 'FontSize',fontsize);

box on 




ax8 = axes('Position', pos8); 
axes(ax8)


plot(T,daily_out_m_mean,'LineWidth',linesize,'Color',[0.3804 0.6039 0.9647])
hold on
plot(T0,ob_discharge_m_clean, 'k.', 'MarkerSize', 8, 'LineWidth',1.5);
hold on

patch([T,flip(T)], [daily_out_m_lower,flip(daily_out_m_upper)],[0.3804 0.6039 0.9647],...,
    'EdgeColor','none','FaceAlpha',0.2);
hold on 
%4月21到10月31日
xlim([day1(111),day1(304)]);
ylim([0,400]);
% y_range = ylim();
% plot([day1(166), day1(166)], y_range, '--', 'LineWidth', 2, 'Color', [0.5059,0.3725,0.5804]);


% ylabel(ax8,'Daily discharges','Units','normalized',...,
%     'Position',[label_offset,0.5,0],'FontSize',fontsize,'FontName','Times New Roman');
xlabel('Date (2022)')
% legend('fitted middle-aged','observed middle-aged','FontSize',fontsize,'FontName','Times New Roman') 
xticks([day1(152) day1(213) day1(274)]);
 set(gca,'xticklabel',{'Jun','Aug','Oct'},...,
     'FontSize',fontsize,'FontName','Times New Roman');
    set(gca,'FontSize',fontsize,'FontName','Times New Roman')
text(ax8,abcd_offset,1,{'H'},'Units','normalized','FontWeight','bold',...,
    'HorizontalAlignment','center','VerticalAlignment','top','FontSize',fontsize,'FontName','Times New Roman');

% annotation(fig4, 'textbox', [0.412, 0.17, 0.05, 0.05],'String',...,
%     'Training','EdgeColor','none','FontName','Times New Roman', 'FontSize',fontsize);
% annotation(fig4, 'textbox', [0.502, 0.17, 0.05, 0.05],'String',...,
%     'Prediction','EdgeColor','none','FontName','Times New Roman', 'FontSize',fontsize);

box on 



ax9 = axes('Position', pos9); 
axes(ax9)


plot(T,daily_out_e_mean,'LineWidth',linesize,'Color',[0.9255 0.1686 0.1412])
hold on
plot(T0,ob_discharge_e_clean, 'k.', 'MarkerSize', 8, 'LineWidth',1.5);
hold on

patch([T,flip(T)], [daily_out_e_lower,flip(daily_out_e_upper)],[0.9255 0.1686 0.1412],...,
    'EdgeColor','none','FaceAlpha',0.2);
hold on 

%4月21到10月31日
xlim([day1(111),day1(304)]);
ylim([0,400]);

% y_range = ylim();
% plot([day1(166), day1(166)], y_range, '--', 'LineWidth', 2, 'Color', [0.5059,0.3725,0.5804]);


% ylabel(ax9,'Daily discharges','Units','normalized',...,
%     'Position',[label_offset,0.5,0],'FontSize',fontsize,'FontName','Times New Roman');
xlabel('Date (2022)')
% legend('fitted elderly','observed elderly','FontSize',fontsize,'FontName','Times New Roman') 
xticks([day1(152) day1(213) day1(274)]);
 set(gca,'xticklabel',{'Jun','Aug','Oct'},...,
     'FontSize',fontsize,'FontName','Times New Roman');
    set(gca,'FontSize',fontsize,'FontName','Times New Roman')
text(ax9,abcd_offset,1,{'I'},'Units','normalized','FontSize',fontsize,'FontWeight','bold',...,
    'HorizontalAlignment','center','VerticalAlignment','top','FontSize',fontsize,'FontName','Times New Roman');

% annotation(fig4, 'textbox', [0.742, 0.17, 0.05, 0.05],'String',...,
%     'Training','EdgeColor','none','FontName','Times New Roman', 'FontSize',fontsize);
% annotation(fig4, 'textbox', [0.832, 0.17, 0.05, 0.05],'String',...,
%     'Prediction','EdgeColor','none','FontName','Times New Roman', 'FontSize',fontsize);

box on 

savefig(fig4, 'Journal_Figure7_prediction_curve.fig');
exportgraphics(fig4, 'Journal_Figure7_prediction_curve.png', ...
    'Resolution', 800, 'BackgroundColor', 'white');
fprintf('✅ Journal_Figure7_prediction_curve已保存\n');


