 beta00 = C*M*W*rou;  beta01 = beta00;   beta02 = beta00;  beta03 = beta00;
beta00_B = C*M*W*rou_B;  beta01_B = beta00_B;  beta02_B = beta00_B;  beta03_B = beta00_B;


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
   

    % pro3_y = 0;       % baseline 
    % pro3_m = 0;
    % pro3_e = 0;
     
    % pro3_y = 0.1;       % 情景1
    % pro3_m = 0.1;
    % pro3_e = 0.7;
 
    % pro3_y = 0.1;       % 情景2
    % pro3_m = 0.4;
    % pro3_e = 0.7;

    % pro3_y = 0.1;       % 情景3
    % pro3_m = 0.7;
    % pro3_e = 0.7;

    % pro3_y = 0.1;       % 情景4
    % pro3_m = 0.7;
    % pro3_e = 0.95;


    % % scenario5
    % pro3_y = 0.1;       % 情景5
    % pro3_m = 0.95;
    % pro3_e = 0.95;



    % scenario6 
    pro3_y = 0.7;       % 情景6  真实情况
    pro3_m = 0.7;
    pro3_e = 0.7;

     % % scenario7 
     % pro3_y = 0.7;       % 情景7
     % pro3_m = 0.7;
     % pro3_e = 0.95;

     % scenario8 
     % pro3_y = 0.7;       % 情景8
     % pro3_m = 0.95;
     % pro3_e = 0.95;

     % % scenario9 
      % pro3_y = 0.95;     %情景9
      % pro3_m = 0.95;
      % pro3_e = 0.95;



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



 Kappa_N3_y_F = pro3_y*kappa_3rd_mo_y.* boosting_Ny.* WaningFunction_hos_N3_y;
 Kappa_N3_m_F = pro3_m*kappa_3rd_mo_m.* boosting_Nm.* WaningFunction_hos_N3_m ;
 Kappa_N3_e_F = pro3_e*kappa_3rd_mo_e.* boosting_Ne.* WaningFunction_hos_N3_e; 
 Kappa_C3_y_F = pro3_y*kappa_3rd_cr_y.* boosting_Cy.* WaningFunction_hos_C3_y;
 Kappa_C3_m_F = pro3_m*kappa_3rd_cr_m.* boosting_Cm.* WaningFunction_hos_C3_m;
 Kappa_C3_e_F = pro3_e*kappa_3rd_cr_e.* boosting_Ce.* WaningFunction_hos_C3_e;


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










