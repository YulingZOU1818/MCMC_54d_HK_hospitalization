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


    
