function [nLLH] = getNegLLH_NB_poisson(theta, theta_name, SVEIHR, para, const_data)

%把六组观测数据的LLh分别计算
% 赋值参数
parameter = theta;
para.parameter = parameter;

% 计算预测值（模型输出，单位：人）
[Y_predicted_original] = SVEIHR(para);

% 
obs_normal_y = const_data.obs_normal_y;
obs_normal_m = const_data.obs_normal_m;
obs_normal_e = const_data.obs_normal_e;
obs_critical_y = const_data.obs_critical_y;
obs_critical_m = const_data.obs_critical_m;
obs_critical_e = const_data.obs_critical_e;
obs_out_y      = const_data.obs_out_y;
obs_out_m      = const_data.obs_out_m; 
obs_out_e      = const_data.obs_out_e;


% % 预测值（单位：人）  选取2022年4月21日到6月15日的住院数据（观测值单位：人）
% pred_normal_y = Y_predicted_original(424:479,4);
% pred_normal_m = Y_predicted_original(424:479,5);
% pred_normal_e = Y_predicted_original(424:479,6);
% pred_critical_y = Y_predicted_original(424:479,7);
% pred_critical_m = Y_predicted_original(424:479,8);
% pred_critical_e = Y_predicted_original(424:479,9);
% pred_out_y = Y_predicted_original(424:479,10);
% pred_out_m = Y_predicted_original(424:479,11);
% pred_out_e = Y_predicted_original(424:479,12);

% %预测值（单位：人）  选取2022年4月21日到6月21日的住院数据（观测值单位：人）
% pred_normal_y = Y_predicted_original(424:485,4);
% pred_normal_m = Y_predicted_original(424:485,5);
% pred_normal_e = Y_predicted_original(424:485,6);
% pred_critical_y = Y_predicted_original(424:485,7);
% pred_critical_m = Y_predicted_original(424:485,8);
% pred_critical_e = Y_predicted_original(424:485,9);
% pred_out_y = Y_predicted_original(424:485,10);
% pred_out_m = Y_predicted_original(424:485,11);
% pred_out_e = Y_predicted_original(424:485,12);


% 预测值（单位：人）  选取2022年4月21日到10月31日的住院数据（观测值单位：人）
pred_normal_y = Y_predicted_original(424:617,4);
pred_normal_m = Y_predicted_original(424:617,5);
pred_normal_e = Y_predicted_original(424:617,6);
pred_critical_y = Y_predicted_original(403:617,7);  %从3月31日开始
pred_critical_m = Y_predicted_original(424:617,8);
pred_critical_e = Y_predicted_original(424:617,9);
pred_out_y = Y_predicted_original(424:617,10);
pred_out_m = Y_predicted_original(424:617,11);
pred_out_e = Y_predicted_original(424:617,12);



% MH直接拒绝出现负数的情况

pred_all = [pred_normal_y; pred_normal_m; pred_normal_e; ...
            pred_critical_y; pred_critical_m; pred_critical_e; ...
            pred_out_y; pred_out_m; pred_out_e];

if any(pred_all < 0,'all') || any(~isfinite(pred_all),'all')
    nLLH = 1e20;   % 极大负对数似然，
    return;
end


% ========== 确保观测值为整数（泊松要求） ==========
obs_normal_y = round(obs_normal_y);
obs_normal_m = round(obs_normal_m);
obs_normal_e = round(obs_normal_e);
obs_critical_y = round(obs_critical_y);
obs_critical_m = round(obs_critical_m);
obs_critical_e = round(obs_critical_e);
obs_out_y      = round(obs_out_y);
obs_out_m      = round(obs_out_m);
obs_out_e      = round(obs_out_e);


% % 保护预测值，确保 lambda > 0
% pred_normal_y = max(pred_normal_y, 1e-6);
% pred_normal_m = max(pred_normal_m, 1e-6);
% pred_normal_e = max(pred_normal_e, 1e-6);
% pred_critical_y = max(pred_critical_y, 1e-6);
% pred_critical_m = max(pred_critical_m, 1e-6);
% pred_critical_e = max(pred_critical_e, 1e-6);
% pred_out_y = max(pred_out_y, 1e-6);
% pred_out_m = max(pred_out_m, 1e-6);
% pred_out_e = max(pred_out_e, 1e-6);


%phi_vec = [5.73 2.49 1.86 4.04 1.36 0.79 1.05 2.09 1.18];
 phi_vec = [3.82 3.49 3.60 0.51 2.41 2.66 2.14 2.58 1.68];

% ========== 计算泊松对数似然（所有六个指标） ==========
    % 6 组 LLH 独立计算！
    % llh1 = poisson_loglik(pred_normal_y, obs_normal_y);    % 普通青年
    % llh2 = poisson_loglik(pred_normal_m, obs_normal_m);    % 普通中年
    % llh3 = poisson_loglik(pred_normal_e, obs_normal_e);    % 普通老年
    % llh4 = poisson_loglik(pred_critical_y, obs_critical_y);% 重症青年
    % llh5 = poisson_loglik(pred_critical_m, obs_critical_m);% 重症中年
    % llh6 = poisson_loglik(pred_critical_e, obs_critical_e);% 重症老年

    llh1 = negbin_loglik(pred_normal_y, obs_normal_y,phi_vec(1));    
    llh2 = negbin_loglik(pred_normal_m, obs_normal_m,phi_vec(2));    
    llh3 = negbin_loglik(pred_normal_e, obs_normal_e,phi_vec(3));    
    llh4 = negbin_loglik(pred_critical_y, obs_critical_y,phi_vec(4));
    llh5 = negbin_loglik(pred_critical_m, obs_critical_m,phi_vec(5));
    llh6 = negbin_loglik(pred_critical_e, obs_critical_e,phi_vec(6));

    % llh7 = poisson_loglik(pred_out_y, obs_out_y);% 出院青年
    % llh8 = poisson_loglik(pred_out_m, obs_out_m);% 出院中年
    % llh9 = poisson_loglik(pred_out_e, obs_out_e);% 出院老年
    
    llh7 = negbin_loglik(pred_out_y, obs_out_y,phi_vec(7));% 出院青年
    llh8 = negbin_loglik(pred_out_m, obs_out_m,phi_vec(8));% 出院中年
    llh9 = negbin_loglik(pred_out_e, obs_out_e,phi_vec(9));% 出院老年


    % 总和还是一个（收敛只看这个）
    total_llh = llh1 + llh2 + llh3 + llh4 + llh5 + llh6 + llh7 + llh8 + llh9 ;

    % 输出6组单独的LLH（你可以监控每一组！）
    llh_components = [llh1, llh2, llh3, llh4, llh5, llh6, llh7, llh8, llh9];

    nLLH = -total_llh;  % 负对数似然
end

% ---------------------------------------------------------------------
% 负二项分布对数似然（用于：在院人数，前6组）
function logp = negbin_loglik(mu, y, phi)
    % 固定过度离散参数，不进入参数估计
  
    mu = max(mu, 1e-10);  
    valid = (y >= 0) & isfinite(y) & isfinite(mu);
    if ~any(valid)
        logp = 0;
        return;
    end  
    y_valid  = y(valid);
    mu_valid = mu(valid);
    
    % NB2 标准对数似然表达式
    r = 1 / phi;
    p = r ./ (r + mu_valid);
    
    logp_vec = gammaln(y_valid + r) - gammaln(y_valid + 1) ...
               - gammaln(r) + r.*log(p) + y_valid.*log(1-p);
    
    % 处理可能的异常值（极少发生）
    if any(isnan(logp_vec)) || any(isinf(logp_vec))
        logp_vec(isnan(logp_vec) | isinf(logp_vec)) = -1e6;
    end   
    % 求和返回
    logp = sum(logp_vec);
end



function logp = poisson_loglik(lambda, y)
    % 泊松分布的对数似然（向量化，返回总和）
    % lambda: 预测的均值（实际人数，可为小数）      y: 观测值（整数）
    
    lambda = max(lambda, 1e-10);
    valid = (y>0) & isfinite(y) & isfinite(lambda);

    if ~any(valid)
        logp = 0;
        return;
    end

    y_valid = y(valid);
    lambda_valid = lambda(valid);
    
   logp_vec = y_valid .* log(lambda_valid) - lambda_valid - gammaln(y_valid + 1);

    % 处理可能的异常值（极少发生）
    if any(isnan(logp_vec)) || any(isinf(logp_vec))
        logp_vec(isnan(logp_vec) | isinf(logp_vec)) = -1e6;
    end
    
    % 求和返回
    logp = sum(logp_vec);
end