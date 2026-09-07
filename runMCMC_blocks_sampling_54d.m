function [PosteriorSamples,PriorPoint,converge_flag, CI_table, convergence_metrics, llh_data, trace_data,...
    PosteriorSamples_converged, CI_table_converged, convergence_metrics_converged, llh_data_converged] = runMCMC_blocks_sampling_54d(Para_stat)

%%  单纯block+MH采样，方差用初始值，协方差从初始值自行计算
%%  配合initial_model——block2
%% 问题1：总是会有贴边，即采样堆积在边界，且这个值不符合公卫学意义
  %问题2：LLh总是在上走，并没有震荡和波动，一开始走得很快，之后越来越慢，伪收敛
  %问题3：这里给的方差和协方差都是先验信息，自己手动给，这样合理吗？还是要用hessian矩阵来进行计算
  %问题4：block方法与gibbs方法的关系？
rng('shuffle');

% ====================== 1. 基础参数初始化 ======================
Priors = Para_stat.PriorsPDF; 
PriorMeta = Para_stat.Prior;
lb = double([PriorMeta.lb]);
ub = double([PriorMeta.ub]);
init = double([PriorMeta.init]);
x_name = {PriorMeta.name};
n_params = length(init);
init_var = Para_stat.var; 

PriorPoint = table(PriorMeta.init); 
PriorPoint.Properties.VariableNames = x_name;
PriorPoint.Properties.RowNames = {'Initial'};
PriorPoint(end+1,:)={PriorMeta.lb}; PriorPoint.Properties.RowNames(end) = {'lb'};
PriorPoint(end+1,:)={PriorMeta.ub}; PriorPoint.Properties.RowNames(end) = {'ub'};

para = Para_stat.para;
SVEIHR = Para_stat.SVEIHR;
idx_gt1 = Para_stat.idx_gt1;
nsteps = Para_stat.nsteps;
burnIn = Para_stat.burnIn;
output_interval = 20;

% ====================== 2. 参数分组（6个块） ======================
blocks = {};

blocks{1} = [1,7,13,19,25,31,37,43,49];   % 年轻人，轻症的各种住院数据，基线2个，kappa2，3 lambda 2，3 omega 2 3 
blocks{2} = [2,8,14,20,26,32,38,44,50];   % 中年人，轻症的各种住院数据，基线2个，kappa2，3 lambda 2，3 omega 2 3 
blocks{3} = [3,9,15,21,27,33,39,45,51];   % 老年人，轻症的各种住院数据，基线2个，kappa2，3 lambda 2，3 omega 2 3 
blocks{4} = [4,10,16,22,28,34,40,46,52];   % 重症
blocks{5} = [5,11,17,23,29,35,41,47,53];   % 重症
blocks{6} = [6,12,18,24,30,36,42,48,54];   %重症


n_blocks = length(blocks);
fprintf('参数分组（共%d个块）：\n', n_blocks);
for b = 1:n_blocks
    fprintf('  块%d: %d个参数\n', b, length(blocks{b}));
end

% ====================== 3. 预加载观测数据 ======================
const_data = struct();
table_obs = xlsread('实际数据V1_260409.xlsx','Sheet1','F3:T307');

% % 数据是从2022年4月21日到2022年6月15日
% const_data.obs_normal_y = table_obs(24:79, 1);
% const_data.obs_normal_m = table_obs(24:79, 2);
% const_data.obs_normal_e = table_obs(24:79, 3);
% const_data.obs_critical_y = table_obs(24:79, 5);
% const_data.obs_critical_m = table_obs(24:79, 6);
% const_data.obs_critical_e = table_obs(24:79, 7);
% const_data.obs_out_y      = table_obs(24:79, 13);
% const_data.obs_out_m      = table_obs(24:79, 14);
% const_data.obs_out_e      = table_obs(24:79, 15);


% % 数据是从2022年4月21日到2022年6月21日
% const_data.obs_normal_y = table_obs(24:85, 1);
% const_data.obs_normal_m = table_obs(24:85, 2);
% const_data.obs_normal_e = table_obs(24:85, 3);
% const_data.obs_critical_y = table_obs(24:85, 5);
% const_data.obs_critical_m = table_obs(24:85, 6);
% const_data.obs_critical_e = table_obs(24:85, 7);
% const_data.obs_out_y      = table_obs(24:85, 13);
% const_data.obs_out_m      = table_obs(24:85, 14);
% const_data.obs_out_e      = table_obs(24:85, 15);




% 数据是从2022年4月21日到2022年10月31日 只有第四组数据是从3月31日到10月31日
const_data.obs_normal_y = table_obs(22:215, 1);
const_data.obs_normal_m = table_obs(22:215, 2);
const_data.obs_normal_e = table_obs(22:215, 3);
const_data.obs_critical_y = table_obs(1:215, 5);   %从3月31日开始
const_data.obs_critical_m = table_obs(22:215, 6);
const_data.obs_critical_e = table_obs(22:215, 7);
const_data.obs_out_y      = table_obs(22:215, 13);
const_data.obs_out_m      = table_obs(22:215, 14);
const_data.obs_out_e      = table_obs(22:215, 15);


% ====================== 4 严格基于先验的 54×54 完整协方差 ======================
block_cov = cell(n_blocks, 1);
block_scale = ones(n_blocks, 1);

fprintf('初始化 54*54 先验协方差（严格使用先验方差）...\n');
tic;

n = n_params;
Cov = zeros(n, n);

for i = 1:n
    Cov(i,i) = init_var(i); 
end

prior_correlation = 0.001; 
for i = 1:n
    for j = i+1:n
        Cov(i,j) = prior_correlation * sqrt(Cov(i,i)) * sqrt(Cov(j,j));
        Cov(j,i) = Cov(i,j);
    end
end

for b = 1:n_blocks
    idx = blocks{b};
    block_cov{b} = Cov(idx, idx);
end

toc;
fprintf('✅ 先验协方差初始化完成！\n');

n_chains = Para_stat.n_chains;

% if isempty(gcp('nocreate'))
%     parpool('local', min(n_chains, feature('numcores')));
% end

% ====================== 6. 多链核心迭代 ======================
x_cell = cell(n_chains, 1);
LPr_cell = cell(n_chains, 1);
llh_smooth_cell = cell(n_chains, 1);
log_prior_vec_cell = cell(n_chains, 1);
converge_flag_cell = cell(n_chains, 1);
converge_step_cell = cell(n_chains, 1);
llh_std_cell = cell(n_chains, 1);
accept_ratio_history_cell = cell(n_chains, 1); % ✅ 修复：初始化

 parfor chain_idx = 1:n_chains 

    % for chain_idx = 1:n_chains 

    x_chain = zeros(nsteps, n_params);
    LPr_chain = zeros(nsteps, 1);
    llh_smooth_chain = zeros(nsteps, 1);
    log_prior_vec_chain = zeros(nsteps, 1);
    llh_std_chain = zeros(nsteps, 1);
    
    local_block_cov = block_cov;
    local_block_scale = ones(n_blocks, 1);
    block_accept_count = zeros(n_blocks, 1);
    block_accept_window = zeros(n_blocks, 1);
    
    pp_chain = init;
    pp_chain = max(pp_chain, lb);
    pp_chain = min(pp_chain, ub);
    x_chain(1,:) = pp_chain;

    % ========== 【修复】每个链独立接受率计数器 ==========
    local_total_accept = 0;
    local_total_tries = 0;
    local_accept_ratio_history = zeros(nsteps, 1);
    local_accept_ratio_history(1) = 1.0;

    % current_llh = -getNegLLH_poisson_1(pp_chain, x_name, SVEIHR, para, const_data);
      current_llh = -getNegLLH_NB_poisson(pp_chain, x_name, SVEIHR, para, const_data);

    current_log_prior = sum(arrayfun(@(i) log(Priors{i}(pp_chain(i))), 1:n_params));
    %计算当前参数向量 pp_chain 的对数先验概率密度（假设各参数的先验分布相互独立）


    LPr_chain(1,1) = current_llh;
    llh_smooth_chain(1,1) = current_llh;
    log_prior_vec_chain(1,1) = current_log_prior;
    llh_std_chain(1,1) = 0;
    
    current_params = x_chain(1, :);

    % ========== 主采样循环 ==========
    for t = 2:nsteps
        
        for b = 1:n_blocks
            idx = blocks{b};
            n_b = length(idx);
            theta0_block = current_params(idx);
            
            cov_mat = local_block_cov{b} * local_block_scale(b);
            theta_prop_block = mvnrnd(theta0_block, cov_mat);   % 从多元正态分布中随机抽取一个样本
            
            for j = 1:n_b
                p = idx(j);
                if theta_prop_block(j) < lb(p) || theta_prop_block(j) > ub(p)
                    theta_prop_block(j) = theta0_block(j);
                end
            end
            

         %=====新增块内7,8,9乘积约束=====
         cond1 = theta_prop_block(7) * theta_prop_block(9) < 1;
         cond2 = theta_prop_block(8) * theta_prop_block(9) < 1;
         if ~(cond1 && cond2)
          % 约束不满足，整块无效，回退原始块参数
          theta_prop_block = theta0_block;
        end



            proposal_params = current_params;
            proposal_params(idx) = theta_prop_block;
            
               
            % prop_log_llh = -getNegLLH_poisson_1(proposal_params, x_name, SVEIHR, para, const_data);
            prop_log_llh = -getNegLLH_NB_poisson(proposal_params, x_name, SVEIHR, para, const_data);
            
            prop_log_prior = current_log_prior;
            for j = 1:n_b
                p = idx(j);
                prop_log_prior = prop_log_prior - log(Priors{p}(current_params(p))) + log(Priors{p}(proposal_params(p)));
            end
            
            log_accept = (prop_log_llh + prop_log_prior) - (current_llh + current_log_prior);
            if log(rand()) < min(log_accept, 0)
                current_params = proposal_params;
                current_llh = prop_log_llh;
                current_log_prior = prop_log_prior;
                block_accept_count(b) = block_accept_count(b) + 1;
            end
            block_accept_window(b) = block_accept_window(b) + 1;
        end

        % ========== 【修复】正确接受率计算 ==========
        step_accept = sum(block_accept_count);
        local_total_accept = local_total_accept + step_accept;
        local_total_tries = local_total_tries + n_blocks;
        ar = local_total_accept / local_total_tries;
        local_accept_ratio_history(t) = ar;

        % 自适应缩放
        if ar > 0.30
            local_block_scale = local_block_scale * 1.05;
        elseif ar < 0.15
            local_block_scale = local_block_scale * 0.95;
        end
        
        % 重置计数器
        block_accept_count = zeros(n_blocks, 1);
        block_accept_window = zeros(n_blocks, 1);

        % 更新轨迹
        x_chain(t, :) = current_params;
        LPr_chain(t,1) = current_llh;
        log_prior_vec_chain(t,1) = current_log_prior;
        
        llh_smooth_chain(t,1) = current_llh;
        
        if t >= 50
            llh_std_chain(t) = std(LPr_chain(max(1, t-50):t, 1));
        else
            llh_std_chain(t) = std(LPr_chain(1:t, 1));
        end


 % 在输出进度的位置
if chain_idx == 1 && rem(t, output_interval) == 0  
    fprintf('链%d - 迭代:%d | LLH:%.2f | 接受率:%.1f%%\n', ...
        chain_idx, t, current_llh, ar*100);
end

    end


    % 保存结果
    x_cell{chain_idx} = x_chain;
    LPr_cell{chain_idx} = LPr_chain;
    llh_smooth_cell{chain_idx} = llh_smooth_chain;
    log_prior_vec_cell{chain_idx} = log_prior_vec_chain;
    converge_flag_cell{chain_idx} = false;
    converge_step_cell{chain_idx} = nsteps;
    llh_std_cell{chain_idx} = llh_std_chain;
    accept_ratio_history_cell{chain_idx} = local_accept_ratio_history; % ✅ 修复

end

% ====================== 7. 合并多链结果 ======================
x_all_chains = zeros(n_chains, nsteps, n_params);
LPr_all_chains = zeros(n_chains, nsteps);
llh_smooth_all_chains = zeros(n_chains, nsteps);
log_prior_vec_all_chains = zeros(n_chains, nsteps);
llh_std_all_chains = zeros(n_chains, nsteps);
accept_ratio_all_chains = zeros(n_chains, nsteps); % ✅ 修复
converge_step_all_chains = nsteps * ones(n_chains, 1);

for chain_idx = 1:n_chains
    x_all_chains(chain_idx, :, :) = x_cell{chain_idx};
    LPr_all_chains(chain_idx, :) = LPr_cell{chain_idx}(:,1);
    llh_smooth_all_chains(chain_idx, :) = llh_smooth_cell{chain_idx}(:,1);
    log_prior_vec_all_chains(chain_idx, :) = log_prior_vec_cell{chain_idx}(:,1);
    llh_std_all_chains(chain_idx, :) = llh_std_cell{chain_idx}(:,1);
    converge_step_all_chains(chain_idx) = converge_step_cell{chain_idx};
    accept_ratio_all_chains(chain_idx, :) = accept_ratio_history_cell{chain_idx}(:,1); % ✅ 修复

end

% ====================== 8. 计算全局收敛 ======================
fprintf('正在自动寻找收敛起始步...\n');
R_hat_threshold = 1.1;
CHECK_INTERVAL = 1000;

global_converge_flag = false;
global_converge_step = nsteps;

start_check_step = burnIn + CHECK_INTERVAL;
if start_check_step >= nsteps
    start_check_step = burnIn + 1;
end

for check_step = start_check_step:CHECK_INTERVAL:nsteps
    cm = compute_convergence_metrics(x_all_chains, LPr_all_chains, check_step, n_chains, n_params);
       
    if all(cm.R_hat < R_hat_threshold)
        global_converge_step = check_step;
        global_converge_flag = true;
        break;
    end
end

if global_converge_flag
    fprintf('==================================================\n');
    fprintf('✅ 全局收敛已达成！\n');
    fprintf('✅ 收敛起始步 = %d\n', global_converge_step);
    fprintf('==================================================\n');
else
    fprintf('❌ 未达到全局收敛\n');
    global_converge_step = burnIn + 1;
end

converge_flag = global_converge_flag;
convergence_metrics = compute_convergence_metrics(x_all_chains, LPr_all_chains, burnIn, n_chains, n_params);

% ====================== 9. 全样本结果计算 ======================
noburnIn = max(burnIn + 1, 1);
x_combined = [];
LPr_combined = [];

for chain_idx = 1:n_chains
    x_chain_3d = x_all_chains(chain_idx, noburnIn:end, :);      
    x_chain = squeeze(x_chain_3d);
    if ndims(x_chain) == 1
        x_chain = reshape(x_chain, [], 1);
    end
    
    LPr_chain = LPr_all_chains(chain_idx, noburnIn:end);
    LPr_chain_col = reshape(LPr_chain, [], 1);
    
    x_combined = [x_combined; x_chain];
    LPr_combined = [LPr_combined; LPr_chain_col];
end

param_cols = x_combined;
for d = 1:size(param_cols,2)
    if ismember(d, idx_gt1)
        param_cols(:,d) = round(param_cols(:,d) * 100) / 100;
    else
        param_cols(:,d) = arrayfun(@(x) round_to_significant(x, 4), param_cols(:,d));
    end
end
x_combined = param_cols;

t1 = [x_combined, LPr_combined];
PosteriorSamples = array2table(t1, 'VariableNames', [x_name, 'LLH']);

% ====================== 11. 参数后验统计量 ======================
param_samples = table2array(PosteriorSamples(:,1:n_params)); 
ci_level = 0.95; 
alpha = 1 - ci_level;
meanvaribles = zeros(1, n_params);
param_var = zeros(1, n_params);
param_median = zeros(1, n_params); 
param_CI = zeros(n_params, 3); 

for d = 1:n_params
    theta0 = init(d);
    single_param_samples = param_samples(:, d);
    single_param_samples = single_param_samples(~isnan(single_param_samples));
    single_param_samples = single_param_samples(~isinf(single_param_samples));
    
    if isempty(single_param_samples)
        meanvaribles(d) = NaN;
        param_var(d) = NaN;
        param_median(d) = NaN;
        param_CI(d,:) = NaN;
        continue;
    end
    
    if length(single_param_samples) < 2
        meanvaribles(d) = theta0;
        param_var(d) = var(d);
        param_median(d) = theta0;
        param_CI(d,1) = theta0;
        param_CI(d,2) = theta0;
        param_CI(d,3) = 0;
    else
        meanvaribles(d) = mean(single_param_samples);
        param_var(d) = var(single_param_samples);
        param_median(d) = median(single_param_samples);
        
        q_vals = quantile(single_param_samples, [alpha/2, 1-alpha/2]);
        ci_lower = q_vals(1);
        ci_upper = q_vals(2);
        
        param_CI(d,1) = ci_lower;
        param_CI(d,2) = ci_upper;
        param_CI(d,3) = ci_upper - ci_lower;
    end
    
    if ismember(d, idx_gt1)
        meanvaribles(d) = round(meanvaribles(d) * 100) / 100;       
        param_median(d) = round(param_median(d) * 100) / 100;       
        param_CI(d,1) = round(param_CI(d,1) * 100) / 100;           
        param_CI(d,2) = round(param_CI(d,2) * 100) / 100;           
        param_CI(d,3) = round(param_CI(d,3) * 100) / 100;           
    else
        meanvaribles(d) = round_to_significant(meanvaribles(d), 4); 
        param_median(d) = round_to_significant(param_median(d), 4); 
        param_CI(d,1) = round_to_significant(param_CI(d,1), 4);     
        param_CI(d,2) = round_to_significant(param_CI(d,2), 4);     
        param_CI(d,3) = round_to_significant(param_CI(d,3), 4);     
    end
end

CI_table = table(x_name', meanvaribles', param_var', param_median', convergence_metrics.ESS', param_CI(:,1), param_CI(:,2), param_CI(:,3), ...
    'VariableNames', {'ParamName', 'PosteriorMean', 'PosteriorVar', 'PosteriorMedian', 'ESS', 'CI_Lower', 'CI_Upper', 'CI_Width'});

% ====================== 12. 汇总输出 ======================
llh_data = struct('llh_smooth', llh_smooth_all_chains, 'llh_raw', LPr_all_chains, 'llh_std', llh_std_all_chains, ...
    'accept_ratios', accept_ratio_all_chains, 'burnIn', burnIn, ...
    'global_converge_step', global_converge_step, 'global_converge_flag', global_converge_flag);

trace_data = struct('param_traces', x_all_chains, 'n_chains', n_chains, 'burnIn', burnIn, ...
    'converge_step_per_chain', converge_step_all_chains, 'global_converge_step', global_converge_step);

% ====================== 13. 收敛后样本结果 ======================
PosteriorSamples_converged = [];
CI_table_converged = [];
convergence_metrics_converged = [];
llh_data_converged = [];

if global_converge_flag && global_converge_step < nsteps
    fprintf('开始计算收敛后样本结果（收敛步：%d）\n', global_converge_step);
    
    x_combined_converged = [];
    LPr_combined_converged = [];

    for chain_idx = 1:n_chains
        x_chain_3d = x_all_chains(chain_idx, global_converge_step:end, :);      
        x_chain = squeeze(x_chain_3d);
        if ndims(x_chain) == 1
            x_chain = reshape(x_chain, [], 1);
        end
        
        LPr_chain = LPr_all_chains(chain_idx, global_converge_step:end);
        LPr_chain_col = reshape(LPr_chain, [], 1);
        
        x_combined_converged = [x_combined_converged; x_chain];
        LPr_combined_converged = [LPr_combined_converged; LPr_chain_col];
    end
    
    if ~isempty(x_combined_converged)
        param_cols_converged = x_combined_converged;
        for d = 1:size(param_cols_converged,2)
            if ismember(d, idx_gt1)
                param_cols_converged(:,d) = round(param_cols_converged(:,d) * 100) / 100;
            else
                param_cols_converged(:,d) = arrayfun(@(x) round_to_significant(x, 4), param_cols_converged(:,d));
            end
        end
        x_combined_converged = param_cols_converged;
        
        t1_converged = [x_combined_converged, LPr_combined_converged];
        PosteriorSamples_converged = array2table(t1_converged, 'VariableNames', [x_name, 'LLH']);
        
        convergence_metrics_converged = compute_convergence_metrics(x_all_chains, LPr_all_chains, global_converge_step-1, n_chains, n_params);
        
        param_samples_converged = table2array(PosteriorSamples_converged(:,1:n_params)); 
        meanvaribles_converged = zeros(1, n_params);
        param_var_converged = zeros(1, n_params);
        param_median_converged = zeros(1, n_params); 
        param_CI_converged = zeros(n_params, 3); 
        
        for d = 1:n_params
            single_param_samples = param_samples_converged(:, d);
            single_param_samples = single_param_samples(~isnan(single_param_samples));
            single_param_samples = single_param_samples(~isinf(single_param_samples));
            
            if isempty(single_param_samples)
                meanvaribles_converged(d) = NaN;
                param_var_converged(d) = NaN;
                param_median_converged(d) = NaN;
                param_CI_converged(d,:) = NaN;
                continue;
            end

            if length(single_param_samples) < 2
                meanvaribles_converged(d) = mean(single_param_samples);
                param_var_converged(d) = 0;
                param_median_converged(d) = mean(single_param_samples);
                param_CI_converged(d,1) = mean(single_param_samples);
                param_CI_converged(d,2) = mean(single_param_samples);
                param_CI_converged(d,3) = 0;
            else
                meanvaribles_converged(d) = mean(single_param_samples);
                param_var_converged(d) = var(single_param_samples);
                param_median_converged(d) = median(single_param_samples);
                
                q_vals = quantile(single_param_samples, [alpha/2, 1-alpha/2]);
                ci_lower = q_vals(1);
                ci_upper = q_vals(2);
                
                param_CI_converged(d,1) = ci_lower;
                param_CI_converged(d,2) = ci_upper;
                param_CI_converged(d,3) = ci_upper - ci_lower;
            end

            if ismember(d, idx_gt1)
                meanvaribles_converged(d) = round(meanvaribles_converged(d) * 100) / 100;       
                param_median_converged(d) = round(param_median_converged(d) * 100) / 100;       
                param_CI_converged(d,1) = round(param_CI_converged(d,1) * 100) / 100;           
                param_CI_converged(d,2) = round(param_CI_converged(d,2) * 100) / 100;           
                param_CI_converged(d,3) = round(param_CI_converged(d,3) * 100) / 100;           
            else
                meanvaribles_converged(d) = round_to_significant(meanvaribles_converged(d), 4); 
                param_median_converged(d) = round_to_significant(param_median_converged(d), 4); 
                param_CI_converged(d,1) = round_to_significant(param_CI_converged(d,1), 4);     
                param_CI_converged(d,2) = round_to_significant(param_CI_converged(d,2), 4);     
                param_CI_converged(d,3) = round_to_significant(param_CI_converged(d,3), 4);     
            end
        end
        
        CI_table_converged = table(x_name', meanvaribles_converged', param_var_converged', param_median_converged', convergence_metrics_converged.ESS', ...
            param_CI_converged(:,1), param_CI_converged(:,2), param_CI_converged(:,3), ...
            'VariableNames', {'ParamName', 'PosteriorMean_Converged', 'PosteriorVar_Converged', 'PosteriorMedian_Converged', ...
            'ESS_Converged', 'CI_Lower_Converged', 'CI_Upper_Converged', 'CI_Width_Converged'});
        
        llh_data_converged = struct('llh_smooth', llh_smooth_all_chains(:, global_converge_step:end), ...
            'llh_raw', LPr_all_chains(:, global_converge_step:end), ...
            'llh_std', llh_std_all_chains(:, global_converge_step:end), ...
            'converge_step', global_converge_step, 'burnIn', burnIn);
    end
end

% 清理并行池

delete(gcp('nocreate'));

end






%% ====================== 子函数 ======================
function convergence_metrics = compute_convergence_metrics(x_all_chains, LPr_all_chains, start_step, n_chains, n_params)
    convergence_metrics = struct();
    n_steps_total = size(x_all_chains, 2);
    R_hat_threshold = 1.1;
    
    T = n_steps_total - start_step;
    if T < 10
        convergence_metrics.R_hat = NaN(1, n_params);
        convergence_metrics.ESS = NaN(1, n_params);
        convergence_metrics.CV_LLH = NaN;
        return;
    end

    % R-hat
    R_hat = zeros(1, n_params);
    for d = 1:n_params
        chain_samples = zeros(T, n_chains);
        for c = 1:n_chains
            chain_samples(:,c) = x_all_chains(c, start_step+1:end, d);
        end
        [m, n] = size(chain_samples);
        if m < 2
            R_hat(d) = 1.0;
            continue;
        end
        chain_means = mean(chain_samples, 1);
        overall_mean = mean(chain_means);
        B = m/(n-1) * sum((chain_means - overall_mean).^2);
        W = mean(var(chain_samples, 0, 1));
        W = max(W, 1e-8);
        var_hat = (m-1)/m * W + B/m;
        R_hat(d) = sqrt(var_hat / W);
    end
    convergence_metrics.R_hat = R_hat;
    convergence_metrics.R_hat_threshold = R_hat_threshold;

    % ESS
    ess_values = zeros(1, n_params);
    for d = 1:n_params
        chains = cell(n_chains, 1);
        min_len = inf;
        for c = 1:n_chains
            s = x_all_chains(c, start_step+1:end, d);
            s = s(~isnan(s) & ~isinf(s));
            chains{c} = s;
            min_len = min(min_len, length(s));
        end
        if min_len < 10
            ess_values(d) = NaN;
            continue;
        end
        ess_values(d) = multi_chain_ess(chains);
    end
    convergence_metrics.ESS = ess_values;

    % CV_LLH
    cv_all = [];
    for c = 1:n_chains
        llh_chain = LPr_all_chains(c, start_step+1:end);
        m_llh = mean(llh_chain);
        if abs(m_llh) < 1e-6
            cv = 0;
        else
            cv = std(llh_chain) / abs(m_llh);
        end
        cv_all = [cv_all, cv];
    end
    convergence_metrics.CV_LLH = mean(cv_all);
end

function ess = multi_chain_ess(chains)
    n_chains = length(chains);
    min_len = min(cellfun(@length, chains));
    for c = 1:n_chains
        chains{c} = chains{c}(1:min_len);
    end
    N = min_len;
    maxlag = min(N-1, floor(10 * log10(N)));
    if maxlag < 1
        ess = n_chains * N;
        return;
    end
    rho_sum = zeros(maxlag, 1);
    
    for c = 1:n_chains
        x = chains{c}(:);           % 强制转为列向量
        x = x - mean(x);
        var_x = mean(x.^2);
        for lag = 1:maxlag
            % 关键修正：使用点乘求和，而不是转置相乘
            num = sum(x(1:end-lag) .* x(lag+1:end)) / (N - lag);
            rho_sum(lag) = rho_sum(lag) + num / var_x;
        end
    end
    rho = rho_sum / n_chains;
    
    % 截断到第一个负值
    idx = find(rho < 0, 1);
    if ~isempty(idx)
        rho = rho(1:idx-1);
    end
    
    ess = (n_chains * N) / (1 + 2 * sum(rho));
    ess = max(ess, 1);
end

function y = round_to_significant(x, n)
    if x == 0
        y = 0;
        return;
    end
    expo = floor(log10(abs(x)));
    scale = 10^(n - 1 - expo);
    y = round(x * scale) / scale;
end



% function log_post = log_conditional_posterior(x, p_idx, params_fixed, ...
%     Priors, x_name, SVEIHR, para, const_data, init)
%     params = params_fixed;
%     params(p_idx) = x;
% 
%     log_prior = log(Priors{p_idx}(x));
% 
%     mu_p = init(p_idx);
%     shrink = 2;
%     log_prior = log_prior - shrink * (x - mu_p).^2;
% 
%     log_likelihood = -getNegLLH_poisson_1(params, x_name, SVEIHR, para, const_data);
%     log_post = log_prior + log_likelihood;
% end

function b = find_block(p_idx, blocks)
    for i = 1:length(blocks)
        if any(blocks{i} == p_idx)
            b = i;
            return;
        end
    end
end

function idx = find_index(p_idx, blocks)
    for i = 1:length(blocks)
        idx_in_block = find(blocks{i} == p_idx);
        if ~isempty(idx_in_block)
            idx = idx_in_block;
            return;
        end
    end
end