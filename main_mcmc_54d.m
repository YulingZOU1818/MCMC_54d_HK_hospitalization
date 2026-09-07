
% ====================== 1. 基础参数配置 ======================
para = initial_parameter_54d();
nsteps = 600;                  
burnIn = 100;   
rng('shuffle');
main_seed = rng;  % 记录主种子（可选）
% ====================== 2. 初始化模型参数（适配拆分估参） ======================

[Para_stat] = initial_model_block_54d_1(nsteps);     %先验换成有界正态分布
Para_stat.nsteps = nsteps;
Para_stat.burnIn = burnIn;
Para_stat.para = para;
Para_stat.SVEIHR = @SVEIHR_54;  % 模型函数句柄
Para_stat.n_chains = 24;  % 多链配置

% ====================== 3. 加载观测数据并运行MCMC（关键：接收新增输出） ======================
load('observed.mat');
tic; % 计时开始

[PosteriorSamples,PriorPoint,converge_flag, CI_table, convergence_metrics, llh_data, trace_data, ...
    PosteriorSamples_converged, CI_table_converged, convergence_metrics_converged, llh_data_converged] = runMCMC_blocks_sampling_54d(Para_stat);

% [PosteriorSamples,PriorPoint,converge_flag, CI_table, convergence_metrics, llh_data, trace_data, ...
%     PosteriorSamples_converged, CI_table_converged, convergence_metrics_converged, llh_data_converged] = runMCMC_blocks_sampling_48d_Laplace_1(Para_stat);
% % ====================== 4. 运行耗时与迭代数输出 ======================
elapsed_time = toc;  % 计算总运行时间
disp(['Total running time: ', num2str(elapsed_time, '%.2f'), ' seconds']);  % 输出运行时间
disp(['Total number of iterations: ', num2str(nsteps)]);

% ====================== 5. 保存系统参数（扩展新增输出） ======================

sys_para.PosteriorSamples = PosteriorSamples;
sys_para.PriorPoint = PriorPoint;
sys_para.converge_flag=converge_flag;
sys_para.CI_table = CI_table;
sys_para.convergence_metrics = convergence_metrics;
sys_para.llh_data = llh_data;
sys_para.trace_data = trace_data;


sys_para.PosteriorSamples_converged=PosteriorSamples_converged;
sys_para.CI_table_converged=CI_table_converged;
sys_para.convergence_metrics_converged=convergence_metrics_converged;
sys_para.llh_data_converged=llh_data_converged;

sys_para.burnIn = burnIn;
sys_para.PriorMeta = Para_stat.Prior;
sys_para.nsteps = nsteps;
sys_para.elapsed_time = elapsed_time;


% ====================== 6. 调用可视化函数（传入所有新增参数，适配维度） ======================
mcmc_posterior_hist_convergence_54d(PosteriorSamples, CI_table, convergence_metrics, llh_data, trace_data, ...
    PosteriorSamples_converged, CI_table_converged, convergence_metrics_converged, llh_data_converged);

% ====================== 7. 额外：输出核心收敛指标汇总 ======================
fprintf('\n=====================================\n');
fprintf('核心收敛指标汇总：\n');

if converge_flag
    llh_converge_status = '已收敛';
else
    llh_converge_status = '未收敛';
end
fprintf('1. LLH收敛状态：%s\n', llh_converge_status);
fprintf('2. 平均ESS值：%.2f（阈值：%d）\n', ...
    mean(convergence_metrics.ESS), 400);
fprintf('3. 平均R-hat值：%.3f（阈值：%.2f）\n', ...
    mean(convergence_metrics.R_hat), 1.1);
fprintf('4. 参数均值稳定性：%.4f（阈值：%.4f）\n', ...
    convergence_metrics.CV_LLH, 0.05);
fprintf('=====================================\n');