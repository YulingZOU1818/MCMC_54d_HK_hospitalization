function [Para_stat] = initial_model_block_54d_1(nsteps)


   est_range_ids = [1,2,3,4,5,6,7,8,9];  

% 预设所有估参区间：1‑48原有8块，第9块是49‑54
est_ranges = {[1,6],[7,12],[13,18],[19,24],[25,30],[31,36],[37,42],[43,48],[49,54]};

% 合法性校验：现在支持 1‑9（一共9块，覆盖全部54参数）
if ~isvector(est_range_ids) || any(est_range_ids < 1) || any(est_range_ids > 9)
    error('est_range_ids必须是1‑9的数字，如[1:9]表示全部54个参数');
end

% 合并多个区间的参数索引
est_idx = [];
for id = est_range_ids
    current_range = est_ranges{id};
    current_idx = current_range(1):current_range(2);
    est_idx = [est_idx, current_idx];
end
est_idx = unique(est_idx);
fix_idx = setdiff(1:54, est_idx);


x_name_cell = {'\alpha^{\ity,non}',    '\alpha^{\itm,non}',     '\alpha^{\ite,non}',...
        '\alpha^{\ity,cr}',    '\alpha^{\itm,cr}',     '\alpha^{\ite,cr}', ...
        '\tau^{\ity,non}_0', '\tau^{\itm,non}_0',  '\tau^{\ite,non}_0',...
        '\tau^{\ity,cr}_0', '\tau^{\itm,cr}_0',  '\tau^{\ite,cr}_0', ...
        '\it{hp}^{\ity,non}_2',  '\it{hp}^{\itm,non}_2',   '\it{hp}^{\ite,non}_2',...
        '\it{hp}^{\ity,cr}_2',  '\it{hp}^{\itm,cr}_2',   '\it{hp}^{\ite,cr}_2', ...
        '\tau^{\ity,non}_2', '\tau^{\itm,non}_2',  '\tau^{\ite,non}_2',...
        '\tau^{\ity,cr}_2', '\tau^{\itm,cr}_2',  '\tau^{\ite,cr}_2', ...
        '\it{hp}^{\ity,non}_3',  '\it{hp}^{\itm,non}_3',   '\it{hp}^{\ite,non}_3',...
        '\it{hp}^{\ity,cr}_3',  '\it{hp}^{\itm,cr}_3',   '\it{hp}^{\ite,cr}_3', ...
        '\tau^{\ity,non}_3', '\tau^{\itm,non}_3',  '\tau^{\ite,non}_3',...
        '\tau^{\ity,cr}_3', '\tau^{\itm,cr}_3',  '\tau^{\ite,cr}_3',...
        '\omega^{\ity,non}_2', '\omega^{\itm,non}_2',  '\omega^{\ite,non}_2',...
        '\omega^{\ity,cr}_2', '\omega^{\itm,cr}_2',  '\omega^{\ite,cr}_2',...
        '\omega^{\ity,non}_3', '\omega^{\itm,non}_3',  '\omega^{\ite,non}_3',...
        '\omega^{\ity,cr}_3', '\omega^{\itm,cr}_3',  '\omega^{\ite,cr}_3',...
        '\it{ad}^{\ity,non}',  '\it{ad}^{\itm,non}',   '\it{ad}^{\ite,non}',...
        '\it{ad}^{\ity,cr}',  '\it{ad}^{\itm,cr}',   '\it{ad}^{\ite,cr}'};


    x_name = x_name_cell;

    % 2. 所有参数分布（无需修改）
    distr = cell(1, 54);
    distr(:) = {'Normal'};

 %% -----------3. 所有参数初始值（无需修改）-----------------
    x0 = [0.01, 0.02, 0.1, 4e-4, 15e-4, 0.005, 6, 9, 12, 8, 11, 18,...
          0.5,  0.4,  0.4,  0.9,  0.8,  0.70, 1, 1.5, 2.5, 2, 2.5, 5,...
          0.7,  0.8,  0.8,  0.95, 0.95, 0.95, 1, 2.5, 3.5, 2, 3.5, 5,...
          0.8, 0.6, 0.6,0.9,0.7,0.7,...
          0.85,0.6,0.6,0.95,0.8,0.7,...
          1,1,1,1,1,1];


%%--------- 4. 所有参数上下限（无需修改）-----------------
    lb = [0.0075, x0(2:5) * 0.2, 0, 4*ones(1,6),...
          0.2*ones(1,3),0.5*ones(1,3),0*ones(1,6),...
          0.6*ones(1,6),0*ones(1,6),...
         0.4*ones(1,6),0.6,0.4,0.4,0.6,0.5,0.5,0.5*ones(1,6)];
    ub = [x0(1:6) * 2, 16*ones(1,3),22*ones(1,3),...
               0.95*ones(1,6), 7*ones(1,6),...
               0.99*ones(1,6),7*ones(1,6),...
               0.99*ones(1,6),0.99*ones(1,6),1.5*ones(1,6)];

    % 5. 所有参数方差（无需修改）
var = zeros(1, 54); 

% var(1:3) = (x0(1:3).^2) .* (0.005^2);   %初始住院baseline  轻症alpha  上下1%
% var(4:6) = (x0(4:6).^2) .* (0.05^2);    %初始住院baseline  重症alpha  上下10%          
% var(7:12) = (x0(7:12).^2) .* (0.075^2); %初始住院天数       lambda    上下15%
% 
% var(13:18) = [(x0(13:15).^2) .* (0.01^2),(x0(16:18).^2) .* (0.075^2)]; % 第二剂疫苗保护力峰值 kappa 上下15%           
% var(19:24) = (x0(19:24).^2) .* (0.075^2);                     % 第二剂疫苗住院天数 lambda上下15%
% 
% var(25:30) = [(x0(25:27).^2) .* (0.01^2),(x0(28:30).^2) .* (0.075^2)];
% 
% var(31:36) = [(x0(31:33).^2) .* (0.01^2),(x0(34:36).^2) .* (0.075^2)];
% 
% var(37:48) = [(x0(37).^2) .* (0.05^2),(x0(38:39).^2) .* (0.005^2),...
%               (x0(40:43).^2) .* (0.05^2),(x0(44:45).^2) .* (0.005^2),(x0(46:48).^2) .* (0.05^2)];


var(1:3) = (x0(1:3).^2) .* (0.05^2);   %初始住院baseline  轻症alpha  上下10%
var(4:6) = (x0(4:6).^2) .* (0.05^2);    %初始住院baseline  重症alpha  上下10%   
var(7:12) = (x0(7:12).^2) .* (0.2^2); %初始住院天数       lambda    

var(13:18) = (x0(13:18).^2) .* (0.1^2); % 第二剂疫苗保护力峰值 kappa   
var(19:24) = (x0(19:24).^2) .* (0.2^2);  % 第二剂疫苗住院天数 lambda

var(25:30) = [(x0(25:27).^2) .* (0.1^2),(x0(28:30).^2) .* (0.1^2)];
var(31:36) = (x0(31:36).^2) .* (0.2^2);
var(37:48) = (x0(37:48).^2) .* (0.1^2);

var(49:54) = (x0(49:54).^2) .* (0.1^2);







    % ====================== 核心配置（自动适配，无需修改） ======================
    Para_stat.est_range_ids = est_range_ids;
    min_est_idx = min(est_idx);
    max_est_idx = max(est_idx);
    Para_stat.est_range = [min_est_idx, max_est_idx];
    Para_stat.est_idx = est_idx;
    Para_stat.fix_idx = fix_idx;
    Para_stat.fix_values = x0(fix_idx);
    Para_stat.total_param_num = 54;

    Para_stat.x0 = x0(est_idx);
    Para_stat.var = var(est_idx);
    Para_stat.lb = lb(est_idx);
    Para_stat.ub = ub(est_idx);
    Para_stat.est_x_name = x_name(est_idx);
    Para_stat.full_x_name = x_name;
    Para_stat.distr = distr(est_idx);
    Para_stat.idx_gt1 = find(Para_stat.x0 > 1);

    Para_stat.model = @SVEIHR;
    Prior = struct();
    PriorsPDF = {};
    for i = 1:length(est_idx)
        ori_idx = est_idx(i);
        Prior(i).init = x0(ori_idx);   
        Prior(i).name = char(x_name(ori_idx));
        Prior(i).distribution = char(distr(ori_idx));
        Prior(i).var = var(ori_idx);
        Prior(i).lb = lb(ori_idx);
        Prior(i).ub = ub(ori_idx);
        Prior(i).norm_mu = x0(ori_idx);
        Prior(i).norm_sd = sqrt(var(ori_idx))*0.2;
        % Prior(i).pdf = @truncate_normpdf;
        % PriorsPDF{i} = @(x) truncate_normpdf(x, Prior(i).norm_mu, Prior(i).norm_sd, Prior(i).lb, Prior(i).ub);

Prior(i).pdf = @(x) bounded_normal_pdf;
PriorsPDF{i} = @(x) bounded_normal_pdf(x, Prior(i).norm_mu, Prior(i).norm_sd, Prior(i).lb, Prior(i).ub);
% Prior(i).distribution = 'BoundedNormal';
   
    end
    Para_stat.Prior = Prior;
    Para_stat.PriorsPDF = PriorsPDF;

    fix_Prior = struct();
    for i = 1:length(fix_idx)
        ori_idx = fix_idx(i);
        fix_Prior(i).init = x0(ori_idx);
        fix_Prior(i).name = char(x_name(ori_idx));
        fix_Prior(i).distribution = 'Fixed';
        fix_Prior(i).value = x0(ori_idx);
    end
    Para_stat.fix_Prior = fix_Prior;

end
