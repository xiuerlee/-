%% baseline_scan_singlecompartment_ratioFromData.m
clear; clc;

%% 1. 参数设置（和你原来的完全一样）
params = struct( ...
    'lambda_0', 4, 'alpha_1', 0.3, 'alpha_2', 0.3, 'alpha_R', 0.3, 'delta_0', 0.24, ...
    'beta_11', 1.8,  'beta_13', 3, 'beta_14', 3, 'delta_1', 0.24, ...
    'beta_20', 0.6, 'beta_21', 1.8,  'beta_23', 3, 'beta_24', 3, 'delta_2', 0.12, ...
    'beta_R', 1.8, 'delta_R', 0.25, ...
    'alpha_F', 1.6, 'alpha_Fstar', 0.16, 'delta_F', 2.16,  'K_F', 10, 'K_Fd', 10, ...
    'alpha_I4', 0.3, 'alpha_I4star', 0.03, 'delta_I4', 3,    'K_4', 3,  'K_4d', 3, ...
    'alpha_I2', 0.5, 'alpha_I2star', 0.05, 'delta_I2', 2.376,'K_2', 12, ...
    'alpha_I12star', 0.6, 'delta_I12', 1.38, 'K_12', 10, 'K_12d', 10, ...
    'alpha_I10star', 0.3, 'alpha_I10', 0.03, 'delta_I10', 8.32, 'K_10', 3, ...
    'alpha_G', 0.3,  'alpha_Gstar', 0.03, 'delta_G', 10,   'K_G', 3, 'K_Gd', 3, ...
    'DM', 50, 'B_F', 0, 'B_I2', 0, 'B_I4', 0, 'B_I10', 0, 'B_G', 0);

%% 2. 初始条件相关
T0_init    = 4/0.24;   % T0 初始（感染前稳态）
I12_base0  = 65.2;     % I12 固定背景
tspan      = [0 50];   % 模拟时间

%% 3. baseline 扫描列表
baseline_list = [0, 0.05, 0.1, 0.2, 0.3];   
nB = numel(baseline_list);

%% 4. 用你给的 baseline level 比例来当作 ratio
%  仅使用比例关系：F:I10:G:I2:I4 = 160:70:70:30:20
F_base   = 16;
I10_base = 7;
G_base   = 7;
I2_base  = 3;
I4_base  = 2;

% 选一个整体缩放因子（只影响绝对强度，不改变比例）
% 这里让 F 的 ratio = 1，其它按比例缩放
scale = 1 / F_base;

ratio_F   = F_base   * scale;   % = 1
ratio_I10 = I10_base * scale;   % = 7/16
ratio_G   = G_base   * scale;   % = 7/16
ratio_I2  = I2_base  * scale;   % = 3/16
ratio_I4  = I4_base  * scale;   % = 2/16


%% 5. 结果预分配
T1_peak   = zeros(nB,1);
T1_tpeak  = zeros(nB,1);
T2_peak   = zeros(nB,1);
T2_tpeak  = zeros(nB,1);
R_peak    = zeros(nB,1);
R_tpeak   = zeros(nB,1);

t_all = cell(nB,1);
y_all = cell(nB,1);

%% 6. baseline 扫描主循环
for k = 1:nB
    B = baseline_list(k);

    %=== 每个细胞因子的 baseline 输入项（只用比例）===
    B_F   = ratio_F   * B;
    B_I2  = ratio_I2  * B;
    B_I4  = ratio_I4  * B;
    B_I10 = ratio_I10 * B;
    B_G   = ratio_G   * B;

    params.B_F   = B_F;
    params.B_I2  = B_I2;
    params.B_I4  = B_I4;
    params.B_I10 = B_I10;
    params.B_G   = B_G;

    %=== 初值用 B/delta（对应在当前 baseline 输入下的稳态近似）===
    y0 = zeros(10,1);
    y0(1) = T0_init;                 % T0
    y0(2) = 0;                       % R
    y0(3) = 0;                       % T1
    y0(4) = 0;                       % T2

    y0(5)  = B_F   / params.delta_F;    % F baseline
    y0(6)  = B_I2  / params.delta_I2;   % I2 baseline
    y0(7)  = B_I4  / params.delta_I4;   % I4 baseline
    y0(8)  = B_I10 / params.delta_I10;  % I10 baseline
    y0(9)  = I12_base0;                 % I12
    y0(10) = B_G   / params.delta_G;    % G baseline

    %=== 求解 ODE ===
    odefun = @(t,y) model_Tcells2(t, y, params);
    [t, y] = ode45(odefun, tspan, y0);

    t_all{k} = t;
    y_all{k} = y;

    [T1_peak(k), idx1] = max(y(:,3));   
    T1_tpeak(k)        = t(idx1);

    [T2_peak(k), idx2] = max(y(:,4));   
    T2_tpeak(k)        = t(idx2);

    [R_peak(k), idxR]  = max(y(:,2));  
    R_tpeak(k)         = t(idxR);
end

%% 7. 打印结果
fprintf('\n=== Baseline 扫描结果（单仓室，使用给定比例作为 ratio）===\n');
fprintf('   B      T1_peak   t_T1    T2_peak   t_T2    R_peak   t_R\n');
for k = 1:nB
    fprintf('%5.2f   %8.3g  %7.3g  %8.3g  %7.3g  %8.3g  %7.3g\n', ...
        baseline_list(k), ...
        T1_peak(k), T1_tpeak(k), ...
        T2_peak(k), T2_tpeak(k), ...
        R_peak(k),  R_tpeak(k));
end

%% 8. 画图
colors = lines(nB);

% T1
figure; hold on;
for k = 1:nB
    plot(t_all{k}, y_all{k}(:,3), 'LineWidth', 1.5, ...
        'Color', colors(k,:), ...
        'DisplayName', sprintf('B = %.2f', baseline_list(k)));
end
xlabel('Time'); ylabel('T_1');
title('T_1 trajectory under different baselines');
legend('Location','best'); grid on;

% T2
figure; hold on;
for k = 1:nB
    plot(t_all{k}, y_all{k}(:,4), 'LineWidth', 1.5, ...
        'Color', colors(k,:), ...
        'DisplayName', sprintf('B = %.2f', baseline_list(k)));
end
xlabel('Time'); ylabel('T_2');
title('T_2 trajectory under different baselines');
legend('Location','best'); grid on;

% R
figure; hold on;
for k = 1:nB
    plot(t_all{k}, y_all{k}(:,2), 'LineWidth', 1.5, ...
        'Color', colors(k,:), ...
        'DisplayName', sprintf('B = %.2f', baseline_list(k)));
end
xlabel('Time'); ylabel('R (Treg)');
title('R (Treg) trajectory under different baselines');
legend('Location','best'); grid on;

% F
figure; hold on;
for k = 1:nB
    plot(t_all{k}, y_all{k}(:,5), 'LineWidth', 1.5, ...
        'Color', colors(k,:), ...
        'DisplayName', sprintf('B = %.2f', baseline_list(k)));
end
xlabel('Time'); ylabel('F');
title('F trajectory under different baselines');
legend('Location','best'); grid on;

% I4
figure; hold on;
for k = 1:nB
    plot(t_all{k}, y_all{k}(:,7), 'LineWidth', 1.5, ...
        'Color', colors(k,:), ...
        'DisplayName', sprintf('B = %.2f', baseline_list(k)));
end
xlabel('Time'); ylabel('I4');
title('I4 trajectory under different baselines');
legend('Location','best'); grid on;
