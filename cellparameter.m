%% run_three_figures_only.m
% 只输出三张图:
% 图1: 2×2 峰值相关 (T1,T2 peak vs I,V peak)
% 图2: 1×2 清除时间相关 (T1 peak vs t_clear, T2 peak vs t_clear)
% 图3: 1×2 病毒AUC相关 (T1 peak vs AUC_V, T2 peak vs AUC_V)

clear; clc; close all;

%% ========================
% 1) 参数
% ========================
params = struct( ...
    'lambda_H', 500, 'tau', 1.03*10^-5, 'delta_H', 0.001, ...
    'r_C', 0.007, 'delta_I', 1.2, 'n', 1.58, 'r_A', 0.004, 'delta_V', 1, ...
    'lambda_D',1 ,'alpha_D', 0.1, 'delta_D',0.001,  ...
    'delta_DM', 0.5,'beta_D1', 0.2,'beta_D2',0.2, ...
    'lambda_0', 2, 'alpha_1', 0.01, 'alpha_2', 0.01, 'alpha_R', 0.01, 'delta_0', 0.002, ...
    'beta_11', 0.3,  'beta_12', 0.2, 'beta_13',0.2, 'delta_1', 0.2, ...
    'beta_20', 0.2, 'beta_21', 0.3,  'beta_22', 0.2, 'beta_23',0.2, 'delta_2', 0.1, ...
    'beta_R',0.3,'delta_R', 0.2, ...
    'lambda_C', 2, 's_1', 9.52*10^-5, 'alpha_C',0.3, 'delta_C', 0.002, 'delta_CA', 0.2, ...
    'lambda_B',2, 's_2', 3*10^-4, 's_3',0.05,'alpha_Bstar',0.2, ...
    'alpha_B',0.3, 'delta_B', 0.002, 'delta_Bstar',10, 'delta_BA', 0.3, ...
    'pi_A', 0.06, 'delta_A', 0.04, ...
    'alpha_F',0.293,'delta_F',2.16,  'K_F',15, ...
    'alpha_I4',0.007998,'alpha_I4star',0.0, 'delta_I4', 19.53, 'K_I4',1,  ...
    'alpha_I2',0.0267,'alpha_I2star',0.0, 'delta_I2', 2.376,  'K_I2', 4, ...
    'alpha_I12',0.02,'delta_I12',1.38, 'K_I12',5, ...
    'alpha_I10',4.43*10^-3,'alpha_I10star',0.0079,'delta_I10',8.32 , 'K_I10',2, ...
    'alpha_G',1.3367*10^-4,'alpha_Gstar',0.0, 'delta_G',6.12, 'K_G',5, ...
    'beta_F',2,'beta_G',2,'beta_I4',2,'beta_I12',2 ...
);

%% ========================
% 2) 初始条件与时间范围
% ========================
y0 = [500000, 0, 10, 1000, 0, 1000, 0, 0, 1000, 0, 0, 1000, 0, 0, 0, 19.65, 11.42, 6.44, 1.32, 3.69, 3.62]';
tspan = [0 100];

%% ========================
% 3) Monte Carlo 设置
% ========================
N = 80;                 % 你嫌慢就先用80, 需要更稳再加大
rng(7);

clipFactor = [0.3 3];

cv_th   = 0.20;
cv_prod = 0.25;
cv_K    = 0.20;
cv_beta = 0.25;

Vthr = 1;                 % 清除阈值
useEarlyStop = true;      % true 更快, AUC积分到停止时间
                           % false 更慢, AUC积分到tspan终点

% 仅免疫端扰动字段
thFields   = {'alpha_1','alpha_2','alpha_R','beta_11','beta_20','beta_21','beta_R'};
prodFields = {'alpha_F','alpha_I2','alpha_I2star','alpha_I4','alpha_I4star','alpha_I10','alpha_I10star','alpha_I12','alpha_G','alpha_Gstar'};
KFields    = {'K_F','K_I2','K_I4','K_I10','K_I12','K_G'};
betaFields = {'beta_F','beta_G','beta_I4','beta_I12','beta_12','beta_13','beta_22','beta_23','beta_D1','beta_D2'};

%% ========================
% 4) 求解器设置
% ========================
if useEarlyStop
    opts = odeset('RelTol',1e-3,'AbsTol',1e-6,'Events',@(t,y) stop_when_V_cleared(t,y,Vthr));
else
    opts = odeset('RelTol',1e-3,'AbsTol',1e-6);
end

%% ========================
% 5) 运行并提取指标
% ========================
T1_peak = nan(N,1);
T2_peak = nan(N,1);
I_peak  = nan(N,1);
V_peak  = nan(N,1);
t_clear = nan(N,1);
AUC_V   = nan(N,1);

for k = 1:N
    pk = params;

    pk = perturb_fields_lognormal(pk, thFields,   cv_th,   clipFactor);
    pk = perturb_fields_lognormal(pk, prodFields, cv_prod, clipFactor);
    pk = perturb_fields_lognormal(pk, KFields,    cv_K,    clipFactor);
    pk = perturb_fields_lognormal(pk, betaFields, cv_beta, clipFactor);

    try
        if useEarlyStop
            [t_k, y_k, te, ~, ~] = ode15s(@(t,y) fullmodel(t,y,pk), tspan, y0, opts);
        else
            [t_k, y_k] = ode15s(@(t,y) fullmodel(t,y,pk), tspan, y0, opts);
            te = [];
        end
    catch
        continue;
    end

    T1_peak(k) = max(y_k(:,8));
    T2_peak(k) = max(y_k(:,11));
    I_peak(k)  = max(y_k(:,2));
    V_peak(k)  = max(y_k(:,3));

    if ~isempty(te)
        t_clear(k) = te(1);
    end

    AUC_V(k) = trapz(t_k, y_k(:,3));
end

%% ========================
% 图1: 2×2 峰值相关
% ========================
mask_peak = isfinite(T1_peak) & isfinite(T2_peak) & isfinite(I_peak) & isfinite(V_peak);
T1p = T1_peak(mask_peak);
T2p = T2_peak(mask_peak);
Ip  = I_peak(mask_peak);
Vp  = V_peak(mask_peak);

figure;

subplot(2,2,1);
scatter(T1p, Ip, 35, 'filled'); grid on;
xlabel('T1 peak'); ylabel('I peak'); title('T1 peak vs I peak');
add_fit_and_stats(T1p, Ip);

subplot(2,2,2);
scatter(T1p, Vp, 35, 'filled'); grid on;
xlabel('T1 peak'); ylabel('V peak'); title('T1 peak vs V peak');
add_fit_and_stats(T1p, Vp);

subplot(2,2,3);
scatter(T2p, Ip, 35, 'filled'); grid on;
xlabel('T2 peak'); ylabel('I peak'); title('T2 peak vs I peak');
add_fit_and_stats(T2p, Ip);

subplot(2,2,4);
scatter(T2p, Vp, 35, 'filled'); grid on;
xlabel('T2 peak'); ylabel('V peak'); title('T2 peak vs V peak');
add_fit_and_stats(T2p, Vp);

%% ========================
% 图2: 清除时间相关(合并为一张 1×2)
% ========================
figure;

mask_clear_T1 = isfinite(T1_peak) & isfinite(t_clear);
T1c = T1_peak(mask_clear_T1);
Tc1 = t_clear(mask_clear_T1);

subplot(1,2,1);
scatter(T1c, Tc1, 35, 'filled'); grid on;
xlabel('T1 peak'); ylabel('t_{clear}');
title(sprintf('T1 peak vs t_{clear} (V_{thr}=%.3g)', Vthr));
add_fit_and_stats(T1c, Tc1);

mask_clear_T2 = isfinite(T2_peak) & isfinite(t_clear);
T2c = T2_peak(mask_clear_T2);
Tc2 = t_clear(mask_clear_T2);

subplot(1,2,2);
scatter(T2c, Tc2, 35, 'filled'); grid on;
xlabel('T2 peak'); ylabel('t_{clear}');
title(sprintf('T2 peak vs t_{clear} (V_{thr}=%.3g)', Vthr));
add_fit_and_stats(T2c, Tc2);

%% ========================
% 图3: AUC_V相关(合并为一张 1×2)
% ========================
mask_auc = isfinite(AUC_V) & isfinite(T1_peak) & isfinite(T2_peak);
T1a = T1_peak(mask_auc);
T2a = T2_peak(mask_auc);
Ava = AUC_V(mask_auc);

figure;

subplot(1,2,1);
scatter(T1a, Ava, 35, 'filled'); grid on;
xlabel('T1 peak'); ylabel('AUC_V');
if useEarlyStop
    title('T1 peak vs AUC_V (integrate to t_{stop})');
else
    title('T1 peak vs AUC_V (integrate to t_{end})');
end
add_fit_and_stats(T1a, Ava);

subplot(1,2,2);
scatter(T2a, Ava, 35, 'filled'); grid on;
xlabel('T2 peak'); ylabel('AUC_V');
if useEarlyStop
    title('T2 peak vs AUC_V (integrate to t_{stop})');
else
    title('T2 peak vs AUC_V (integrate to t_{end})');
end
add_fit_and_stats(T2a, Ava);

%% ========================
% 局部函数: 病毒清除事件
% ========================
function [value, isterminal, direction] = stop_when_V_cleared(~, y, Vthr)
    V = y(3);
    value = V - Vthr;
    isterminal = 1;
    direction  = -1;
end

%% ========================
% 局部函数: lognormal 乘法扰动
% ========================
function p = perturb_fields_lognormal(p, fields, cv, clipFactor)
    sigma = sqrt(log(1 + cv^2));
    for ii = 1:numel(fields)
        fn = fields{ii};
        baseVal = p.(fn);

        if baseVal == 0
            continue;
        end
        if ~(baseVal > 0)
            error('字段 %s 不是正数，无法做乘法扰动，当前=%g', fn, baseVal);
        end

        factor = exp(sigma * randn() - 0.5 * sigma^2);
        factor = min(max(factor, clipFactor(1)), clipFactor(2));
        p.(fn) = baseVal * factor;
    end
end

%% ========================
% 局部函数: 拟合线 + Pearson r,p 标注
% ========================
function add_fit_and_stats(x, y)
    x = x(:); y = y(:);
    m = isfinite(x) & isfinite(y);
    x = x(m); y = y(m);

    if numel(x) < 2
        text(0.02,0.98,'N<2','Units','normalized','HorizontalAlignment','left','VerticalAlignment','top');
        return;
    end

    [R,P] = corrcoef(x,y);
    r = R(1,2);
    p = P(1,2);

    hold on;
    pf = polyfit(x,y,1);
    xx = linspace(min(x), max(x), 200);
    yy = polyval(pf, xx);
    plot(xx, yy, 'LineWidth', 1.3);
    hold off;

    text(0.02,0.98, sprintf('r=%.4f, p=%.3g, N=%d', r, p, numel(x)), ...
        'Units','normalized','HorizontalAlignment','left','VerticalAlignment','top');
end

