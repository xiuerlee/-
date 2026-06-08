

clear; clc;

params = struct( ...
    'lambda_0', 4, 'alpha_1', 0.3, 'alpha_2', 0.3, 'alpha_R', 0.3, 'delta_0', 0.24, ...
    'beta_11', 1.8,  'beta_13', 3, 'beta_14', 3, 'delta_1', 0.24, ...
    'beta_20', 0.6, 'beta_21', 1.8,  'beta_23', 3, 'beta_24', 3, 'delta_2', 0.12, ...
    'beta_R', 1.8, 'delta_R', 0.25, ...
    'alpha_F', 1.6, 'alpha_Fstar', 0.16, 'delta_F', 2.16,  'K_F', 10, 'K_Fd', 10, ...
    'alpha_I4', 0.3, 'alpha_I4star', 0.03, 'delta_I4', 3, 'K_4', 3, 'K_4d', 3, ...
    'alpha_I2', 0.5, 'alpha_I2star', 0.05, 'delta_I2', 2.376,  'K_2', 12, ...
    'alpha_I12star', 0.6, 'delta_I12', 1.38, 'K_12', 10, 'K_12d', 10, ...
    'alpha_I10star', 0.3, 'alpha_I10', 0.03, 'delta_I10', 8.32 , 'K_10', 3, ...
    'alpha_G', 0.3, 'alpha_Gstar', 0.03, 'delta_G', 10, 'K_G', 3, 'K_Gd', 3, ...
    'DM', 50);

disp('Current parameters:');
disp(struct2table(params));

%% baseline & 初值（LN 和 PB）
B          = params.cyt_baseline;  % 统一 baseline（细胞因子）
T0_init    = 4/0.24;               % 你原来的 T0 初值
I12_base0  = 65.2;                 % 你原来的 I12_base0

% y = [T0_LN; R_LN; T1_LN; T2_LN; F_LN; I2_LN; I4_LN; I10_LN; I12_LN; G_LN;
%      T0_PB; R_PB; T1_PB; T2_PB; F_PB; I2_PB; I4_PB; I10_PB; I12_PB; G_PB];

y0 = zeros(20,1);

% LN 初值：尽量贴你原来单仓室的设定
y0(1)  = T0_init;         % T0_LN
y0(2)  = 0;               % R_LN
y0(3)  = 0;               % T1_LN
y0(4)  = 0;               % T2_LN
y0(5)  = B;               % F_LN
y0(6)  = B;               % I2_LN
y0(7)  = B;               % I4_LN
y0(8)  = B;               % I10_LN
y0(9)  = I12_base0 + B;   % I12_LN
y0(10) = B;               % G_LN

% PB 初值：设成纯 baseline（没有局部 I12_base0）
y0(11) = T0_init;   % 可以先设同一个 T0 baseline
y0(12) = 0;         % R_PB
y0(13) = 0;         % T1_PB
y0(14) = 0;         % T2_PB
y0(15) = B;         % F_PB
y0(16) = B;         % I2_PB
y0(17) = B;         % I4_PB
y0(18) = B;         % I10_PB
y0(19) = B;         % I12_PB
y0(20) = B;         % G_PB

%% 迁移速率设置（单位 day^-1）

%--- T cell: LN -> PB（由 LN 居留时间换算）---%
% 假设：T0 在 LN 平均 15 h，T1/T2/R 在 LN 平均 20 h
tau_T0_LN   = 15/24;   % day
tau_Teff_LN = 20/24;   % day

params.k_T0_LN_PB = log(2)/tau_T0_LN;
params.k_T1_LN_PB = log(2)/tau_Teff_LN;
params.k_T2_LN_PB = log(2)/tau_Teff_LN;
params.k_R_LN_PB  = log(2)/tau_Teff_LN;

%--- T cell: PB -> LN（homing，先统一给一个量级，可之后调）---%
params.k_T0_PB_LN = 1.0;
params.k_T1_PB_LN = 1.0;
params.k_T2_PB_LN = 1.0;
params.k_R_PB_LN  = 1.0;

%--- cytokine 交换 LN <-> PB ---%
% 设等效混合时间 tau_cyto = 1 小时 = 1/24 天
tau_cyto = 1/24;              % day
k_cyto   = log(2)/tau_cyto;   % day^-1

params.k_cyto_LN_PB = k_cyto;
params.k_cyto_PB_LN = k_cyto; % 先假设对称

%% PB baseline 源项（让 PB 在无反应时稳定在 B）

% 这里用：s = delta * B，使得在没有 LN 输入时，steady state = B
params.sF_PB   = params.delta_F   * B;
params.sI2_PB  = params.delta_I2  * B;
params.sI4_PB  = params.delta_I4  * B;
params.sI10_PB = params.delta_I10 * B;
params.sI12_PB = params.delta_I12 * B;
params.sG_PB   = params.delta_G   * B;

%% 时间范围 & 求解

tspan = [0 50];  % 跑 50 天，和你原来一样

odefun = @(t,y) model_Tcells_2comp(t, y, params);
opts   = odeset('RelTol',1e-6, 'AbsTol',1e-9);

[t, y] = ode45(odefun, tspan, y0, opts);

%% 提取变量方便画图

varNames  = {'T_0','R','T_1','T_2','F','I2','I4','I10','I12','G'};
T0_LN   = y(:,1);  R_LN   = y(:,2);  T1_LN  = y(:,3);  T2_LN  = y(:,4);
F_LN    = y(:,5);  I2_LN  = y(:,6);  I4_LN  = y(:,7);  I10_LN = y(:,8);
I12_LN  = y(:,9);  G_LN   = y(:,10);

T0_PB   = y(:,11); R_PB   = y(:,12); T1_PB  = y(:,13); T2_PB  = y(:,14);
F_PB    = y(:,15); I2_PB  = y(:,16); I4_PB  = y(:,17); I10_PB = y(:,18);
I12_PB  = y(:,19); G_PB   = y(:,20);

%% 计算 LN 变量的 peak（类比你原来的写法）

Y_LN = y(:,1:10);
peakVals  = zeros(1,10);
peakTimes = zeros(1,10);

for i = 1:10
    [peakVals(i), idx] = max(Y_LN(:,i));
    peakTimes(i)       = t(idx);
    fprintf('LN %-3s peak = %12.4g  at  t = %8.4g\n', ...
            varNames{i}, peakVals(i), peakTimes(i));
end

%% 示例画图 1：LN 中 Th1 / Th2 / Treg

figure;
plot(t, T1_LN, 'LineWidth', 1.6); hold on;
plot(t, T2_LN, 'LineWidth', 1.6);
plot(t, R_LN,  'LineWidth', 1.6);
xlabel('Time (day)'); ylabel('Cell counts (arb. units)');
legend({'T_1^{LN}','T_2^{LN}','R^{LN}'}, 'Location','best');
title(sprintf('LN dynamics (DM = %.1f, baseline = %.1f)', ...
      params.DM, params.cyt_baseline));
grid on;

%% 示例画图 2：PB 中的 IL-10 / TGF-\beta

figure;
plot(t, I10_PB, 'LineWidth', 1.6); hold on;
plot(t, G_PB, '--', 'LineWidth', 1.6);
xlabel('Time (day)'); ylabel('Cytokine level (arb. units)');
legend({'I_{10}^{PB}','G^{PB}'}, 'Location','best');
title('PB cytokines');
grid on;

%% 示例画图 3：LN vs PB 的 IL-10 对比

figure;
plot(t, I10_LN, 'LineWidth', 1.6); hold on;
plot(t, I10_PB, '--', 'LineWidth', 1.6);
xlabel('Time (day)'); ylabel('I_{10} (arb. units)');
legend({'I_{10}^{LN}','I_{10}^{PB}'}, 'Location','best');
title('LN vs PB IL-10');
grid on;
