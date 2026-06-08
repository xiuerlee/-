%% ========================
% Step 2 + Step 3: Baseline check + OAT sensitivity (exclude TGF-beta1)
% 单文件脚本: 所有局部函数必须位于文件末尾
%% ========================
clear; clc;

%% ========================
% Main script: params
%% ========================
params = struct( ...
    'lambda_0', 2, 'alpha_1', 0.01, 'alpha_2', 0.01, 'alpha_R', 0.01, 'delta_0', 0.002, ...
    'beta_11', 0.3,  'beta_12', 0.2, 'beta_13', 0.2, 'delta_1', 0.2, ...
    'beta_20', 0.2,  'beta_21', 0.3, 'beta_22', 0.2, 'beta_23', 0.2, 'delta_2', 0.1, ...
    'beta_R',  0.3, 'delta_R', 0.2, ...
    'alpha_F', 0.293,  'delta_F', 2.16,  'K_F', 15, ...
    'alpha_I4', 0.007998, 'alpha_I4star', 0.0, 'delta_I4', 19.53, 'K_I4', 1, ...
    'alpha_I2', 0.0267,   'alpha_I2star', 0.0, 'delta_I2', 2.376, 'K_I2', 4, ...
    'alpha_I12', 0.02, 'delta_I12', 1.38, 'K_I12', 5, ...
    'alpha_I10', 4.43e-3, 'alpha_I10star', 0.0079, 'delta_I10', 8.32, 'K_I10', 2, ...
    'alpha_G', 1.3367e-4, 'alpha_Gstar', 0.0, 'delta_G', 6.12, 'K_G', 5, ...
    'beta_F', 2, 'beta_G', 2, 'beta_I4', 2, 'beta_I12', 2, ...
    'F0',  19.65, 'G0',  11.42, 'I20',  6.44, 'I40',  1.32, 'I100', 3.69, 'I120', 3.62, ...
    'DM', 600 );

%% ========================
% lambda_X
% 固定背景输入: lambda_X = (基准实验初值) * delta_X
% 注意: 这里的 lambda 不随 OAT 初值扰动而改变, 因此你做的是纯"初值敏感性"
%% ========================
params = refresh_lambda_fixed(params);

%% ========================
% Simulation window + uniform sampling grid
%% ========================
tspan = [0 50];
Ngrid = 2001;
tq = linspace(tspan(1), tspan(2), Ngrid);

%% ========================
% Step 2: Baseline run + peak check
%% ========================
base = run_once(params, tspan, tq);

fprintf('\n==================== Baseline peak check ====================\n');
print_peak_report(base, tspan);

if base.flags.T1_at_start || base.flags.T1_at_end || base.flags.T2_at_start || base.flags.T2_at_end
    fprintf(['\n[警告] 至少有一个峰值落在仿真窗口端点。此时峰值时间与时间差不可信。\n' ...
             '建议: 把 tspan 右端延长, 例如 tspan = [0 100] 或更长, 直到峰值不再落端点。\n']);
end

% Baseline dynamics figure (uniform grid)
fig0 = figure('Name','Baseline dynamics','Color','w');
plot(base.t, base.T1, 'b-', 'LineWidth', 2); hold on;
plot(base.t, base.T2, 'r--', 'LineWidth', 2);
plot(base.t, base.R,  'k-.', 'LineWidth', 2);
xlabel('Time');
ylabel('Population/Concentration');
title('Dynamics of Th1, Th2 and Treg (uniform-grid evaluated)');
legend('T1', 'T2', 'R');
grid on;

plot(base.tau1, base.P1, 'bo', 'MarkerFaceColor', 'b');
text(base.tau1, base.P1, sprintf('\\leftarrow T1 peak: (%.2f, %.2f)', base.tau1, base.P1), ...
    'VerticalAlignment', 'bottom', 'HorizontalAlignment', 'right', 'FontSize', 10);

plot(base.tau2, base.P2, 'ro', 'MarkerFaceColor', 'r');
text(base.tau2, base.P2, sprintf('\\leftarrow T2 peak: (%.2f, %.2f)', base.tau2, base.P2), ...
    'VerticalAlignment', 'top', 'HorizontalAlignment', 'right', 'FontSize', 10);

plot(base.tauR, base.PR, 'ko', 'MarkerFaceColor', 'k');
text(base.tauR, base.PR, sprintf('\\leftarrow R peak: (%.2f, %.2f)', base.tauR, base.PR), ...
    'VerticalAlignment', 'middle', 'HorizontalAlignment', 'right', 'FontSize', 10);

hold off;

%% ========================
% Step 3: OAT sensitivity on cytokine initial values
% 重要: 剔除 TGF-beta1 -> 不对 G0 做敏感性
% 扰动幅度采用 mean±SE 对应的相对尺度 eps = SE/mean
%% ========================
fprintf('\n==================== OAT sensitivity (exclude G0) ====================\n');

% 只分析: IFN-gamma(F0), IL-2(I20), IL-4(I40), IL-10(I100), IL-12(I120)
init_names = {'F0','I20','I40','I100','I120'};

% 对应你表格的 mean±SE: eps = SE/mean
eps_map = struct( ...
    'F0',   8.00/19.65, ...  % IFN-gamma
    'I20',  0.84/6.44,  ...  % IL-2
    'I40',  0.15/1.32,  ...  % IL-4
    'I100', 2.79/6.45,  ...  % IL-10 (注意: 这里用文献相对不确定性尺度)
    'I120', 0.34/3.62  ...   % IL-12(p70)
);

S_P1   = nan(numel(init_names), 1);
S_P2   = nan(numel(init_names), 1);
S_dTau = nan(numel(init_names), 1);

for i = 1:numel(init_names)
    pname = init_names{i};
    p0 = params.(pname);

    eps_rel = eps_map.(pname);

    params_lo = params;
    params_hi = params;

    params_lo.(pname) = p0 * (1 - eps_rel);
    params_hi.(pname) = p0 * (1 + eps_rel);

    % lambda 固定: 不随初值扰动改变
    params_lo = refresh_lambda_fixed(params_lo);
    params_hi = refresh_lambda_fixed(params_hi);

    out_lo = run_once(params_lo, tspan, tq);
    out_hi = run_once(params_hi, tspan, tq);

    if ~out_lo.ok || ~out_hi.ok
        fprintf('[跳过] %s: ODE 求解失败或输出非有限值。\n', pname);
        continue;
    end

    % 标准化敏感性: dln(output)/dln(param) 的中心差分近似
    S_P1(i) = ((out_hi.P1 - out_lo.P1) / (2*eps_rel)) / base.P1;
    S_P2(i) = ((out_hi.P2 - out_lo.P2) / (2*eps_rel)) / base.P2;

    dTau_lo = out_lo.tau2 - out_lo.tau1;
    dTau_hi = out_hi.tau2 - out_hi.tau1;
    dTau0   = base.tau2 - base.tau1;

    if abs(dTau0) < 1e-8
        S_dTau(i) = (dTau_hi - dTau_lo) / (2*eps_rel);
    else
        S_dTau(i) = ((dTau_hi - dTau_lo) / (2*eps_rel)) / dTau0;
    end
end

fprintf('\n[OAT] eps per-parameter = SE/mean (from your table), G0 excluded\n');
fprintf('%-6s  %-14s  %-14s  %-14s\n', 'Param', 'S_P1', 'S_P2', 'S_dTau');
fprintf('%s\n', repmat('-', 1, 54));
for i = 1:numel(init_names)
    fprintf('%-6s  %-14.6g  %-14.6g  %-14.6g\n', init_names{i}, S_P1(i), S_P2(i), S_dTau(i));
end

[~, idx1] = sort(abs(S_P1), 'descend', 'MissingPlacement','last');
[~, idx2] = sort(abs(S_P2), 'descend', 'MissingPlacement','last');
[~, idx3] = sort(abs(S_dTau), 'descend', 'MissingPlacement','last');

fprintf('\n[排序] 对 Th1 峰值 P1 的影响(绝对值从大到小):\n');
disp(init_names(idx1));
fprintf('[排序] 对 Th2 峰值 P2 的影响(绝对值从大到小):\n');
disp(init_names(idx2));
fprintf('[排序] 对 峰值时间差 DeltaTau 的影响(绝对值从大到小):\n');
disp(init_names(idx3));

fprintf('\n完成: 第二步基准检查与第三步 OAT 初值敏感性(已剔除 TGF-beta1)。\n');

%% ========================
% Figures for OAT sensitivity (paper-ready) + save
%% ========================
outdir = 'fig_OAT';
if ~exist(outdir, 'dir')
    mkdir(outdir);
end

% 处理 NaN
S_P1_plot   = S_P1;   S_P1_plot(~isfinite(S_P1_plot))     = 0;
S_P2_plot   = S_P2;   S_P2_plot(~isfinite(S_P2_plot))     = 0;
S_dTau_plot = S_dTau; S_dTau_plot(~isfinite(S_dTau_plot)) = 0;

names = string(init_names);

% A. signed sensitivities (方向)
figA = figure('Name','OAT signed sensitivities','Color','w');
tiledlayout(1,3,'Padding','compact','TileSpacing','compact');

nexttile;
bar(categorical(names), S_P1_plot);
xlabel('Initial value');
ylabel('Normalized sensitivity');
title('Effect on Th1 peak (P1)');
grid on;
xtickangle(45);

nexttile;
bar(categorical(names), S_P2_plot);
xlabel('Initial value');
ylabel('Normalized sensitivity');
title('Effect on Th2 peak (P2)');
grid on;
xtickangle(45);

nexttile;
bar(categorical(names), S_dTau_plot);
xlabel('Initial value');
ylabel('Sensitivity');
title('Effect on peak time gap (\Delta\tau)');
grid on;
xtickangle(45);

% B. ranked abs sensitivities (强度)
[~, idxP1] = sort(abs(S_P1_plot), 'descend');
figB1 = figure('Name','OAT abs ranked for P1','Color','w');
barh(categorical(names(idxP1)), abs(S_P1_plot(idxP1)));
xlabel('|Normalized sensitivity|');
ylabel('Initial value');
title('Ranked impact magnitude on Th1 peak (P1)');
grid on;
set(gca, 'YDir','reverse');

[~, idxP2] = sort(abs(S_P2_plot), 'descend');
figB2 = figure('Name','OAT abs ranked for P2','Color','w');
barh(categorical(names(idxP2)), abs(S_P2_plot(idxP2)));
xlabel('|Normalized sensitivity|');
ylabel('Initial value');
title('Ranked impact magnitude on Th2 peak (P2)');
grid on;
set(gca, 'YDir','reverse');

[~, idxDT] = sort(abs(S_dTau_plot), 'descend');
figB3 = figure('Name','OAT abs ranked for dTau','Color','w');
barh(categorical(names(idxDT)), abs(S_dTau_plot(idxDT)));
xlabel('|Sensitivity|');
ylabel('Initial value');
title('Ranked impact magnitude on peak time gap (\Delta\tau)');
grid on;
set(gca, 'YDir','reverse');

% 保存图片(优先 exportgraphics, 不可用则 saveas)
try
    exportgraphics(fig0, fullfile(outdir, 'baseline_dynamics.png'), 'Resolution', 300);
    exportgraphics(figA, fullfile(outdir, 'OAT_signed_exclude_G0.png'), 'Resolution', 300);
    exportgraphics(figB1, fullfile(outdir, 'OAT_rank_abs_P1_exclude_G0.png'), 'Resolution', 300);
    exportgraphics(figB2, fullfile(outdir, 'OAT_rank_abs_P2_exclude_G0.png'), 'Resolution', 300);
    exportgraphics(figB3, fullfile(outdir, 'OAT_rank_abs_dTau_exclude_G0.png'), 'Resolution', 300);
catch
    saveas(fig0, fullfile(outdir, 'baseline_dynamics.png'));
    saveas(figA, fullfile(outdir, 'OAT_signed_exclude_G0.png'));
    saveas(figB1, fullfile(outdir, 'OAT_rank_abs_P1_exclude_G0.png'));
    saveas(figB2, fullfile(outdir, 'OAT_rank_abs_P2_exclude_G0.png'));
    saveas(figB3, fullfile(outdir, 'OAT_rank_abs_dTau_exclude_G0.png'));
end

fprintf('\n[Figure saved] Figures saved to folder: %s\n', outdir);

%% ========================
% Local functions (must be at end of file)
%% ========================

function params = refresh_lambda_fixed(params)
% 固定背景输入: 使用基准实验初值(写死)乘以清除率
% 这样 OAT 扰动初值时不会联动改变 lambda
params.lambda_F   = 19.65 * params.delta_F;     % IFN-gamma
params.lambda_G   = 11.42 * params.delta_G;     % TGF-beta1 (不做敏感性, 但模型仍需要该项)
params.lambda_I2  = 6.44  * params.delta_I2;    % IL-2
params.lambda_I4  = 1.32  * params.delta_I4;    % IL-4
params.lambda_I10 = 3.69  * params.delta_I10;   % IL-10 (按你当前代码基准值)
params.lambda_I12 = 3.62  * params.delta_I12;   % IL-12(p70)
end

function out = run_once(params, tspan, tq)
out.ok = true;
try
    y0 = [1000, 0, 0, 0, params.F0, params.G0, params.I20, params.I40, params.I100, params.I120];
    [t, y] = ode45(@(t, y) simplifiedmodel(t, y, params), tspan, y0);

    if any(~isfinite(y(:))) || any(~isfinite(t(:)))
        out.ok = false;
        return;
    end

    yq = interp1(t, y, tq, 'pchip');

    out.t   = tq(:);
    out.T0  = yq(:,1);
    out.R   = yq(:,2);
    out.T1  = yq(:,3);
    out.T2  = yq(:,4);
    out.F   = yq(:,5);
    out.G   = yq(:,6);
    out.I2  = yq(:,7);
    out.I4  = yq(:,8);
    out.I10 = yq(:,9);
    out.I12 = yq(:,10);

    [out.P1, out.tau1] = first_peak(out.t, out.T1);
    [out.P2, out.tau2] = first_peak(out.t, out.T2);
    [out.PR, out.tauR] = first_peak(out.t, out.R);

    out.flags = endpoint_flags(out, tspan);
catch
    out.ok = false;
end
end

function [pmax, tmax] = first_peak(t, x)
pmax = max(x);
idx_first = find(x == pmax, 1, 'first');
tmax = t(idx_first);
end

function flags = endpoint_flags(out, tspan)
tol = (tspan(2) - tspan(1)) * 1e-4;
flags.T1_at_start = abs(out.tau1 - tspan(1)) < tol;
flags.T1_at_end   = abs(out.tau1 - tspan(2)) < tol;
flags.T2_at_start = abs(out.tau2 - tspan(1)) < tol;
flags.T2_at_end   = abs(out.tau2 - tspan(2)) < tol;
end

function print_peak_report(out, tspan)
fprintf('tspan = [%.4g, %.4g]\n', tspan(1), tspan(2));
fprintf('T1 peak: P1 = %.6g, tau1 = %.6g\n', out.P1, out.tau1);
fprintf('T2 peak: P2 = %.6g, tau2 = %.6g\n', out.P2, out.tau2);
fprintf('R  peak: PR = %.6g, tauR = %.6g\n', out.PR, out.tauR);
fprintf('Delta tau (tau2 - tau1) = %.6g\n', out.tau2 - out.tau1);

if out.flags.T1_at_start || out.flags.T1_at_end
    fprintf('[提示] T1 峰值落端点: start=%d, end=%d\n', out.flags.T1_at_start, out.flags.T1_at_end);
end
if out.flags.T2_at_start || out.flags.T2_at_end
    fprintf('[提示] T2 峰值落端点: start=%d, end=%d\n', out.flags.T2_at_start, out.flags.T2_at_end);
end
end

