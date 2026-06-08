%% ========================
% Step 4: OAT sensitivity on lambdas (exclude TGF-beta1)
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
% Define baseline lambdas (as baseline point only)
% 之后做 lambda 敏感性时, lambda 独立扰动, 不再随初值刷新
%% ========================
params.lambda_F   = params.F0   * params.delta_F;    % IFN-gamma background input
params.lambda_G   = params.G0   * params.delta_G;    % TGF-beta1 background input (不做敏感性, 但保留)
params.lambda_I2  = params.I20  * params.delta_I2;   % IL-2 background input
params.lambda_I4  = params.I40  * params.delta_I4;   % IL-4 background input
params.lambda_I10 = params.I100 * params.delta_I10;  % IL-10 background input
params.lambda_I12 = params.I120 * params.delta_I12;  % IL-12(p70) background input

%% ========================
% Simulation window + uniform grid
%% ========================
tspan = [0 50];
Ngrid = 2001;
tq = linspace(tspan(1), tspan(2), Ngrid);

%% ========================
% Baseline run
%% ========================
base = run_once(params, tspan, tq);

fprintf('\n==================== Baseline peak check ====================\n');
print_peak_report(base, tspan);

if base.flags.T1_at_start || base.flags.T1_at_end || base.flags.T2_at_start || base.flags.T2_at_end
    fprintf(['\n[警告] 至少有一个峰值落在仿真窗口端点。此时峰值时间与时间差不可信。\n' ...
             '建议: 把 tspan 右端延长, 例如 tspan = [0 100] 或更长。\n']);
end

% Baseline figure
fig0 = figure('Name','Baseline dynamics','Color','w');
plot(base.t, base.T1, 'b-', 'LineWidth', 2); hold on;
plot(base.t, base.T2, 'r--', 'LineWidth', 2);
plot(base.t, base.R,  'k-.', 'LineWidth', 2);
xlabel('Time');
ylabel('Population/Concentration');
title('Baseline dynamics (uniform-grid evaluated)');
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
% OAT on lambdas (exclude lambda_G)
%% ========================
fprintf('\n==================== OAT on lambdas (exclude lambda_G) ====================\n');

lambda_names = {'lambda_F','lambda_I2','lambda_I4','lambda_I10','lambda_I12'};

% 扰动幅度: 先用统一 ±10% 作为方法学扫描尺度
% 若你希望改成“与表格 SE/mean 一致的尺度”, 可以把下面 eps_rel_map 换成对应值
eps_rel_map = struct( ...
    'lambda_F',   0.10, ...
    'lambda_I2',  0.10, ...
    'lambda_I4',  0.10, ...
    'lambda_I10', 0.10, ...
    'lambda_I12', 0.10 ...
);

S_P1   = nan(numel(lambda_names), 1);
S_P2   = nan(numel(lambda_names), 1);
S_dTau = nan(numel(lambda_names), 1);

for i = 1:numel(lambda_names)
    pname = lambda_names{i};
    p0 = params.(pname);
    eps_rel = eps_rel_map.(pname);

    params_lo = params;
    params_hi = params;

    params_lo.(pname) = p0 * (1 - eps_rel);
    params_hi.(pname) = p0 * (1 + eps_rel);

    out_lo = run_once(params_lo, tspan, tq);
    out_hi = run_once(params_hi, tspan, tq);

    if ~out_lo.ok || ~out_hi.ok
        fprintf('[跳过] %s: ODE 求解失败或输出非有限值。\n', pname);
        continue;
    end

    % 标准化敏感性(对数敏感性近似): dln(output)/dln(param)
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

fprintf('\n[OAT-lambda] eps = ±10%% (uniform)\n');
fprintf('%-10s  %-14s  %-14s  %-14s\n', 'Param', 'S_P1', 'S_P2', 'S_dTau');
fprintf('%s\n', repmat('-', 1, 62));
for i = 1:numel(lambda_names)
    fprintf('%-10s  %-14.6g  %-14.6g  %-14.6g\n', lambda_names{i}, S_P1(i), S_P2(i), S_dTau(i));
end

[~, idx1] = sort(abs(S_P1), 'descend', 'MissingPlacement','last');
[~, idx2] = sort(abs(S_P2), 'descend', 'MissingPlacement','last');
[~, idx3] = sort(abs(S_dTau), 'descend', 'MissingPlacement','last');

fprintf('\n[排序] 对 Th1 峰值 P1 的影响(绝对值从大到小):\n');
disp(lambda_names(idx1));
fprintf('[排序] 对 Th2 峰值 P2 的影响(绝对值从大到小):\n');
disp(lambda_names(idx2));
fprintf('[排序] 对 峰值时间差 DeltaTau 的影响(绝对值从大到小):\n');
disp(lambda_names(idx3));

%% ========================
% Figures + save
%% ========================
outdir = 'fig_OAT_lambda';
if ~exist(outdir, 'dir')
    mkdir(outdir);
end

S_P1_plot   = S_P1;   S_P1_plot(~isfinite(S_P1_plot))     = 0;
S_P2_plot   = S_P2;   S_P2_plot(~isfinite(S_P2_plot))     = 0;
S_dTau_plot = S_dTau; S_dTau_plot(~isfinite(S_dTau_plot)) = 0;

names = string(lambda_names);

% A. signed sensitivities
figA = figure('Name','Lambda OAT signed','Color','w');
tiledlayout(1,3,'Padding','compact','TileSpacing','compact');

nexttile;
bar(categorical(names), S_P1_plot);
xlabel('\lambda parameter');
ylabel('Normalized sensitivity');
title('Effect on Th1 peak (P1)');
grid on;
xtickangle(45);

nexttile;
bar(categorical(names), S_P2_plot);
xlabel('\lambda parameter');
ylabel('Normalized sensitivity');
title('Effect on Th2 peak (P2)');
grid on;
xtickangle(45);

nexttile;
bar(categorical(names), S_dTau_plot);
xlabel('\lambda parameter');
ylabel('Sensitivity');
title('Effect on peak time gap (\Delta\tau)');
grid on;
xtickangle(45);

% B. ranked absolute
[~, idxP1] = sort(abs(S_P1_plot), 'descend');
figB1 = figure('Name','Lambda OAT abs ranked P1','Color','w');
barh(categorical(names(idxP1)), abs(S_P1_plot(idxP1)));
xlabel('|Normalized sensitivity|');
ylabel('\lambda parameter');
title('Ranked impact on Th1 peak (P1)');
grid on;
set(gca, 'YDir','reverse');

[~, idxP2] = sort(abs(S_P2_plot), 'descend');
figB2 = figure('Name','Lambda OAT abs ranked P2','Color','w');
barh(categorical(names(idxP2)), abs(S_P2_plot(idxP2)));
xlabel('|Normalized sensitivity|');
ylabel('\lambda parameter');
title('Ranked impact on Th2 peak (P2)');
grid on;
set(gca, 'YDir','reverse');

[~, idxDT] = sort(abs(S_dTau_plot), 'descend');
figB3 = figure('Name','Lambda OAT abs ranked dTau','Color','w');
barh(categorical(names(idxDT)), abs(S_dTau_plot(idxDT)));
xlabel('|Sensitivity|');
ylabel('\lambda parameter');
title('Ranked impact on peak time gap (\Delta\tau)');
grid on;
set(gca, 'YDir','reverse');

% Save figures
try
    exportgraphics(fig0, fullfile(outdir, 'baseline_dynamics.png'), 'Resolution', 300);
    exportgraphics(figA, fullfile(outdir, 'lambda_OAT_signed.png'), 'Resolution', 300);
    exportgraphics(figB1, fullfile(outdir, 'lambda_OAT_rank_abs_P1.png'), 'Resolution', 300);
    exportgraphics(figB2, fullfile(outdir, 'lambda_OAT_rank_abs_P2.png'), 'Resolution', 300);
    exportgraphics(figB3, fullfile(outdir, 'lambda_OAT_rank_abs_dTau.png'), 'Resolution', 300);
catch
    saveas(fig0, fullfile(outdir, 'baseline_dynamics.png'));
    saveas(figA, fullfile(outdir, 'lambda_OAT_signed.png'));
    saveas(figB1, fullfile(outdir, 'lambda_OAT_rank_abs_P1.png'));
    saveas(figB2, fullfile(outdir, 'lambda_OAT_rank_abs_P2.png'));
    saveas(figB3, fullfile(outdir, 'lambda_OAT_rank_abs_dTau.png'));
end

fprintf('\n[Figure saved] Figures saved to folder: %s\n', outdir);

%% ========================
% Local functions (must be at end of file)
%% ========================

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

function dydt = simplifiedmodel(~, y, params)
T0  = y(1);
R   = y(2);
T1  = y(3);
T2  = y(4);
F   = y(5);
G   = y(6);
I2  = y(7);
I4  = y(8);
I10 = y(9);
I12 = y(10);

DM = params.DM;

dT0_dt = params.lambda_0 ...
    - params.alpha_1 * T0 * DM ...
      * (I12/(params.K_I12 + I12)) ...
      * (F/(params.K_F + F)) ...
      * (1/(1 + params.beta_G  * G   / params.K_G)) ...
      * (1/(1 + params.beta_I4 * I4 / params.K_I4)) ...
    - params.alpha_2 * T0 * DM ...
      * (I4/(params.K_I4 + I4)) ...
      * (1/(1 + params.beta_G   * G    / params.K_G)) ...
      * (1/(1 + params.beta_I12 * I12 / params.K_I12)) ...
      * (1/(1 + params.beta_F   * F    / params.K_F)) ...
    - params.alpha_R * T0 * DM ...
      * (G/(params.K_G + G)) ...
      * (1/(1 + params.beta_I4  * I4  / params.K_I4)) ...
      * (1/(1 + params.beta_I12 * I12 / params.K_I12)) ...
      * (1/(1 + params.beta_F   * F    / params.K_F)) ...
    - params.delta_0 * T0;

dR_dt = params.alpha_R * T0 * DM ...
      * (G/(params.K_G + G)) ...
      * (1/(1 + params.beta_I4  * I4  / params.K_I4)) ...
      * (1/(1 + params.beta_I12 * I12 / params.K_I12)) ...
      * (1/(1 + params.beta_F   * F    / params.K_F)) ...
    + (params.beta_R * I2 * R) / (params.K_I2 + I2) ...
    - params.delta_R * R;

dT1_dt = params.alpha_1 * T0 * DM ...
      * (I12/(params.K_I12 + I12)) ...
      * (F/(params.K_F + F)) ...
      * (1/(1 + params.beta_G  * G   / params.K_G)) ...
      * (1/(1 + params.beta_I4 * I4 / params.K_I4)) ...
    + (params.beta_11 * I2  * T1) / (params.K_I2  + I2) ...
    - (params.beta_12 * I10 * T1) / (params.K_I10 + I10) ...
    - (params.beta_13 * G    * T1) / (params.K_G   + G) ...
    - params.delta_1 * T1;

dT2_dt = params.alpha_2 * T0 * DM ...
       * (I4/(params.K_I4 + I4)) ...
       * (1/(1 + params.beta_G   * G    / params.K_G)) ...
       * (1/(1 + params.beta_I12 * I12 / params.K_I12)) ...
       * (1/(1 + params.beta_F   * F    / params.K_F)) ...
     + (params.beta_20 * I4 * T2) / (params.K_I4 + I4) ...
     + (params.beta_21 * I2 * T2) / (params.K_I2 + I2) ...
     - (params.beta_22 * I10 * T2) / (params.K_I10 + I10) ...
     - (params.beta_23 * G    * T2) / (params.K_G   + G) ...
     - params.delta_2 * T2;

dF_dt   = params.lambda_F   + params.alpha_F * T1  - params.delta_F  * F;
dG_dt   = params.lambda_G   + params.alpha_G * R   + params.alpha_Gstar * DM - params.delta_G  * G;
dI2_dt  = params.lambda_I2  + params.alpha_I2 * T1 + params.alpha_I2star * T2 - params.delta_I2 * I2;
dI4_dt  = params.lambda_I4  + params.alpha_I4 * T2 + params.alpha_I4star * DM - params.delta_I4 * I4;
dI10_dt = params.lambda_I10 + params.alpha_I10star * R + params.alpha_I10 * T2 - params.delta_I10 * I10;
dI12_dt = params.lambda_I12 + params.alpha_I12 * DM - params.delta_I12 * I12;

dydt = [dT0_dt; dR_dt; dT1_dt; dT2_dt; dF_dt; dG_dt; dI2_dt; dI4_dt; dI10_dt; dI12_dt];
dydt = dydt(:);
end
