%% ========================
% Correlation analysis for simplifiedmodel:
% (1) Cytokine production rates (alphas)  -> 1 heatmap
% (2) Half-saturation constants (Ks)      -> 1 heatmap
% Outputs: Th1 peak P1, Th2 peak P2, time gap dTau = tau2 - tau1
% 单文件脚本: 所有局部函数必须位于文件末尾
%% ========================
clear; clc;
rng(1);  % reproducibility

%% ========================
% 0) Parameters (baseline)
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

% baseline lambdas: 固定为基准值 (本脚本不分析 lambda)
params.lambda_F   = params.F0   * params.delta_F;
params.lambda_G   = params.G0   * params.delta_G;     % 保留但不扰动
params.lambda_I2  = params.I20  * params.delta_I2;
params.lambda_I4  = params.I40  * params.delta_I4;
params.lambda_I10 = params.I100 * params.delta_I10;
params.lambda_I12 = params.I120 * params.delta_I12;

%% ========================
% 1) Simulation config
%% ========================
tspan = [0 50];
Ngrid = 2001;
tq = linspace(tspan(1), tspan(2), Ngrid);

% 每组抽样数
Nsamp = 900;

% 扰动范围(相对): 对数对称 ±eps_rel
eps_rel_alpha = 0.30;   % 产生率通常更不确定，可用更大范围
eps_rel_K     = 0.20;   % K 常数范围略保守

% 是否剔除“峰值落端点”的样本
exclude_endpoint_peaks = true;

outdir = 'fig_corr_cytokine';
if ~exist(outdir, 'dir'); mkdir(outdir); end

fprintf('\n===== Correlation analysis settings =====\n');
fprintf('Nsamp = %d\n', Nsamp);
fprintf('eps_rel_alpha = %.2f, eps_rel_K = %.2f (log-symmetric)\n', eps_rel_alpha, eps_rel_K);
fprintf('exclude_endpoint_peaks = %d\n', exclude_endpoint_peaks);

%% ========================
% 2) Define two groups
%% ========================
% (A) Cytokine production rates (alphas) in cytokine ODEs:
% dF/dt   = lambda_F   + alpha_F*T1                 - delta_F*F
% dG/dt   = lambda_G   + alpha_G*R  + alpha_Gstar*DM - delta_G*G
% dI2/dt  = lambda_I2  + alpha_I2*T1 + alpha_I2star*T2 - delta_I2*I2
% dI4/dt  = lambda_I4  + alpha_I4*T2 + alpha_I4star*DM - delta_I4*I4
% dI10/dt = lambda_I10 + alpha_I10star*R + alpha_I10*T2 - delta_I10*I10
% dI12/dt = lambda_I12 + alpha_I12*DM               - delta_I12*I12
%
% 注意: 你当前 alpha_Gstar / alpha_I2star / alpha_I4star 是 0
% 相对扰动会始终为 0, 没有可分析性. 这里默认不纳入.
grp_alpha = { ...
    'alpha_F', ...
    'alpha_G', ...
    'alpha_I2', ...
    'alpha_I4', ...
    'alpha_I10', ...
    'alpha_I10star', ...
    'alpha_I12' ...
};

% (B) Half-saturation constants (Ks) used throughout the model:
grp_K = { 'K_F', 'K_G', 'K_I2', 'K_I4', 'K_I10', 'K_I12' };

%% ========================
% 3) Run two groups + make two figures
%% ========================
do_one_group(params, tspan, tq, grp_alpha, Nsamp, eps_rel_alpha, exclude_endpoint_peaks, outdir, ...
    'alpha_rates', 'Cytokine production rates (\alpha)');

do_one_group(params, tspan, tq, grp_K, Nsamp, eps_rel_K, exclude_endpoint_peaks, outdir, ...
    'K_constants', 'Half-saturation constants (K)');

fprintf('\n[Done] 2 heatmaps saved to folder: %s\n', outdir);

%% ========================
% Local functions (must be at end of file)
%% ========================

function do_one_group(params0, tspan, tq, pnames, Nsamp, eps_rel, exclude_endpoint, outdir, tag, title_str)
% 组内同时扰动抽样 -> Spearman 相关性(参数 vs [P1,P2,dTau]) -> 单张热图
nP = numel(pnames);

X  = nan(Nsamp, nP);   % 参数样本
Y  = nan(Nsamp, 3);    % 输出: [P1, P2, dTau]
bad = false(Nsamp,1);  % 端点峰值标记 or 求解失败

for i = 1:Nsamp
    params = params0;

    % 对数对称抽样: multiplier = (1+eps_rel)^(u), u ~ U[-1,1]
    % 要求参数基准值必须 > 0, 否则相对扰动没有意义
    for j = 1:nP
        pname = pnames{j};
        p0 = params.(pname);

        if ~(isfinite(p0) && p0 > 0)
            % 如果出现 <=0 的参数, 直接标记为坏样本并跳过
            X(i,j) = NaN;
            bad(i) = true;
            continue;
        end

        mult = (1 + eps_rel)^(2*rand - 1);
        params.(pname) = p0 * mult;
        X(i,j) = params.(pname);
    end

    if bad(i)
        Y(i,:) = [NaN NaN NaN];
        continue;
    end

    out = run_once(params, tspan, tq);
    if ~out.ok
        Y(i,:) = [NaN NaN NaN];
        bad(i) = true;
        continue;
    end

    bad(i) = out.flags.any_peak_at_endpoints;

    Y(i,1) = out.P1;
    Y(i,2) = out.P2;
    Y(i,3) = out.tau2 - out.tau1;
end

% 筛选有效样本
if exclude_endpoint
    keep = isfinite(Y(:,1)) & isfinite(Y(:,2)) & isfinite(Y(:,3)) & ~bad;
else
    keep = isfinite(Y(:,1)) & isfinite(Y(:,2)) & isfinite(Y(:,3));
end

Xk = X(keep,:);
Yk = Y(keep,:);
badk = bad(keep);

Neff = size(Xk,1);
fprintf('\n[%s] Effective samples = %d / %d\n', tag, Neff, Nsamp);
if Neff < max(60, 8*nP)
    fprintf('[警告] 有效样本偏少, 相关性可能不稳定。建议增大 Nsamp 或延长 tspan。\n');
end

% Spearman rho 与 p 值
rho  = nan(nP,3);
pval = nan(nP,3);
for j = 1:nP
    for k = 1:3
        [rho(j,k), pval(j,k)] = corr(Xk(:,j), Yk(:,k), 'Type','Spearman', 'Rows','complete');
    end
end

% 保存样本数据
T = array2table([Xk, Yk, double(badk)], ...
    'VariableNames', [string(pnames), "P1", "P2", "dTau", "endpoint_flag"]);
try
    writetable(T, fullfile(outdir, sprintf('corr_%s_samples.csv', tag)));
catch
    warning('writetable failed. samples csv not saved.');
end

% 保存 rho 与 pval
Trho = array2table(rho,  'VariableNames', {'P1','P2','dTau'}, 'RowNames', pnames);
Tp   = array2table(pval, 'VariableNames', {'P1_p','P2_p','dTau_p'}, 'RowNames', pnames);
try
    writetable(Trho, fullfile(outdir, sprintf('corr_%s_rho.csv',  tag)), 'WriteRowNames', true);
    writetable(Tp,   fullfile(outdir, sprintf('corr_%s_pval.csv', tag)), 'WriteRowNames', true);
catch
    % older MATLAB may not support WriteRowNames
end

% 画热图(一组一张图)
fig = figure('Name',sprintf('corr_%s',tag),'Color','w');
imagesc(rho);
colorbar;

set(gca, 'XTick', 1:3, 'XTickLabel', {'Th1 peak (P1)','Th2 peak (P2)','Time gap (dTau)'});
set(gca, 'YTick', 1:nP, 'YTickLabel', pnames);
xtickangle(20);

title(sprintf('%s | Spearman \\rho | Neff=%d | eps=\\pm%.0f%%', title_str, Neff, eps_rel*100));
grid on;

% 标注 rho 数值
for r = 1:nP
    for c = 1:3
        text(c, r, sprintf('%.2f', rho(r,c)), 'HorizontalAlignment','center', 'FontSize', 10, 'Color','k');
    end
end

% 页脚说明
note_str = 'Endpoint peaks excluded';
if ~exclude_endpoint
    note_str = 'Endpoint peaks included';
end
annotation('textbox',[0.01 0.01 0.98 0.05], ...
    'String',sprintf('Sampling: log-symmetric ±%.0f%% around baseline. %s.', eps_rel*100, note_str), ...
    'EdgeColor','none', 'HorizontalAlignment','left');

save_figure(fig, fullfile(outdir, sprintf('corr_%s_heatmap.png', tag)));
end

function save_figure(fig, filepath)
try
    exportgraphics(fig, filepath, 'Resolution', 300);
catch
    saveas(fig, filepath);
end
end

function out = run_once(params, tspan, tq)
% 运行一次仿真, 在统一网格 tq 上提取峰值指标
out.ok = true;
try
    y0 = [1000, 0, 0, 0, params.F0, params.G0, params.I20, params.I40, params.I100, params.I120];
    [t, y] = ode45(@(t, y) simplifiedmodel(t, y, params), tspan, y0);

    if any(~isfinite(y(:))) || any(~isfinite(t(:)))
        out.ok = false;
        return;
    end

    yq = interp1(t, y, tq, 'pchip');

    out.t  = tq(:);
    out.R  = yq(:,2);
    out.T1 = yq(:,3);
    out.T2 = yq(:,4);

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
flags.any_peak_at_endpoints = flags.T1_at_start || flags.T1_at_end || flags.T2_at_start || flags.T2_at_end;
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
