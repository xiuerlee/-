%% ========================
% Correlation analysis (Spearman) for simplifiedmodel:
% Groups: differentiation / proliferation / Treg inhibition / cytokine gating inhibition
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

% baseline lambda_X: 固定为基准值(本脚本不扰动 lambda)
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

% 抽样数(每组)
Nsamp = 800;

% 参数扰动范围(相对): 默认 ±20%
% 说明: 相关性结论只在这个范围内成立
eps_rel = 0.20;

% 是否剔除“峰值落端点”的样本(建议 true, 更干净)
exclude_endpoint_peaks = true;

outdir = 'fig_corr_4groups';
if ~exist(outdir, 'dir'); mkdir(outdir); end

%% ========================
% 2) Define 4 groups
%% ========================
grp_diff = { 'alpha_1', 'alpha_2', 'alpha_R' };

grp_prolif = { 'beta_11', 'beta_20', 'beta_21', 'beta_R' };

% Treg-mediated inhibition: I10 and G inhibition on Th1/Th2
grp_treg_inhib = { 'beta_12', 'beta_13', 'beta_22', 'beta_23' };

% cytokine gating inhibitory constants used in differentiation gating
grp_cytokine_gate = { 'beta_F', 'beta_G', 'beta_I4', 'beta_I12' };

%% ========================
% 3) Run correlation analysis for each group (4 figures)
%% ========================
fprintf('\n===== Correlation analysis settings =====\n');
fprintf('Nsamp = %d per group\n', Nsamp);
fprintf('eps_rel = %.2f (relative, log-symmetric)\n', eps_rel);
fprintf('exclude_endpoint_peaks = %d\n', exclude_endpoint_peaks);

do_one_group(params, tspan, tq, grp_diff,         Nsamp, eps_rel, exclude_endpoint_peaks, outdir, 'diff',         'Differentiation parameters');
do_one_group(params, tspan, tq, grp_prolif,       Nsamp, eps_rel, exclude_endpoint_peaks, outdir, 'prolif',       'Proliferation parameters');
do_one_group(params, tspan, tq, grp_treg_inhib,   Nsamp, eps_rel, exclude_endpoint_peaks, outdir, 'treg_inhib',   'Treg-mediated inhibition parameters');
do_one_group(params, tspan, tq, grp_cytokine_gate,Nsamp, eps_rel, exclude_endpoint_peaks, outdir, 'cyto_gate',    'Cytokine gating inhibitory constants');

fprintf('\n[Done] 4 heatmaps saved to folder: %s\n', outdir);

%% ========================
% Local functions (must be at end of file)
%% ========================

function do_one_group(params0, tspan, tq, pnames, Nsamp, eps_rel, exclude_endpoint, outdir, tag, title_str)
% 对一个参数组进行“组内同时扰动”的相关性分析
% 输出:
% 1) Spearman rho heatmap: rows=params, cols=[P1,P2,dTau]
% 2) 保存 csv: param samples + outputs + endpoint flag

nP = numel(pnames);
X  = nan(Nsamp, nP);   % sampled parameters
Y  = nan(Nsamp, 3);    % outputs: [P1, P2, dTau]
bad = false(Nsamp,1);  % endpoint-peak flag

for i = 1:Nsamp
    params = params0;

    % 对数对称扰动: multiplier = (1+eps)^(u), u ~ Uniform[-1,1]
    for j = 1:nP
        pname = pnames{j};
        p0 = params.(pname);
        mult = (1 + eps_rel)^(2*rand - 1);
        params.(pname) = p0 * mult;
        X(i,j) = params.(pname);
    end

    out = run_once(params, tspan, tq);
    if ~out.ok
        Y(i,:) = [NaN NaN NaN];
        bad(i) = true;
        continue;
    end

    % 端点峰值标记
    bad(i) = out.flags.any_peak_at_endpoints;

    % 指标
    Y(i,1) = out.P1;
    Y(i,2) = out.P2;
    Y(i,3) = out.tau2 - out.tau1;
end

% 可选: 剔除端点峰值样本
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

if Neff < max(50, 5*nP)
    fprintf('[警告] 有效样本过少, 相关性可能不稳定。建议增大 Nsamp 或放宽 tspan。\n');
end

% Spearman correlation: rho (nP x 3), pval (nP x 3)
rho = nan(nP,3);
pval = nan(nP,3);
for j = 1:nP
    for k = 1:3
        [rho(j,k), pval(j,k)] = corr(Xk(:,j), Yk(:,k), 'Type','Spearman', 'Rows','complete');
    end
end

% 保存数据表(csv): samples + outputs + endpoint flag
T = array2table([Xk, Yk, double(badk)], ...
    'VariableNames', [string(pnames), "P1", "P2", "dTau", "endpoint_flag"]);
csvfile = fullfile(outdir, sprintf('corr_%s_samples.csv', tag));
try
    writetable(T, csvfile);
catch
    % older MATLAB fallback
    warning('writetable failed. Samples table not saved.');
end

% 保存相关系数表(csv)
Trho = array2table(rho, 'VariableNames', {'P1','P2','dTau'}, 'RowNames', pnames);
Tp   = array2table(pval,'VariableNames', {'P1_p','P2_p','dTau_p'}, 'RowNames', pnames);
try
    writetable(Trho, fullfile(outdir, sprintf('corr_%s_rho.csv', tag)), 'WriteRowNames', true);
    writetable(Tp,   fullfile(outdir, sprintf('corr_%s_pval.csv', tag)), 'WriteRowNames', true);
catch
    % ignore if not supported
end

% 画热图(一张图解决一个组)
fig = figure('Name',sprintf('corr_%s',tag),'Color','w');
imagesc(rho);
colorbar;
set(gca, 'XTick', 1:3, 'XTickLabel', {'Th1 peak (P1)','Th2 peak (P2)','Time gap (dTau)'});
set(gca, 'YTick', 1:nP, 'YTickLabel', pnames);
xtickangle(20);
title(sprintf('%s | Spearman \\rho | Neff=%d | eps=\\pm%.0f%%', title_str, Neff, eps_rel*100));
grid on;

% 在格子上标注 rho 数值(避免你只看色块误读)
for r = 1:nP
    for c = 1:3
        text(c, r, sprintf('%.2f', rho(r,c)), ...
            'HorizontalAlignment','center', 'FontSize', 10, 'Color','k');
    end
end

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
% Run ODE once and extract peaks on uniform grid tq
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
    out.R   = yq(:,2);
    out.T1  = yq(:,3);
    out.T2  = yq(:,4);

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

