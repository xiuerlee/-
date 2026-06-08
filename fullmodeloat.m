%% ============================================================
% OAT sensitivity (ALL parameters) for simplifiedmodel:
% Outputs: Th1 peak P1, Th2 peak P2, time gap dTau = tau2 - tau1
% One big heatmap + one table (csv)
% 单文件脚本: 脚本在上, 局部函数在文件末尾
%% ============================================================
clear; clc;

%% ========================
% 0) Baseline parameters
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

% baseline lambdas: 固定为基准值（后续做 OAT 时，初值扰动不再刷新 lambda）
params.lambda_F   = params.F0   * params.delta_F;
params.lambda_G   = params.G0   * params.delta_G;
params.lambda_I2  = params.I20  * params.delta_I2;
params.lambda_I4  = params.I40  * params.delta_I4;
params.lambda_I10 = params.I100 * params.delta_I10;
params.lambda_I12 = params.I120 * params.delta_I12;

%% ========================
% 1) Simulation config
%% ========================
tspan = [0 50];
Ngrid = 20001;
tq = linspace(tspan(1), tspan(2), Ngrid);

%% ========================
% 2) Define ALL parameter groups to include in ONE OAT heatmap
%% ========================
grp_diff = { 'alpha_1', 'alpha_2', 'alpha_R' };

grp_prolif = { 'beta_11', 'beta_20', 'beta_21', 'beta_R' };

grp_treg_inhib = { 'beta_12', 'beta_13', 'beta_22', 'beta_23' };

grp_cytokine_gate = { 'beta_F', 'beta_G', 'beta_I4', 'beta_I12' };

% 说明: alpha_Gstar / alpha_I2star / alpha_I4star = 0，不纳入（相对扰动无意义）
grp_alpha = { ...
    'alpha_F', ...
    'alpha_G', ...
    'alpha_I2', ...
    'alpha_I4', ...
    'alpha_I10', ...
    'alpha_I10star', ...
    'alpha_I12' ...
};

grp_K = { 'K_F', 'K_G', 'K_I2', 'K_I4', 'K_I10', 'K_I12' };

grp_init = { 'F0', 'G0', 'I20', 'I40', 'I100', 'I120' };

grp_lambda = { 'lambda_F', 'lambda_G', 'lambda_I2', 'lambda_I4', 'lambda_I10', 'lambda_I12' };

% 汇总（按你给的逻辑顺序拼接）
param_names = [grp_diff, grp_prolif, grp_treg_inhib, grp_cytokine_gate, grp_alpha, grp_K, grp_init, grp_lambda];

% 用于画分组分割线 + 表格 group 字段
group_names = [ ...
    repmat({'diff'},           1, numel(grp_diff)), ...
    repmat({'prolif'},         1, numel(grp_prolif)), ...
    repmat({'treg_inhib'},     1, numel(grp_treg_inhib)), ...
    repmat({'cyto_gate'},      1, numel(grp_cytokine_gate)), ...
    repmat({'alpha_rates'},    1, numel(grp_alpha)), ...
    repmat({'K_constants'},    1, numel(grp_K)), ...
    repmat({'cytokine_init'},  1, numel(grp_init)), ...
    repmat({'lambda_input'},   1, numel(grp_lambda)) ...
];

%% ========================
% 3) OAT settings
%% ========================
eps_rel = 0.10;      % 统一 ±10%（你可自行改）
eps_floor = 1e-12;   % 防止除零

outdir = 'fig_OAT_all';
if ~exist(outdir, 'dir'); mkdir(outdir); end

%% ========================
% 4) Baseline run
%% ========================
base = run_once(params, tspan, tq);
if ~base.ok
    error('Baseline run failed: ODE solver failed or non-finite outputs.');
end

P1_0 = base.P1;
P2_0 = base.P2;
dTau0 = base.tau2 - base.tau1;

fprintf('\n===== Baseline =====\n');
fprintf('P1=%.6g, tau1=%.6g | P2=%.6g, tau2=%.6g | dTau=%.6g\n', P1_0, base.tau1, P2_0, base.tau2, dTau0);
fprintf('Endpoint peaks? T1(start/end)=(%d/%d), T2(start/end)=(%d/%d)\n', ...
    base.flags.T1_at_start, base.flags.T1_at_end, base.flags.T2_at_start, base.flags.T2_at_end);

if base.flags.any_peak_at_endpoints
    fprintf(['[警告] Baseline 峰值落在时间窗端点，峰值时间与 dTau 可能不可信。\n' ...
             '建议：延长 tspan 右端（例如 [0 100]）并重新跑 OAT。\n']);
end

%% ========================
% 5) OAT loop: ALL params -> sensitivity matrix S (N x 3)
% Columns: [S_P1, S_P2, S_dTau]
%% ========================
N = numel(param_names);
S = nan(N, 3);

p_base_vec = nan(N,1);
ok_lo = false(N,1);
ok_hi = false(N,1);
end_lo = false(N,1);
end_hi = false(N,1);

for i = 1:N
    pname = param_names{i};
    p0 = params.(pname);
    p_base_vec(i) = p0;

    % 相对扰动要求 p0 > 0
    if ~(isfinite(p0) && p0 > 0)
        fprintf('[跳过] %s: baseline <= 0 or non-finite; relative OAT undefined.\n', pname);
        continue;
    end

    params_lo = params;
    params_hi = params;
    params_lo.(pname) = p0 * (1 - eps_rel);
    params_hi.(pname) = p0 * (1 + eps_rel);

    out_lo = run_once(params_lo, tspan, tq);
    out_hi = run_once(params_hi, tspan, tq);

    ok_lo(i) = out_lo.ok;
    ok_hi(i) = out_hi.ok;

    if ~out_lo.ok || ~out_hi.ok
        fprintf('[跳过] %s: ODE solve failed or non-finite outputs.\n', pname);
        continue;
    end

    end_lo(i) = out_lo.flags.any_peak_at_endpoints;
    end_hi(i) = out_hi.flags.any_peak_at_endpoints;

    % --- sensitivities ---
    % S = d ln(output) / d ln(param)  (centered finite difference)
    if abs(P1_0) < eps_floor
        S(i,1) = NaN;
    else
        S(i,1) = ((out_hi.P1 - out_lo.P1) / (2*eps_rel)) / P1_0;
    end

    if abs(P2_0) < eps_floor
        S(i,2) = NaN;
    else
        S(i,2) = ((out_hi.P2 - out_lo.P2) / (2*eps_rel)) / P2_0;
    end

    dTau_lo = out_lo.tau2 - out_lo.tau1;
    dTau_hi = out_hi.tau2 - out_hi.tau1;

    if abs(dTau0) < eps_floor
        % 若基线 dTau≈0，则不给“归一化”，只给绝对导数尺度
        S(i,3) = (dTau_hi - dTau_lo) / (2*eps_rel);
    else
        S(i,3) = ((dTau_hi - dTau_lo) / (2*eps_rel)) / dTau0;
    end
end
%% ========================
% 6) Make ONE big heatmap (WITH in-cell numbers) + robust color scaling
%% ========================

fig = figure('Name','OAT_ALL_heatmap','Color','w');
set(fig, 'Units','inches', 'Position',[1 1 10 14]);

S_alpha = isfinite(S);
hImg = imagesc(S);
set(hImg, 'AlphaData', S_alpha);   % NaN 透明

colormap(parula);
colorbar;

set(gca, 'YTick', 1:N, 'YTickLabel', param_names, 'TickLabelInterpreter','none');
set(gca, 'XTick', 1:3, 'XTickLabel', {'Th1 peak (P1)','Th2 peak (P2)','Time gap (dTau)'});
xtickangle(25);
set(gca, 'FontSize', 8);
title(sprintf('OAT sensitivity (relative, centered diff) | eps=\\pm%.0f%%', eps_rel*100));

% 关键: 用稳健色标，避免极端值挤压
Svec = S(S_alpha);
clim = prctile(abs(Svec), 95);     % 你也可以改成 90 或 97.5
if clim <= 0 || ~isfinite(clim)
    clim = max(abs(Svec));
end
set(gca, 'CLim', [-clim, clim]);   % 对称色标，突出正负影响方向

% 画组分割线
hold on;
cut_idx = group_cut_indices(group_names);
for k = 1:numel(cut_idx)
    y = cut_idx(k) + 0.5;
    plot([0.5 3.5], [y y], 'k-', 'LineWidth', 1);
end
hold off;

% 写回格内数值，避免“颜色幻觉”
for r = 1:N
    for c = 1:3
        if isfinite(S(r,c))
            text(c, r, sprintf('%.2f', S(r,c)), ...
                'HorizontalAlignment','center', ...
                'FontSize', 7, 'Color','k');
        end
    end
end

save_figure(fig, fullfile(outdir, sprintf('OAT_ALL_heatmap_eps_%g.png', eps_rel)));


%% ========================
% 7) Build OAT table + save
%% ========================
oat_table = table( ...
    string(param_names(:)), ...
    string(group_names(:)), ...
    p_base_vec(:), ...
    repmat(eps_rel, N, 1), ...
    S(:,1), S(:,2), S(:,3), ...
    ok_lo(:), ok_hi(:), ...
    end_lo(:), end_hi(:), ...
    'VariableNames', {'Param','Group','Baseline','EpsRel','S_P1','S_P2','S_dTau','OK_lo','OK_hi','Endpoint_lo','Endpoint_hi'} );

disp(oat_table);

try
    writetable(oat_table, fullfile(outdir, sprintf('OAT_ALL_table_eps_%g.csv', eps_rel)));
catch
    warning('writetable failed. Table CSV not saved.');
end

fprintf('\n[Done] One big OAT heatmap + table saved to folder: %s\n', outdir);

%% ========================
% Local functions (must be at end of file)
%% ========================

function idx = group_cut_indices(group_names)
% 返回每个组结束的行号（用于画分割线）
idx = [];
if isempty(group_names); return; end
g = string(group_names);
for i = 1:numel(g)-1
    if g(i) ~= g(i+1)
        idx(end+1) = i; %#ok<AGROW>
    end
end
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
