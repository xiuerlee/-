%% ============================================================
% PRCC analysis for cytokine initial values (X0) + lambdas (lambda_X)
% Method: LHS sampling + PRCC (rank-based partial correlation)
% Output: 2 figures (init group, lambda group), each with 3 panels (P1, P2, DeltaTau)
% Single-file script: ALL local functions must be at END.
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

% Baseline lambdas: DEFINE ONCE as baseline point (then treat as independent parameters)
params.lambda_F   = params.F0   * params.delta_F;
params.lambda_G   = params.G0   * params.delta_G;
params.lambda_I2  = params.I20  * params.delta_I2;
params.lambda_I4  = params.I40  * params.delta_I4;
params.lambda_I10 = params.I100 * params.delta_I10;
params.lambda_I12 = params.I120 * params.delta_I12;

%% ========================
% 1) Choose variables: init values + lambdas (decoupled)
%% ========================
include_G = false;  % 默认排除 TGF-beta1 对应的 G0 与 lambda_G

grp_init_name   = 'Cytokine initial values (X0)';
grp_lambda_name = 'Background inputs (lambdas)';

grp_init   = {'F0','I20','I40','I100','I120'};
grp_lambda = {'lambda_F','lambda_I2','lambda_I4','lambda_I10','lambda_I12'};

if include_G
    grp_init   = [grp_init,   {'G0'}];
    grp_lambda = [grp_lambda, {'lambda_G'}];
end

var_names = [grp_init, grp_lambda];
k = numel(var_names);

%% ========================
% 2) Sampling config (LHS)
%% ========================
Nsamp = 800;                 % 你可按速度改成 500~2000
use_log_uniform = true;      % 正参数推荐 log-uniform
use_SE_bounds_for_init = true;

% 方案A: 用实验 mean ± SE 给初值设范围(更“像实验误差”)
% 这些 SE 来自你表格:
% IL-2: 6.44 ± 0.84
% IL-4: 1.32 ± 0.15
% IL-10: 6.45 ± 2.79
% IL-12: 3.62 ± 0.34
% IFN-gamma: 19.65 ± 8.00
SE_map = struct( ...
    'F0',   8.00, ...
    'I20',  0.84, ...
    'I40',  0.15, ...
    'I100', 2.79, ...
    'I120', 0.34, ...
    'G0',   0.0 ... % 默认不用
);

% 方案B: 统一倍数范围(当你不想用 SE 或 SE 很不可靠时)
factor_init   = 2.0;
factor_lambda = 2.0;

% lambda 的范围策略:
% 若你认为 lambda 的不确定性与对应初值同量级，可设为 true
lambda_follow_init_rel = true;

%% ========================
% 3) Simulation window + uniform grid
%% ========================
tspan = [0 50];
Ngrid = 2001;
tq = linspace(tspan(1), tspan(2), Ngrid);

%% ========================
% 4) Build bounds
%% ========================
lb = nan(1,k);
ub = nan(1,k);

for j = 1:k
    name = var_names{j};
    p0 = params.(name);

    is_init = any(strcmp(name, grp_init));
    is_lambda = any(strcmp(name, grp_lambda));

    if is_init && use_SE_bounds_for_init
        se = 0;
        if isfield(SE_map, name); se = SE_map.(name); end
        if se > 0
            lb(j) = max(1e-12, p0 - se);
            ub(j) = p0 + se;
        else
            lb(j) = max(1e-12, p0 / factor_init);
            ub(j) = p0 * factor_init;
        end
    elseif is_init
        lb(j) = max(1e-12, p0 / factor_init);
        ub(j) = p0 * factor_init;
    elseif is_lambda
        if lambda_follow_init_rel
            % 用对应初值的相对 SE 或倍数，映射给 lambda
            mapped = map_lambda_to_init(name);
            init0 = params.(mapped);
            if use_SE_bounds_for_init && isfield(SE_map, mapped) && SE_map.(mapped) > 0
                rel = SE_map.(mapped) / init0;
                lb(j) = max(1e-12, p0 * (1 - rel));
                ub(j) = p0 * (1 + rel);
            else
                lb(j) = max(1e-12, p0 / factor_lambda);
                ub(j) = p0 * factor_lambda;
            end
        else
            lb(j) = max(1e-12, p0 / factor_lambda);
            ub(j) = p0 * factor_lambda;
        end
    else
        lb(j) = max(1e-12, p0 / 2.0);
        ub(j) = p0 * 2.0;
    end

    if ub(j) <= lb(j)
        ub(j) = lb(j) * 1.1;
    end
end

%% ========================
% 5) LHS sampling
%% ========================
U = latin_hypercube(Nsamp, k);

if use_log_uniform
    X = nan(Nsamp, k);
    for j = 1:k
        X(:,j) = 10.^( log10(lb(j)) + U(:,j) .* (log10(ub(j)) - log10(lb(j))) );
    end
else
    X = lb + U .* (ub - lb);
end

%% ========================
% 6) Run model for each sample
%% ========================
P1   = nan(Nsamp,1);
P2   = nan(Nsamp,1);
dTau = nan(Nsamp,1);
ok   = false(Nsamp,1);

for i = 1:Nsamp
    pi = params;

    % assign sampled parameters (init + lambda decoupled)
    for j = 1:k
        pi.(var_names{j}) = X(i,j);
    end

    out = run_once(pi, tspan, tq);

    if out.ok
        ok(i) = true;
        P1(i) = out.P1;
        P2(i) = out.P2;
        dTau(i) = out.tau2 - out.tau1;
    end

    if mod(i, max(1,round(Nsamp/10))) == 0
        fprintf('Progress: %d / %d (ok=%d)\n', i, Nsamp, sum(ok));
    end
end

Xok = X(ok,:);
P1ok = P1(ok);
P2ok = P2(ok);
dTauok = dTau(ok);

n_ok = size(Xok,1);
fprintf('\nFinished. Successful runs: %d / %d\n', n_ok, Nsamp);

%% ========================
% 7) PRCC
%% ========================
prcc_P1   = prcc_rank(Xok, P1ok);
prcc_P2   = prcc_rank(Xok, P2ok);
prcc_dTau = prcc_rank(Xok, dTauok);

print_top(var_names, prcc_P1,   'P1 (Th1 peak)');
print_top(var_names, prcc_P2,   'P2 (Th2 peak)');
print_top(var_names, prcc_dTau, 'DeltaTau (tau2 - tau1)');

%% ========================
% 8) Two figures: init-group and lambda-group
%% ========================
outdir = 'fig_PRCC_init_lambda';
if ~exist(outdir, 'dir'); mkdir(outdir); end

idx_init   = 1:numel(grp_init);
idx_lambda = (numel(grp_init)+1):k;

make_group_figure(var_names, prcc_P1, prcc_P2, prcc_dTau, idx_init,   grp_init_name,   outdir, 'PRCC_init.png');
make_group_figure(var_names, prcc_P1, prcc_P2, prcc_dTau, idx_lambda, grp_lambda_name, outdir, 'PRCC_lambda.png');

fprintf('\n[Saved] Figures saved to folder: %s\n', outdir);

%% ============================================================
% Local functions (MUST be at end of file)
%% ============================================================

function mapped = map_lambda_to_init(lambda_name)
% map lambda_X -> X0 name
switch lambda_name
    case 'lambda_F',   mapped = 'F0';
    case 'lambda_G',   mapped = 'G0';
    case 'lambda_I2',  mapped = 'I20';
    case 'lambda_I4',  mapped = 'I40';
    case 'lambda_I10', mapped = 'I100';
    case 'lambda_I12', mapped = 'I120';
    otherwise,         mapped = '';
end
end

function U = latin_hypercube(N, k)
U = zeros(N,k);
for j = 1:k
    edges = (0:N)'/N;
    u = edges(1:end-1) + (edges(2:end)-edges(1:end-1)).*rand(N,1);
    U(:,j) = u(randperm(N));
end
end

function r = prcc_rank(X, y)
[n,k] = size(X);
XR = zeros(n,k);
for j = 1:k
    XR(:,j) = rank_with_ties(X(:,j));
end
yR = rank_with_ties(y);

r = nan(k,1);
for i = 1:k
    others = setdiff(1:k, i);
    Z = [ones(n,1), XR(:,others)];
    ri = XR(:,i) - Z*(Z\XR(:,i));
    ry = yR     - Z*(Z\yR);
    c = corrcoef(ri, ry);
    r(i) = c(1,2);
end
end

function rk = rank_with_ties(x)
[xx, idx] = sort(x(:));
n = numel(xx);
rk_sorted = zeros(n,1);
i = 1;
while i <= n
    j = i;
    while j < n && xx(j+1) == xx(i)
        j = j + 1;
    end
    rk_sorted(i:j) = (i + j) / 2;
    i = j + 1;
end
rk = zeros(n,1);
rk(idx) = rk_sorted;
rk = rk(:);
end

function print_top(var_names, r, tag)
[~, idx] = sort(abs(r), 'descend');
topn = min(6, numel(r));
fprintf('\nTop-%d |PRCC| for %s:\n', topn, tag);
for t = 1:topn
    i = idx(t);
    fprintf('  %d) %-12s  PRCC = %+0.4f\n', t, var_names{i}, r(i));
end
end

function make_group_figure(var_names, prcc_P1, prcc_P2, prcc_dTau, idx, group_title, outdir, fname)
names_g = string(var_names(idx));

fig = figure('Color','w','Name',['PRCC - ' group_title]);
tiledlayout(1,3,'Padding','compact','TileSpacing','compact');

nexttile;
bar(categorical(names_g), prcc_P1(idx));
xlabel('Parameter'); ylabel('PRCC');
title([group_title ': vs P1']);
grid on; xtickangle(45);

nexttile;
bar(categorical(names_g), prcc_P2(idx));
xlabel('Parameter'); ylabel('PRCC');
title([group_title ': vs P2']);
grid on; xtickangle(45);

nexttile;
bar(categorical(names_g), prcc_dTau(idx));
xlabel('Parameter'); ylabel('PRCC');
title([group_title ': vs \Delta\tau']);
grid on; xtickangle(45);

save_figure(fig, fullfile(outdir, fname));
end

function save_figure(fig, filepath)
try
    exportgraphics(fig, filepath, 'Resolution', 300);
catch
    saveas(fig, filepath);
end
end

function out = run_once(params, tspan, tq)
out.ok = true;
try
    % IMPORTANT: y0 uses sampled initial values, but lambdas are independent inputs in ODE
    y0 = [1000, 0, 0, 0, params.F0, params.G0, params.I20, params.I40, params.I100, params.I120];

    odeopt = odeset('RelTol',1e-6,'AbsTol',1e-9,'NonNegative',1:10);
    [t, y] = ode45(@(t, y) simplifiedmodel(t, y, params), tspan, y0, odeopt);

    if any(~isfinite(y(:))) || any(~isfinite(t(:)))
        out.ok = false; return;
    end

    yq = interp1(t, y, tq, 'pchip');
    T1 = yq(:,3);
    T2 = yq(:,4);

    out.t = tq(:);
    [out.P1, out.tau1] = first_peak(out.t, T1);
    [out.P2, out.tau2] = first_peak(out.t, T2);

catch
    out.ok = false;
end
end

function [pmax, tmax] = first_peak(t, x)
pmax = max(x);
idx_first = find(x == pmax, 1, 'first');
tmax = t(idx_first);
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
dI4_dt  = params.lambda_I4  + params.alpha_I4 * T2 + params.alpha_I4star * DM - params.delta_I4  * I4;
dI10_dt = params.lambda_I10 + params.alpha_I10star * R + params.alpha_I10 * T2 - params.delta_I10 * I10;
dI12_dt = params.lambda_I12 + params.alpha_I12 * DM - params.delta_I12 * I12;

dydt = [dT0_dt; dR_dt; dT1_dt; dT2_dt; dF_dt; dG_dt; dI2_dt; dI4_dt; dI10_dt; dI12_dt];
dydt = dydt(:);
end
