%% ============================================================
% LHS + PRCC for simplifiedmodel
% Parameters grouped into 4 classes, output 4 figures.
% Single-file script: ALL local functions are at the END.
%% ============================================================
clear; clc;

%% ========================
% 0) Baseline parameters
%    (Fixed death/clearance rates are kept but NOT sampled.)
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

% Baseline lambdas (fixed here; not sampled in this script)
params.lambda_F   = params.F0   * params.delta_F;
params.lambda_G   = params.G0   * params.delta_G;
params.lambda_I2  = params.I20  * params.delta_I2;
params.lambda_I4  = params.I40  * params.delta_I4;
params.lambda_I10 = params.I100 * params.delta_I10;
params.lambda_I12 = params.I120 * params.delta_I12;

%% ========================
% 1) What to sample (4 groups)
%% ========================
grp1_name = 'Differentiation';
grp1 = {'alpha_1','alpha_2','alpha_R'};

grp2_name = 'Proliferation';
grp2 = {'beta_11','beta_20','beta_21','beta_R'};

grp3_name = 'Treg/Cell inhibition terms';
grp3 = {'beta_12','beta_13','beta_22','beta_23'};

grp4_name = 'Cytokine inhibition constants (gating betas)';
grp4 = {'beta_F','beta_G','beta_I4','beta_I12'};

groups = {grp1, grp2, grp3, grp4};
group_names = {grp1_name, grp2_name, grp3_name, grp4_name};

% Flatten all variable names for joint LHS sampling
var_names = [grp1, grp2, grp3, grp4];
k = numel(var_names);

%% ========================
% 2) LHS settings + bounds
%% ========================
Nsamp  = 800;      % 建议 500-2000，取决于你电脑速度
factor = 2.0;      % 默认范围: [p0/factor, p0*factor] = [0.5x, 2x]

lb = nan(1,k);
ub = nan(1,k);
for j = 1:k
    name = var_names{j};
    p0 = params.(name);
    lb(j) = p0 / factor;
    ub(j) = p0 * factor;
end

% Simulation window + uniform grid (peak extraction on tq)
tspan = [0 50];
Ngrid = 2001;
tq = linspace(tspan(1), tspan(2), Ngrid);

%% ========================
% 3) Generate LHS samples (jointly)
%% ========================
U = latin_hypercube(Nsamp, k);      % in [0,1]
X = lb + U .* (ub - lb);            % Nsamp x k

%% ========================
% 4) Run model for each sample
%% ========================
P1   = nan(Nsamp,1);
P2   = nan(Nsamp,1);
dTau = nan(Nsamp,1);
ok   = false(Nsamp,1);

for i = 1:Nsamp
    pi = params;

    % assign sampled parameters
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

    % 可选：进度输出（避免刷屏就不打印每步）
    if mod(i, max(1,round(Nsamp/10))) == 0
        fprintf('Progress: %d / %d (ok=%d)\n', i, Nsamp, sum(ok));
    end
end

% Filter successful runs
Xok = X(ok,:);
P1ok = P1(ok);
P2ok = P2(ok);
dTauok = dTau(ok);

n_ok = size(Xok,1);
fprintf('\nFinished. Successful runs: %d / %d\n', n_ok, Nsamp);

if n_ok < max(50, k+5)
    fprintf('[警告] 成功样本太少，PRCC 不稳定。优先检查 ODE 失败原因或降低采样范围 factor。\n');
end

%% ========================
% 5) PRCC (rank-based, controlling other parameters)
%% ========================
prcc_P1   = prcc_rank(Xok, P1ok);
prcc_P2   = prcc_rank(Xok, P2ok);
prcc_dTau = prcc_rank(Xok, dTauok);

% Print top-5 by |PRCC|
print_top(var_names, prcc_P1,   'P1 (Th1 peak)');
print_top(var_names, prcc_P2,   'P2 (Th2 peak)');
print_top(var_names, prcc_dTau, 'DeltaTau (tau2 - tau1)');

%% ========================
% 6) Make 4 figures (each group one figure, 3 panels)
%% ========================
outdir = 'fig_LHS_PRCC';
if ~exist(outdir, 'dir'); mkdir(outdir); end

% Build an index map for groups
idx_groups = cell(1,4);
start_idx = 1;
for g = 1:4
    idx_groups{g} = start_idx:(start_idx + numel(groups{g}) - 1);
    start_idx = start_idx + numel(groups{g});
end

for g = 1:4
    idx = idx_groups{g};
    names_g = string(var_names(idx));

    fig = figure('Color','w','Name',['PRCC - ' group_names{g}]);
    tiledlayout(1,3,'Padding','compact','TileSpacing','compact');

    nexttile;
    bar(categorical(names_g), prcc_P1(idx));
    xlabel('Parameter'); ylabel('PRCC');
    title([group_names{g} ': vs P1']);
    grid on; xtickangle(45);

    nexttile;
    bar(categorical(names_g), prcc_P2(idx));
    xlabel('Parameter'); ylabel('PRCC');
    title([group_names{g} ': vs P2']);
    grid on; xtickangle(45);

    nexttile;
    bar(categorical(names_g), prcc_dTau(idx));
    xlabel('Parameter'); ylabel('PRCC');
    title([group_names{g} ': vs \Delta\tau']);
    grid on; xtickangle(45);

    save_figure(fig, fullfile(outdir, sprintf('PRCC_group_%d.png', g)));
end

fprintf('\n[Saved] PRCC figures saved to folder: %s\n', outdir);

%% ============================================================
% Local functions (MUST be at end of file)
%% ============================================================

function U = latin_hypercube(N, k)
% Minimal Latin Hypercube sampler without toolbox.
% Output U in [0,1], size N x k.
U = zeros(N,k);
for j = 1:k
    edges = (0:N)'/N;
    % sample one point uniformly within each bin
    u = edges(1:end-1) + (edges(2:end)-edges(1:end-1)).*rand(N,1);
    % random permutation
    U(:,j) = u(randperm(N));
end
end

function r = prcc_rank(X, y)
% PRCC via residualization on ranks:
% 1) rank-transform X and y
% 2) for each parameter i:
%    ri = resid(rank(X_i) ~ rank(X_others))
%    ry = resid(rank(y)   ~ rank(X_others))
%    r  = corr(ri, ry)
[n,k] = size(X);
XR = zeros(n,k);
for j = 1:k
    XR(:,j) = rank_with_ties(X(:,j));
end
yR = rank_with_ties(y);

r = nan(k,1);
for i = 1:k
    others = setdiff(1:k, i);

    Z = [ones(n,1), XR(:,others)];      % include intercept
    ri = XR(:,i) - Z*(Z\XR(:,i));
    ry = yR     - Z*(Z\yR);

    c = corrcoef(ri, ry);
    r(i) = c(1,2);
end
end

function rk = rank_with_ties(x)
% Average ranks for ties, no toolbox.
[xx, idx] = sort(x(:));
n = numel(xx);
rk_sorted = zeros(n,1);

i = 1;
while i <= n
    j = i;
    while j < n && xx(j+1) == xx(i)
        j = j + 1;
    end
    % average rank for ties in [i..j]
    rk_sorted(i:j) = (i + j) / 2;
    i = j + 1;
end

rk = zeros(n,1);
rk(idx) = rk_sorted;
rk = rk(:);
end

function print_top(var_names, r, tag)
[~, idx] = sort(abs(r), 'descend');
topn = min(5, numel(r));
fprintf('\nTop-%d |PRCC| for %s:\n', topn, tag);
for t = 1:topn
    i = idx(t);
    fprintf('  %d) %-10s  PRCC = %+0.4f\n', t, var_names{i}, r(i));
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
% run ODE once, extract peaks on uniform grid
out.ok = true;
try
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
dI4_dt  = params.lambda_I4  + params.alpha_I4 * T2 + params.alpha_I4star * DM - params.delta_I4 * I4;
dI10_dt = params.lambda_I10 + params.alpha_I10star * R + params.alpha_I10 * T2 - params.delta_I10 * I10;
dI12_dt = params.lambda_I12 + params.alpha_I12 * DM - params.delta_I12 * I12;

dydt = [dT0_dt; dR_dt; dT1_dt; dT2_dt; dF_dt; dG_dt; dI2_dt; dI4_dt; dI10_dt; dI12_dt];
dydt = dydt(:);
end
