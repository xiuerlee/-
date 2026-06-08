%% ============================================================
% OAT heatmap with numeric labels:
%   (A) cytokine initial values (X0)
%   (B) lambdas (background inputs)
% Single-file script: ALL local functions must be at END.
%% ============================================================
clear; clc;

%% ========================
% Baseline parameters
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

% Baseline lambdas: define once, then treat as independent parameters
params.lambda_F   = params.F0   * params.delta_F;
params.lambda_G   = params.G0   * params.delta_G;
params.lambda_I2  = params.I20  * params.delta_I2;
params.lambda_I4  = params.I40  * params.delta_I4;
params.lambda_I10 = params.I100 * params.delta_I10;
params.lambda_I12 = params.I120 * params.delta_I12;

%% ========================
% Groups to analyze
%% ========================
include_G = false;  % false: exclude TGF-beta1 (G0 and lambda_G)

init_names   = {'F0','I20','I40','I100','I120'};
lambda_names = {'lambda_F','lambda_I2','lambda_I4','lambda_I10','lambda_I12'};

if include_G
    init_names   = [init_names,   {'G0'}];
    lambda_names = [lambda_names, {'lambda_G'}];
end

%% ========================
% OAT config
%% ========================
eps_init   = 0.10;   % ±10% for initial values
eps_lambda = 0.10;   % ±10% for lambdas

tspan = [0 50];
Ngrid = 2001;
tq = linspace(tspan(1), tspan(2), Ngrid);

outdir = 'fig_OAT_heatmap';
if ~exist(outdir, 'dir'); mkdir(outdir); end

%% ========================
% Baseline run (for normalization)
%% ========================
base = run_once(params, tspan, tq);
if ~base.ok
    error('Baseline ODE failed. Please check parameter settings.');
end

%% ========================
% Heatmap A: initial values (lambdas fixed)
%% ========================
S_init = oat_matrix(params, base, tspan, tq, init_names, eps_init);
plot_heatmap_with_values(S_init, init_names, ...
    'OAT heatmap: initial values (X0)', ...
    fullfile(outdir, 'OAT_heatmap_init.png'));

%% ========================
% Heatmap B: lambdas (initial values fixed)
%% ========================
S_lambda = oat_matrix(params, base, tspan, tq, lambda_names, eps_lambda);
plot_heatmap_with_values(S_lambda, lambda_names, ...
    'OAT heatmap: background inputs (lambdas)', ...
    fullfile(outdir, 'OAT_heatmap_lambda.png'));

fprintf('\n[Saved] Two heatmaps saved to folder: %s\n', outdir);

%% ============================================================
% Local functions (MUST be at end of file)
%% ============================================================

function S = oat_matrix(params, base, tspan, tq, names, eps_rel)
% rows=parameters, cols=[P1, P2, DeltaTau]
n = numel(names);
S = nan(n,3);

for i = 1:n
    pname = names{i};
    p0 = params.(pname);

    p_lo = params; p_hi = params;
    p_lo.(pname) = p0 * (1 - eps_rel);
    p_hi.(pname) = p0 * (1 + eps_rel);

    out_lo = run_once(p_lo, tspan, tq);
    out_hi = run_once(p_hi, tspan, tq);

    if ~out_lo.ok || ~out_hi.ok
        fprintf('[skip] %s failed in ODE\n', pname);
        continue;
    end

    % P1, P2: normalized sensitivity (log-sensitivity approx)
    S(i,1) = ((out_hi.P1 - out_lo.P1) / (2*eps_rel)) / base.P1;
    S(i,2) = ((out_hi.P2 - out_lo.P2) / (2*eps_rel)) / base.P2;

    % DeltaTau
    dTau0   = base.tau2 - base.tau1;
    dTau_lo = out_lo.tau2 - out_lo.tau1;
    dTau_hi = out_hi.tau2 - out_hi.tau1;

    if abs(dTau0) < 1e-8
        S(i,3) = (dTau_hi - dTau_lo) / (2*eps_rel);      % non-normalized protection
    else
        S(i,3) = ((dTau_hi - dTau_lo) / (2*eps_rel)) / dTau0;
    end
end
end

function plot_heatmap_with_values(S, row_names, ttl, savepath)
col_names = {'P1 (Th1 peak)','P2 (Th2 peak)','DeltaTau (tau2-tau1)'};

S_plot = S;
S_plot(~isfinite(S_plot)) = 0;

% symmetric color scaling
m = max(abs(S_plot(:)));
if m < 1e-12; m = 1; end

fig = figure('Color','w','Name',ttl);
imagesc(S_plot);
caxis([-m, m]);
colormap(parula);  % 你之前若用默认，这里保持一致即可
cb = colorbar;
cb.Label.String = 'Normalized sensitivity';

title(ttl);
xlabel('Outputs');
ylabel('Parameters');

set(gca,'XTick',1:3,'XTickLabel',col_names);
set(gca,'YTick',1:numel(row_names),'YTickLabel',row_names);
xtickangle(20);
set(gca,'TickLength',[0 0]);

% Draw borders (grid lines)
hold on;
for r = 0.5:1:(size(S_plot,1)+0.5)
    plot([0.5, size(S_plot,2)+0.5],[r,r],'k-','LineWidth',0.3);
end
for c = 0.5:1:(size(S_plot,2)+0.5)
    plot([c,c],[0.5, size(S_plot,1)+0.5],'k-','LineWidth',0.3);
end

% Numeric labels in cells
fmt = '%.3g';  % 你若想固定两位小数，把它改成 '%.2f'
for i = 1:size(S_plot,1)
    for j = 1:size(S_plot,2)
        v = S_plot(i,j);

        % choose text color for readability
        if abs(v) > 0.55*m
            tcolor = 'w';
        else
            tcolor = 'k';
        end

        text(j, i, sprintf(fmt, v), ...
            'HorizontalAlignment','center', ...
            'VerticalAlignment','middle', ...
            'FontSize', 10, ...
            'FontWeight','normal', ...
            'Color', tcolor);
    end
end
hold off;

save_figure(fig, savepath);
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

