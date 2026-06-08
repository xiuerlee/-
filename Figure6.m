clear; clc;

params = struct( ...
    'lambda_0', 2, 'alpha_1', 0.1, 'alpha_2', 0.1, 'alpha_R', 0.1, 'delta_0', 0.002, ...
    'rho_I2', 0.3,  'beta_I10', 0.15, 'beta_IG', 0.15, 'delta_1', 0.12, ...
    'rho_I4', 0.12,  'beta_I10star', 0.15, 'beta_IGstar', 0.15, 'delta_2', 0.12, ...
    'rho_R',  0.3, 'delta_R', 0.2, ...
    'alpha_F', 0.293,  'delta_F', 2.16,  'K_F', 8, ...
    'alpha_I4', 0.007998, 'alpha_I4star', 0.0, 'delta_I4', 19.53, 'K_I4', 0.4, ...
    'alpha_I2', 0.0267,   'alpha_I2star', 0.0, 'delta_I2', 2.376, 'K_I2', 1.55, ...
    'alpha_I12', 0.02, 'delta_I12', 1.38, 'K_I12', 4, ...
    'alpha_I10', 4.43e-3, 'alpha_I10star', 0.0079, 'delta_I10', 8.32, 'K_I10', 0.6, ...
    'alpha_G', 1.3367e-4, 'alpha_Gstar', 0.0, 'delta_G', 6.12, 'K_G',2.5, ...
    'beta_F', 2, 'beta_G', 2, 'beta_I4', 2, 'beta_I12', 2, ...
    'F0',  5.21,'G0',  5.24, 'I20',  2.9, 'I40',  0.63,  'I100', 0.89, 'I120', 2.64, ...
    'DM', 480 );

tspan = [0 50];
Ngrid = 20001;
tq = linspace(tspan(1), tspan(2), Ngrid);

grp_diff = { 'alpha_1', 'alpha_2', 'alpha_R' };

grp_prolif = { 'rho_I2', 'rho_I4', 'rho_R' };

grp_treg_inhib = { 'beta_I10', 'beta_IG', 'beta_I10star', 'beta_IGstar' };

grp_cytokine_gate = { 'beta_F', 'beta_G', 'beta_I4', 'beta_I12' };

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

grp_cell_source = { 'lambda_0' };

grp_DM = { 'DM' };

param_names = [grp_diff, grp_prolif, grp_treg_inhib, grp_cytokine_gate, ...
               grp_alpha, grp_K, grp_init, grp_cell_source, grp_DM];

group_names = [ ...
    repmat({'diff'},           1, numel(grp_diff)), ...
    repmat({'prolif'},         1, numel(grp_prolif)), ...
    repmat({'treg_inhib'},     1, numel(grp_treg_inhib)), ...
    repmat({'cyto_gate'},      1, numel(grp_cytokine_gate)), ...
    repmat({'alpha_rates'},    1, numel(grp_alpha)), ...
    repmat({'K_constants'},    1, numel(grp_K)), ...
    repmat({'cytokine_init'},  1, numel(grp_init)), ...
    repmat({'cell_source'},    1, numel(grp_cell_source)), ...
    repmat({'DM'},             1, numel(grp_DM)) ...
];

eps_rel   = 0.20;
eps_floor = 1e-12;

outdir = 'fig_OAT_QSS_no_deathrates';
if ~exist(outdir, 'dir'); mkdir(outdir); end

base = run_once(params, tspan, tq);
if ~base.ok
    error('Baseline run failed: ODE solver failed or non-finite outputs.');
end

P1_0   = base.P1;
P2_0   = base.P2;
dTau0  = base.tau2 - base.tau1;

fprintf('\n===== Baseline (QSS cytokines) =====\n');
fprintf('P1=%.6g, tau1=%.6g | P2=%.6g, tau2=%.6g | dTau=%.6g\n', P1_0, base.tau1, P2_0, base.tau2, dTau0);
fprintf('Endpoint peaks? T1(start/end)=(%d/%d), T2(start/end)=(%d/%d)\n', ...
    base.flags.T1_at_start, base.flags.T1_at_end, base.flags.T2_at_start, base.flags.T2_at_end);

if base.flags.any_peak_at_endpoints
    fprintf(['[Warning] Baseline peak occurs at a time-window endpoint, so the peak time and dTau may be unreliable.\n' ...
             'Suggestion: extend the right end of tspan (e.g. [0 100]) and rerun the OAT analysis.\n']);
end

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

    if ~(isfinite(p0) && p0 > 0)
        fprintf('[Skip] %s: baseline <= 0 or non-finite; relative OAT is undefined.\n', pname);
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
        fprintf('[Skip] %s: ODE solve failed or non-finite outputs.\n', pname);
        continue;
    end

    end_lo(i) = out_lo.flags.any_peak_at_endpoints;
    end_hi(i) = out_hi.flags.any_peak_at_endpoints;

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
        S(i,3) = (dTau_hi - dTau_lo) / (2*eps_rel);
    else
        S(i,3) = ((dTau_hi - dTau_lo) / (2*eps_rel)) / dTau0;
    end
end

fig = figure('Name','OAT_QSS_heatmap','Color','w');
set(fig, 'Units','inches', 'Position',[1 1 10 14]);

S_alpha = isfinite(S);
hImg = imagesc(S);
set(hImg, 'AlphaData', S_alpha);

colormap(parula);
colorbar;

set(gca, 'YTick', 1:N, 'YTickLabel', param_names, 'TickLabelInterpreter','none');
set(gca, 'XTick', 1:3, 'XTickLabel', {'Th1 peak (P1)','Th2 peak (P2)','Time gap (dTau)'} );
xtickangle(25);
set(gca, 'FontSize', 8);
title(sprintf('OAT sensitivity (QSS, no death-rate OAT) | eps=\\pm%.0f%%', eps_rel*100));

Svec = S(S_alpha);
if isempty(Svec)
    clim = 1;
else
    clim = prctile(abs(Svec), 95);
    if clim <= 0 || ~isfinite(clim)
        clim = max(abs(Svec));
        if ~isfinite(clim) || clim <= 0
            clim = 1;
        end
    end
end
set(gca, 'CLim', [-clim, clim]);

hold on;
cut_idx = group_cut_indices(group_names);
for k = 1:numel(cut_idx)
    y = cut_idx(k) + 0.5;
    plot([0.5 3.5], [y y], 'k-', 'LineWidth', 1);
end
hold off;

for r = 1:N
    for c = 1:3
        if isfinite(S(r,c))
            text(c, r, sprintf('%.2f', S(r,c)), ...
                'HorizontalAlignment','center', ...
                'FontSize', 7, 'Color','k');
        end
    end
end

save_figure(fig, fullfile(outdir, sprintf('OAT_QSS_heatmap_eps_%g.png', eps_rel)));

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
    writetable(oat_table, fullfile(outdir, sprintf('OAT_QSS_table_eps_%g.csv', eps_rel)));
catch
    warning('writetable failed. Table CSV was not saved.');
end

fprintf('\n[Done] QSS OAT heatmap and table saved to folder: %s\n', outdir);

function idx = group_cut_indices(group_names)
idx = [];
if isempty(group_names); return; end
g = string(group_names);
for i = 1:numel(g)-1
    if g(i) ~= g(i+1)
        idx(end+1) = i;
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
out.ok = true;
try
    y0 = [1000; 0; 0; 0];

    opts = odeset('RelTol',1e-7,'AbsTol',1e-9);
    [t, y] = ode45(@(t, y) simplifiedmodel(t, y, params), tspan, y0, opts);

    if any(~isfinite(y(:))) || any(~isfinite(t(:)))
        out.ok = false;
        return;
    end

    yq = interp1(t, y, tq, 'pchip');

    out.t  = tq(:);
    out.T0 = yq(:,1);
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