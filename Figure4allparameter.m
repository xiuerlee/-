clear; clc;

params = struct( ...
    'lambda_H', 500, 'tau', 1.03*10^-5, 'delta_H', 0.001, ... 
    'r_C', 0.007, 'delta_I', 1.2, 'n', 1.58, 'r_A', 0.004, 'delta_V', 1, ...
    'lambda_D',1 ,'alpha_D', 0.01, 'delta_D',0.001, ... 
    'delta_DM', 0.5,'beta_D', 0.2,'beta_Dstar',0.2, ... 
    'lambda_0', 2, 'alpha_1', 0.1, 'alpha_2', 0.1, 'alpha_R', 0.1, 'delta_0', 0.002, ... 
    'rho_I2', 0.3, 'beta_I10',0.15, 'beta_IG',0.15, 'delta_1', 0.12, ... 
    'rho_I4', 0.12, 'beta_I10star', 0.15, 'beta_IGstar',0.15, 'delta_2', 0.12,... 
    'rho_R',0.3,'delta_R', 0.2, ... 
    'lambda_C', 2, 's_1', 9.52*10^-5, 'alpha_C',0.2, 'delta_C', 0.002, 'delta_CA', 0.18, ...
    'lambda_B',2, 's_2', 3*10^-4, 's_3',0.05,'alpha_Bstar',0.15, ...
    'alpha_B',0.2, 'delta_B', 0.002, 'delta_Bstar',10, 'delta_BA', 0.2518,...
    'pi_A', 0.06, 'delta_A', 0.04,...
    'alpha_F',0.293,'delta_F',2.16, 'K_F',8, ... 
    'alpha_I4',0.007998,'alpha_I4star',0.0, 'delta_I4', 19.53, 'K_I4',0.4, ... 
    'alpha_I2',0.0267,'alpha_I2star',0.0, 'delta_I2', 2.376, 'K_I2', 1.55,... 
    'alpha_I12',0.02,'delta_I12',1.38, 'K_I12',4, ...
    'alpha_I10',4.43*10^-3,'alpha_I10star',0.0079,'delta_I10',8.32 , 'K_I10',0.6, ...
    'alpha_G',1.3367*10^-4,'alpha_Gstar',0.0, 'delta_G',6.12, 'K_G',2.5,...
    'beta_F',2,'beta_G',2,'beta_I4',2,'beta_I12',2 ...
    );

y0 = [500000, 0, 10, 1000, 0, 1000, 0, 0, 1000, 0, 0, 1000, 0, 0, 0, 5.21, 5.24,2.9, 0.63, 0.89, 2.64];

tspan = [0 50];

N = 120;
seed = 7;
rng(seed);

clipImmune = [0.8 1.25];

cv_th   = 0.20;
cv_prod = 0.25;
cv_K    = 0.20;
cv_beta = 0.25;

cv_virus  = 0.10;
clipVirus = [0.8 1.25];

Vthr = 1;
useEarlyStop = true;

thFields   = {'alpha_1','alpha_2','alpha_R','rho_I2','rho_I4','rho_R'};
prodFields = {'alpha_F','alpha_I2','alpha_I4','alpha_I10','alpha_I10star','alpha_I12','alpha_G'};
KFields    = {'K_F','K_I2','K_I4','K_I10','K_I12','K_G'};
betaFields = {'beta_F','beta_G','beta_I4','beta_I12','beta_I10','beta_IG','beta_I10star','beta_IGstar','beta_D','beta_Dstar'};

virusFields = {'tau','delta_V','delta_I','n','r_C','r_A'};

immuneAll = [thFields(:); prodFields(:); KFields(:); betaFields(:)];
dup = intersect(immuneAll, virusFields);
if ~isempty(dup)
    error('Overlap detected between virusFields and immune-side field sets. Deduplication is required. Overlapping fields: %s', strjoin(dup, ', '));
end

if useEarlyStop
    opts = odeset('RelTol',1e-4,'AbsTol',1e-7,'Events',@(t,y) stop_when_V_cleared(t,y,Vthr));
else
    opts = odeset('RelTol',1e-4,'AbsTol',1e-7);
end

T1_peak = nan(N,1);
T2_peak = nan(N,1);
I_peak  = nan(N,1); 
V_peak  = nan(N,1);
t_clear = nan(N,1);
AUC_V   = nan(N,1);

for k = 1:N
    pk = params;

    pk = perturb_fields_lognormal(pk, thFields,   cv_th,   clipImmune);
    pk = perturb_fields_lognormal(pk, prodFields, cv_prod, clipImmune);
    pk = perturb_fields_lognormal(pk, KFields,    cv_K,    clipImmune);
    pk = perturb_fields_lognormal(pk, betaFields, cv_beta, clipImmune);

    pk = perturb_fields_lognormal(pk, virusFields, cv_virus, clipVirus);

    try
        if useEarlyStop
            [t_k, y_k, te, ~, ~] = ode15s(@(t,y) fullmodel(t,y,pk), tspan, y0, opts);
        else
            [t_k, y_k] = ode15s(@(t,y) fullmodel(t,y,pk), tspan, y0, opts);
            te = [];
        end
    catch
        continue;
    end

    T1_peak(k) = max(y_k(:,8));
    T2_peak(k) = max(y_k(:,11));
    I_peak(k)  = max(y_k(:,2));
    V_peak(k)  = max(y_k(:,3));

    if ~isempty(te)
        t_clear(k) = te(1);
    end

    AUC_V(k) = trapz(t_k, y_k(:,3));
end

mask_v = isfinite(T1_peak) & isfinite(T2_peak) & isfinite(V_peak);
T1v = T1_peak(mask_v);
T2v = T2_peak(mask_v);
Vv  = V_peak(mask_v);

if useEarlyStop
    mask_auc = isfinite(AUC_V) & isfinite(T1_peak) & isfinite(T2_peak) & isfinite(t_clear);
else
    mask_auc = isfinite(AUC_V) & isfinite(T1_peak) & isfinite(T2_peak);
end
T1a = T1_peak(mask_auc);
T2a = T2_peak(mask_auc);
Ava = AUC_V(mask_auc);

figure('Color','w');
if exist('tiledlayout','file') == 2
    tiledlayout(2,2,'TileSpacing','compact','Padding','compact');

    nexttile;
    scatter(T1v, Vv, 45, 'filled'); grid on;
    xlabel('T1 peak'); ylabel('V peak'); title('T1 peak vs V peak');
    add_fit_and_stats(T1v, Vv);

    nexttile;
    scatter(T2v, Vv, 45, 'filled'); grid on;
    xlabel('T2 peak'); ylabel('V peak'); title('T2 peak vs V peak');
    add_fit_and_stats(T2v, Vv);

    nexttile;
    scatter(T1a, Ava, 45, 'filled'); grid on;
    xlabel('T1 peak'); ylabel('AUC_V');
    if useEarlyStop
        title('T1 peak vs AUC_V (integrate to t_{clear})');
    else
        title('T1 peak vs AUC_V (integrate to t_{end})');
    end
    add_fit_and_stats(T1a, Ava);

    nexttile;
    scatter(T2a, Ava, 45, 'filled'); grid on;
    xlabel('T2 peak'); ylabel('AUC_V');
    if useEarlyStop
        title('T2 peak vs AUC_V (integrate to t_{clear})');
    else
        title('T2 peak vs AUC_V (integrate to t_{end})');
    end
    add_fit_and_stats(T2a, Ava);
else
    subplot(2,2,1);
    scatter(T1v, Vv, 45, 'filled'); grid on;
    xlabel('T1 peak'); ylabel('V peak'); title('T1 peak vs V peak');
    add_fit_and_stats(T1v, Vv);

    subplot(2,2,2);
    scatter(T2v, Vv, 45, 'filled'); grid on;
    xlabel('T2 peak'); ylabel('V peak'); title('T2 peak vs V peak');
    add_fit_and_stats(T2v, Vv);

    subplot(2,2,3);
    scatter(T1a, Ava, 45, 'filled'); grid on;
    xlabel('T1 peak'); ylabel('AUC_V');
    if useEarlyStop
        title('T1 peak vs AUC_V (integrate to t_{clear})');
    else
        title('T1 peak vs AUC_V (integrate to t_{end})');
    end
    add_fit_and_stats(T1a, Ava);

    subplot(2,2,4);
    scatter(T2a, Ava, 45, 'filled'); grid on;
    xlabel('T2 peak'); ylabel('AUC_V');
    if useEarlyStop
        title('T2 peak vs AUC_V (integrate to t_{clear})');
    else
        title('T2 peak vs AUC_V (integrate to t_{end})');
    end
    add_fit_and_stats(T2a, Ava);
end

figure('Color','w');
if exist('tiledlayout','file') == 2
    tiledlayout(1,2,'TileSpacing','compact','Padding','compact');

    mask_clear_T1 = isfinite(T1_peak) & isfinite(t_clear);
    T1c = T1_peak(mask_clear_T1);
    Tc1 = t_clear(mask_clear_T1);

    nexttile;
    scatter(T1c, Tc1, 45, 'filled'); grid on;
    xlabel('T1 peak'); ylabel('t_{clear}');
    title(sprintf('T1 peak vs t_{clear} (V_{thr}=%.3g)', Vthr));
    add_fit_and_stats(T1c, Tc1);

    mask_clear_T2 = isfinite(T2_peak) & isfinite(t_clear);
    T2c = T2_peak(mask_clear_T2);
    Tc2 = t_clear(mask_clear_T2);

    nexttile;
    scatter(T2c, Tc2, 45, 'filled'); grid on;
    xlabel('T2 peak'); ylabel('t_{clear}');
    title(sprintf('T2 peak vs t_{clear} (V_{thr}=%.3g)', Vthr));
    add_fit_and_stats(T2c, Tc2);
else
    mask_clear_T1 = isfinite(T1_peak) & isfinite(t_clear);
    T1c = T1_peak(mask_clear_T1);
    Tc1 = t_clear(mask_clear_T1);

    subplot(1,2,1);
    scatter(T1c, Tc1, 45, 'filled'); grid on;
    xlabel('T1 peak'); ylabel('t_{clear}');
    title(sprintf('T1 peak vs t_{clear} (V_{thr}=%.3g)', Vthr));
    add_fit_and_stats(T1c, Tc1);

    mask_clear_T2 = isfinite(T2_peak) & isfinite(t_clear);
    T2c = T2_peak(mask_clear_T2);
    Tc2 = t_clear(mask_clear_T2);

    subplot(1,2,2);
    scatter(T2c, Tc2, 45, 'filled'); grid on;
    xlabel('T2 peak'); ylabel('t_{clear}');
    title(sprintf('T2 peak vs t_{clear} (V_{thr}=%.3g)', Vthr));
    add_fit_and_stats(T2c, Tc2);
end

function [value, isterminal, direction] = stop_when_V_cleared(~, y, Vthr)
    V = y(3);
    value = V - Vthr;
    isterminal = 1;
    direction  = -1;
end

function p = perturb_fields_lognormal(p, fields, cv, clipFactor)
    if isempty(fields); return; end
    sigma = sqrt(log(1 + cv^2));

    for ii = 1:numel(fields)
        fn = fields{ii};
        if ~isfield(p, fn)
            error('Field does not exist in params: %s', fn);
        end

        baseVal = p.(fn);

        if baseVal == 0
            continue;
        end
        if ~(baseVal > 0)
            error('Field %s is not positive, so multiplicative perturbation cannot be applied. Current value = %g', fn, baseVal);
        end

        factor = exp(sigma * randn() - 0.5 * sigma^2);
        factor = min(max(factor, clipFactor(1)), clipFactor(2));
        p.(fn) = baseVal * factor;
    end
end

function add_fit_and_stats(x, y)
    x = x(:); y = y(:);
    m = isfinite(x) & isfinite(y);
    x = x(m); y = y(m);

    if numel(x) < 2
        text(0.02,0.98,'N<2', ...
            'Units','normalized','HorizontalAlignment','left','VerticalAlignment','top', ...
            'BackgroundColor','w','EdgeColor','none','Margin',2);
        return;
    end

    [R,P] = corrcoef(x,y);
    r = R(1,2);
    p = P(1,2);

    hold on;
    pf = polyfit(x,y,1);
    xx = linspace(min(x), max(x), 200);
    yy = polyval(pf, xx);
    plot(xx, yy, 'LineWidth', 1.5);
    hold off;

    text(0.02,0.98, sprintf('r=%.4f, p=%.3g, N=%d', r, p, numel(x)), ...
        'Units','normalized','HorizontalAlignment','left','VerticalAlignment','top', ...
        'BackgroundColor','w','EdgeColor','none','Margin',2);
end