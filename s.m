

params = struct( ...
    'lambda_0', 4, 'alpha_1', 0.3, 'alpha_2', 0.3, 'alpha_R', 0.3, 'delta_0', 0.24, ...
    'beta_11', 1.8,  'beta_13', 3, 'beta_14',3, 'delta_1', 0.24, ...
    'beta_20', 0.6, 'beta_21', 1.8,  'beta_23',3, 'beta_24',3, 'delta_2', 0.12, ...
    'beta_R',1.8,'delta_R', 0.25, ...
    'alpha_F',1.6,'alpha_Fstar',0.16, 'delta_F',2.16,  'K_F',10, 'K_Fd',10, ...
    'alpha_I4',0.3, 'alpha_I4star',0.03, 'delta_I4', 3, 'K_4',3, 'K_4d',3, ...
    'alpha_I2',0.5,  'alpha_I2star',0.05,'delta_I2', 2.376,  'K_2', 12, ...
    'alpha_I12star',0.6,'delta_I12',1.38, 'K_12',10,'K_12d',10, ...
    'alpha_I10star',0.3,'alpha_I10',0.03,'delta_I10',8.32 , 'K_10',3, ...
    'alpha_G',0.3, 'alpha_Gstar',0.03, 'delta_G',10, 'K_G',3,'K_Gd',3, ...
    'DM', 50, 'B_F',0,'B_I2',0,'B_I4',0,'B_I10',0,'B_G',0);   

T0_init    = 4/0.24;   
I12_base0  = 65.2;     
tspan      = [0 50];

baseline_param_names = {'B_F','B_I2','B_I4','B_I10','B_G'};
baseline_values      = [0, 0.1, 0.5, 1];  

all_results = [];

for pidx = 1:numel(baseline_param_names)
    pname = baseline_param_names{pidx};
    fprintf('\n>>> Scanning baseline parameter: %s\n', pname);

    for v = baseline_values
        p2 = params;
        p2.(pname) = v;   

        % 初值
        y0          = zeros(10,1);
        y0(1)       = T0_init;
        y0(2)       = 0;            % R
        y0(3)       = 0;            % T1
        y0(4)       = 0;            % T2
        y0(5)       = p2.B_F;       % F
        y0(6)       = p2.B_I2;      % I2
        y0(7)       = p2.B_I4;      % I4
        y0(8)       = p2.B_I10;     % I10
        y0(9)       = I12_base0;    % I12
        y0(10)      = p2.B_G;       % G

        % 求解
        [T1_peak, t_T1, T2_peak, t_T2, R_peak, t_R] = run_one_sim(tspan, y0, p2);

        % 存一行结果
        one_row = table({pname}, v, T1_peak, t_T1, T2_peak, t_T2, R_peak, t_R, ...
                        'VariableNames', {'baseline_param','baseline_value', ...
                                          'T1_peak','t_T1', ...
                                          'T2_peak','t_T2', ...
                                          'R_peak','t_R'});
        all_results = [all_results; one_row]; 
    end
end


for pidx = 1:numel(baseline_param_names)
    target_param = baseline_param_names{pidx};
    mask  = strcmp(all_results.baseline_param, target_param);
    subtab = all_results(mask, :);

    figure;
    subplot(3,1,1);
    plot(subtab.baseline_value, subtab.T1_peak, '-o','LineWidth',1.5);
    xlabel(target_param); ylabel('T_1 peak');
    grid on;

    subplot(3,1,2);
    plot(subtab.baseline_value, subtab.T2_peak, '-o','LineWidth',1.5);
    xlabel(target_param); ylabel('T_2 peak');
    grid on;

    subplot(3,1,3);
    plot(subtab.baseline_value, subtab.R_peak, '-o','LineWidth',1.5);
    xlabel(target_param); ylabel('R peak');
    grid on;

    sgtitle(sprintf('Sensitivity of peaks to %s baseline', target_param));
end


function [T1_peak, t_T1, T2_peak, t_T2, R_peak, t_R] = run_one_sim(tspan, y0, params)
    odefun = @(t,y) model_Tcells2(t, y, params);
    [t, y] = ode45(odefun, tspan, y0);

    [T1_peak, idx1] = max(y(:,3));  % T1
    t_T1 = t(idx1);

    [T2_peak, idx2] = max(y(:,4));  % T2
    t_T2 = t(idx2);

    [R_peak, idxR]  = max(y(:,2));  % R
    t_R  = t(idxR);
end
