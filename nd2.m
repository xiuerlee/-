clear; clc;

% =============== 1. 参数 ===============
params = struct( ...
    'lambda_H', 500, 'tau', 0.00002, 'delta_H', 0.001, ...
    'r_C', 4e-3, 'delta_I', 1.2, 'n', 1.58, 'r_A', 0.004, 'delta_V', 1, ...
    'lambda_D', 0.18, 'alpha_D', 0.1, 'delta_D', 0.001, ...
    'delta_DM', 0.5, 'beta_D1', 0.15, 'beta_D2', 0.15, ...
    'lambda_0', 4, 'alpha_1', 0.01, 'alpha_2', 0.01, 'alpha_R', 0.01, 'delta_0', 0.24, ...
    'beta_11', 0.4, 'beta_13', 0.12, 'beta_14', 0.12, 'delta_1', 0.24, ...
    'beta_20', 0.1, 'beta_21', 0.4, 'beta_23', 0.12, 'beta_24', 0.12, 'delta_2', 0.24, ...
    'beta_R', 0.4, 'delta_R', 0.24, ...
    'lambda_C', 1, 's_1', 2e-4, 'alpha_C', 0.1, 'delta_C', 0.013, 'delta_CA', 0.18, ...
    'lambda_B', 2, 's_2', 3e-4, 's_3', 0.2, 'alpha_Bstar', 0.1, 'alpha_B', 0.1, ...
    'delta_B', 0.25, 'delta_Bstar', 10, 'delta_BA', 0.02, ...
    'pi_A', 0.06, 'delta_A', 0.04, ...
    'alpha_F', 0.178, 'alpha_Fstar', 0.036, 'delta_F', 33.27, 'K_F', 0.4, ...
    'alpha_I4', 0.289, 'alpha_I4star', 0.058, 'delta_I4', 15, 'K_4', 1, ...
    'alpha_I2', 0.827, 'alpha_I2star', 0.083, 'alpha_IC', 0.083, 'delta_I2', 77.37, 'K_2', 0.6, ...
    'alpha_I12star', 0.04, 'delta_I12', 4.159, 'K_12', 0.5, ...
    'alpha_I10star', 0.1254, 'alpha_I10', 0.01254, 'delta_I10', 6.16, 'K_10', 1.2, ...
    'alpha_G', 0.375, 'alpha_Gstar', 0.075, 'delta_G', 9.98, 'K_G', 2.5, ...
    'DM', 150, ...
    'J_cyt', 0 ...    
);

disp('Current parameters:'); disp(struct2table(params));

y0    = [4/0.24; 0; 0; 0; 0; 0; 0; 0; 1; 0];  % [T0,R,T1,T2,F,I2,I4,I10,I12,G]
tspan = [0 30];

T_ref  = params.lambda_0 / params.delta_0;
delta0 = params.delta_0;
DM     = params.DM;

p.s_lambda = params.lambda_0 / (delta0 * T_ref);
p.a1 = params.alpha_1 * DM / delta0;
p.a2 = params.alpha_2 * DM / delta0;
p.aR = params.alpha_R * DM / delta0;

p.b11 = params.beta_11 / delta0;
p.b13 = params.beta_13 / delta0;
p.b14 = params.beta_14 / delta0;
p.b20 = params.beta_20 / delta0;
p.b21 = params.beta_21 / delta0;
p.b23 = params.beta_23 / delta0;
p.b24 = params.beta_24 / delta0;
p.bR  = params.beta_R  / delta0;

p.d1  = params.delta_1 / delta0;
p.d2  = params.delta_2 / delta0;
p.dR  = params.delta_R / delta0;

p.c_I2  = params.alpha_I2     * T_ref / (params.K_2  * delta0);
p.c_I2s = params.alpha_I2star * T_ref / (params.K_2  * delta0);
p.d_I2  = params.delta_I2 / delta0;

p.c_F = params.alpha_F * T_ref / (params.K_F * delta0);
p.s_F = params.alpha_Fstar * DM / (params.K_F * delta0);
p.d_F = params.delta_F / delta0;

p.c_I4 = params.alpha_I4 * T_ref / (params.K_4 * delta0);
p.s_I4 = params.alpha_I4star * DM / (params.K_4 * delta0);
p.d_I4 = params.delta_I4 / delta0;

p.c_I10  = params.alpha_I10     * T_ref / (params.K_10 * delta0);
p.c_I10s = params.alpha_I10star * T_ref / (params.K_10 * delta0);
p.d_I10  = params.delta_I10 / delta0;

p.c_G = params.alpha_G * T_ref / (params.K_G * delta0);
p.s_G = params.alpha_Gstar * DM / (params.K_G * delta0);
p.d_G = params.delta_G / delta0;

p.s_I12 = params.alpha_I12star * DM / (params.K_12 * delta0);
p.d_I12 = params.delta_I12 / delta0;

p.j_I2  = params.J_cyt / (delta0 * params.K_2);
p.j_F   = params.J_cyt / (delta0 * params.K_F);
p.j_I4  = params.J_cyt / (delta0 * params.K_4);
p.j_I10 = params.J_cyt / (delta0 * params.K_10);
p.j_I12 = params.J_cyt / (delta0 * params.K_12);
p.j_G   = params.J_cyt / (delta0 * params.K_G);

z0 = [ ...
    y0(1)/T_ref;        % t0
    y0(2)/T_ref;        % r
    y0(3)/T_ref;        % t1
    y0(4)/T_ref;        % t2
    y0(6)/params.K_2;   % i2
    y0(5)/params.K_F;   % f
    y0(7)/params.K_4;   % i4
    y0(8)/params.K_10;  % i10
    y0(10)/params.K_G;  % g
    y0(9)/params.K_12   % i12
];

tauspan = delta0 * tspan;

% =============== 5. 求解 ===============
opts = odeset('RelTol',1e-7, 'AbsTol',1e-9);
[tau, z] = ode45(@(tau,z) model_Tcells_nd1(tau, z, p), tauspan, z0, opts);

% =============== 6. 还原有量纲 ===============
t  = tau / delta0;
T0 = z(:,1) * T_ref;
R  = z(:,2) * T_ref;
T1 = z(:,3) * T_ref;
T2 = z(:,4) * T_ref;
I2 = z(:,5) * params.K_2;
F  = z(:,6) * params.K_F;
I4 = z(:,7) * params.K_4;
I10= z(:,8) * params.K_10;
G  = z(:,9) * params.K_G;
I12= z(:,10)* params.K_12;

[pk1,i1] = max(T1); [pk2,i2] = max(T2);
fprintf('T1 peak = %.4g at t = %.4g day\n', pk1, t(i1));
fprintf('T2 peak = %.4g at t = %.4g day\n', pk2, t(i2));

figure; plot(t,[T0 R T1 T2],'LineWidth',1.4);
legend({'T_0','R','T_1','T_2'}); xlabel('Time (day)'); ylabel('Cells'); grid on;

figure; plot(t,[F I2 I4 I10 I12 G],'LineWidth',1.4);
legend({'F','I2','I4','I10','I12','G'}); xlabel('Time (day)'); ylabel('Cytokines'); grid on;



figure;
plot(tau, z(:,1:4), 'LineWidth', 1.4);
legend({'t_0','r','t_1','t_2'}, 'Location','best');
xlabel('\tau = \delta_0 t'); ylabel('cells / T_{ref}');
title('Nondimensional cells vs \tau'); grid on;

figure;
plot(tau, z(:,[6 5 7 8 10 9]), 'LineWidth', 1.4); % [f i2 i4 i10 i12 g]
legend({'f','i_2','i_4','i_{10}','i_{12}','g'}, 'Location','best');
xlabel('\tau = \delta_0 t'); ylabel('cytokines / K');
title('Nondimensional cytokines vs \tau'); grid on;

namesD = {'T_0','R','T_1','T_2','F','I2','I4','I10','I12','G'};
Yd = [T0, R, T1, T2, F, I2, I4, I10, I12, G];

fprintf('\n-- Dimensional peaks (t in day) --\n');
for k = 1:numel(namesD)
    [pk, idx] = max(Yd(:,k));
    fprintf('%-4s peak = %10.4g  at t = %8.4g day\n', namesD{k}, pk, t(idx));
end

namesND = {'t_0','r','t_1','t_2','f','i_2','i_4','i_{10}','i_{12}','g'};
Zord = [z(:,1), z(:,2), z(:,3), z(:,4), z(:,6), z(:,5), z(:,7), z(:,8), z(:,10), z(:,9)];


tot_nd = z(:,1) + z(:,3) + z(:,4) + z(:,2);  % t0 + t1 + t2 + r
figure; plot(tau, tot_nd, 'LineWidth', 1.6);
xlabel('\tau = \delta_0 t'); ylabel('t_0 + t_1 + t_2 + r');
title('Total CD4 T cells (nondimensional)'); grid on;


tot_dim = T0 + T1 + T2 + R;
figure; plot(t, tot_dim, 'LineWidth', 1.6);
xlabel('Time (day)'); ylabel('T_0 + T_1 + T_2 + R');
title('Total CD4 T cells (dimensional)'); grid on;