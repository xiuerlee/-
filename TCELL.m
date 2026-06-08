scale=0.

1;
params = struct( ...
    'lambda_H', 500, 'tau', 0.00002, 'delta_H', 0.001, ...
    'r_C', 4*10^-3, 'delta_I', 1.2, 'n', 1.58, 'r_A', 0.004, 'delta_V', 1, ...
    'lambda_D',0.18 ,'alpha_D', 0.1, 'delta_D',0.001,  ...
    'delta_DM', 0.5,'beta_D1', 0.15,'beta_D2',0.15, ...
    'lambda_0', 4, 'alphaA',0.2,'betaA',0.2,'deltaA',0.24,'alpha_1', 0.6, 'alpha_2', 0.6, 'alpha_R', 0.6, 'delta_0', 0.24, ...
   'beta_11', 0.2,  'beta_13', 0.15, 'beta_14',0.15, 'delta_1', 0.24, ...
   'beta_20', 0.1, 'beta_21', 0.2,  'beta_23', 0.15, 'beta_24',0.15, 'delta_2', 0.12,...
    'beta_R',0.2,'delta_R', 0.25, ...
'lambda_C', 1, 's_1', 0.0002, 'alpha_C',0.1, 'delta_C', 0.013, 'delta_CA', 1.8*scale, ...
'lambda_B',2, 's_2', 3*10^-4, 's_3',0.2,'alpha_Bstar',0.1, 'alpha_B',0.1, 'delta_B', 0.25, 'delta_Bstar',10, 'delta_BA', 0.02,...
   'pi_A', 0.06, 'delta_A', 0.04,...
     'alpha_F',0.178,'alpha_Fstar',0.036, 'delta_F',33.27,  'K_F',1*scale, ...
 'alpha_I4',0.289, 'alpha_I4star',0.058, 'delta_I4', 15, 'K_4',0.18,  ...
    'alpha_I2',0.827,  'alpha_I2star',0.083, 'alpha_IC',0.083, 'delta_I2', 77.37,  'K_2', 2*scale,...
'alpha_I12star',0.139,'delta_I12',4.159, 'K_12',1*scale, ...
     'alpha_I10star',0.1254,'alpha_I10',0.01254,'delta_I10',6.16 , 'K_10',1.71*scale, ...
    'alpha_G',0.375, 'alpha_Gstar',0.075, 'delta_G',9.98, 'K_G',3.46*scale,'beta_F',3, ...
    'DM', 150 );  


disp('Current parameters:');
disp(struct2table(params));


y0    = [1e3 ; 0 ; 0 ; 0; 0];  
tspan = [0 100];             

%------------  Integrate ODE system  -------------------------------
odefun = @(t,y) tcell_ode(t, y, params);
[t, y] = ode45(odefun, tspan, y0);

%------------  Determine peaks for every variable  -----------------
varNames  = {'T_0','TA','T_1','T_2','R'};
peakVals  = zeros(1,5);
peakTimes = zeros(1,5);

for i = 1:5
    [peakVals(i), idx] = max(y(:,i));
    peakTimes(i)       = t(idx);
    fprintf('%-3s peak = %12.4g  at  t = %8.4g\n', ...
            varNames{i}, peakVals(i), peakTimes(i));
end

%------------  Plot trajectories with peak markers  ----------------
figure; hold on;
plot(t, y, 'LineWidth', 1.5);
for i = 1:5
    plot(peakTimes(i), peakVals(i), 'o', 'MarkerSize', 6, 'LineWidth', 1.5);
end
xlabel('Time'); ylabel('Cell counts');
legend({'T_0','TA','T_1','T_2','R','peaks'}, 'Location','best');
title(sprintf('T-cell dynamics (DM = %.2f)', params.DM));
grid on; hold off;
%% ----- peak detection ------------------------------------------------
[peakT1, idxT1] = max(y(:,3));          % T1 peak value & row index
tPeakT1         = t(idxT1);             % T1 peak time

[peakT2, idxT2] = max(y(:,4));          % T2 peak value & row index
tPeakT2         = t(idxT2);             % T2 peak time

fprintf('T1 peak = %.4g at t = %.4g\n', peakT1, tPeakT1);
fprintf('T2 peak = %.4g at t = %.4g\n', peakT2, tPeakT2);

%% ----- plot both curves and mark the peaks ---------------------------
figure;
plot(t, y(:,3), 'b-', t, y(:,4), 'r-', 'LineWidth', 1.6);        % T1 curve


legend({'T_1','T_2','T_1 peak','T_2 peak'}, 'Location','best');
xlabel('Time');
ylabel('Cell counts');
title('T_1 and T_2 dynamics with peak markers');
grid on; hold off;

