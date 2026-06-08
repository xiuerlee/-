% ========================
% 定义参数
% ========================

params = struct( ...
    'lambda_H', 500, 'tau', 0.00001, 'delta_H', 0.001, ...
    'r_C', 1.19*10^-3, 'delta_I', 1.2, 'n', 1.58, 'r_A', 0.004, 'delta_V', 1, ...
    'lambda_D',0.18 ,'alpha_D', 0.8, 'delta_D',0.001, 'delta_Dstar',10, ...
    'delta_DM', 0.5,'beta_D0',0.8,'beta_D1', 0.05,'beta_D2',0.05, ...
    'lambda_0', 4, 'alpha_1', 0.2, 'alpha_2', 0.1, 'alpha_R', 0.1, 'delta_0', 0.24, ...
   'beta_10',0.1, 'beta_11', 0.2, 'beta_12', 0.1, 'beta_13', 0.1, 'beta_14',0.1, 'delta_1', 0.24, ...
   'beta_20', 0.1, 'beta_21',0.2,'beta_22',0.1,'beta_23',0.1,'beta_24',0.1, 'delta_2', 0.12,...
    'beta_R',0.2,'delta_R', 0.2, ...
'lambda_C', 2, 's_1', 0.03, 'alpha_C',0.2, 'delta_C', 0.013, 'delta_CA', 0.1, ...
'lambda_B',2, 's_2', 3*10^-4, 's_3',0.2,'alpha_Bstar',0.1, 'alpha_B',0.1, 'delta_B', 0.25, 'delta_Bstar',10, 'delta_BA', 0.02,...
   'pi_A', 0.06, 'delta_A', 0.04,...
     'alpha_F',0.175,'alpha_Fstar',0.035, 'delta_F',18,  'K_F',3.4, ...
 'alpha_I4',0.18, 'alpha_I4star',0.09, 'delta_I4', 15, 'K_4', 1.8,  ...
    'alpha_I2',0.7678,  'alpha_I2star',0.3839, 'alpha_IC',0, 'delta_I2', 76.78,  'K_2', 2.5,...
'alpha_I12star',0.44,'delta_I12',10, 'K_12',2.2, ...
     'alpha_I10star',0.068,'alpha_I10',0.034,'delta_I10',10 , 'K_10',1.71, ...
    'alpha_G',0.665, 'alpha_Gstar',0.333, 'delta_G',49.91, 'K_G',2, 'betaG1',1, 'betaG2',1,'beta4',1,'beta12',1, 'beta4R',1,'beta12R',1 ...
);

% ========================
% 初始条件
% ========================
y0 = [500000, 0, 10, 1000, 0, 0, 1000, 0, 0, 1000, 0, 0, 1000, 0, 0,0,0,0,0,0,0,0];

% 时间范围
tspan = [0 30];

% ========================
% 求解微分方程
% ========================
[t, y] = ode15s(@(t, y) model22(t, y, params), tspan, y0);



% ========================
% 提取变量
% ========================
H = y(:, 1);
I = y(:, 2);
V = y(:, 3);
D = y(:, 4);
Dstar = y(:, 5);
DM =y(:, 6);
T0 = y(:, 7);
R = y(:, 8);
T1 = y(:, 9);
C = y(:, 10);
CA = y(:, 11);
T2 = y(:, 12);
B = y(:, 13);
BA = y(:, 14);
A = y(:, 15);
Bstar =y(:, 16);
F =y(:, 17);
G =y(:, 18);
I2 =y(:, 19);
I4 =y(:, 20);
I10 =y(:, 21);
I12 =y(:, 22);

% ========================
% 绘制每个变量的单独图
% ========================
% ========================
% 绘制每个变量的单独图
% ========================
variables = {'H', 'I', 'V', 'D', 'Dstar','DM', 'T0', 'R', 'T1', 'C', 'CA', 'T2', 'B', 'BA', 'A','Bstar','F','G','I2','I4','I10','I12'};
data = {H, I, V, D, Dstar, DM, T0, R, T1, C, CA, T2, B, BA, A,Bstar,F,G,I2,I4,I10,I12};


figure;

% 绘制 T1
plot(t, T1, 'b-', 'LineWidth', 2); 
hold on;

% 绘制 T2
plot(t, T2, 'r--', 'LineWidth', 2);

xlabel('Time');
ylabel('Population/Concentration');
title('Dynamics of T1 and T2');
legend('T1', 'T2');
grid on;

% 标出 T1 的峰值
[peak_T1, idx_T1] = max(T1);
time_T1 = t(idx_T1);
plot(time_T1, peak_T1, 'bo', 'MarkerFaceColor', 'b');
text(time_T1, peak_T1, ['\leftarrow T1 peak: (', num2str(time_T1, '%.2f'), ', ', num2str(peak_T1, '%.2f'), ')'], ...
    'VerticalAlignment', 'bottom', 'HorizontalAlignment', 'right', 'FontSize', 10); 

% 标出 T2 的峰值
[peak_T2, idx_T2] = max(T2);
time_T2 = t(idx_T2);
plot(time_T2, peak_T2, 'ro', 'MarkerFaceColor', 'r');
text(time_T2, peak_T2, ['\leftarrow T2 peak: (', num2str(time_T2, '%.2f'), ', ', num2str(peak_T2, '%.2f'), ')'], ...
    'VerticalAlignment', 'top', 'HorizontalAlignment', 'right', 'FontSize', 10); 

hold off;
for i = 1:length(variables)
    figure;
    
    % 绘制变量曲线
    plot(t, data{i}, 'LineWidth', 2);
    xlabel('Time');
    ylabel('Population/Concentration');
    title(['Dynamics of ', variables{i}]);
    grid on;
    hold on;
    
    % 寻找峰值及其位置
    [peak_value, peak_index] = max(data{i});
    peak_time = t(peak_index);
    
    % 在峰值位置标红色圆点
    plot(peak_time, peak_value, 'ro', 'MarkerFaceColor', 'r'); 
    
    % 在图上显示峰值的横纵坐标
    text(peak_time, peak_value, ['\leftarrow (', num2str(peak_time, '%.2f'), ', ', num2str(peak_value, '%.2f'), ')'], ...
        'VerticalAlignment', 'bottom', 'HorizontalAlignment', 'right', 'FontSize', 10); 
    
    hold off;
end

