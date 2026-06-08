% ========================
% 定义参数
% ========================
params = struct( ...
    'lambda_H', 500, 'tau', 0.00001, 'delta_H', 0.001, ...
    'r_C', 1.19*10^-3, 'delta_I', 1.2, 'n', 1.58, 'r_A', 0.004, 'delta_V', 1, ...
    'lambda_D',0.18 ,'alpha_D', 0.01, 'delta_D',0.001, ...
    'delta_DM', 0.5,'beta_D0',0.1,'beta_D1', 0.05,'beta_D2',0.05, ...
    'lambda_0', 4, 'alpha_1', 0.01, 'alpha_2', 0.01, 'alpha_R', 0.01, 'delta_0', 0.24, ...
   'beta_10',0.05, 'beta_11', 0.1, 'beta_12', 0.05, 'beta_13', 0.05, 'beta_14',0.05, 'delta_1', 0.24, ...
   'beta_20', 0.05, 'beta_21',0.1,'beta_22',0.05,'beta_23',0.05,'beta_24',0.05, 'delta_2', 0.24,...
    'beta_R',0.1,'delta_R', 0.2, ...
'lambda_C', 2, 's_1', 0.03, 'alpha_C',0.2, 'delta_C', 0.013, 'delta_CA', 0.03, ...
'lambda_B',2, 's_2', 3*10^-4, 's_3',0.2,'alpha_Bstar',0.1, 'alpha_B',0.1, 'delta_B', 0.25, 'delta_Bstar',10, 'delta_BA', 0.02,...
   'pi_A', 0.06, 'delta_A', 0.04,...
    'alpha_F',8.1*10^-8,'delta_F',18,  'K_F',1*10^-6, ...
 'alpha_I4',8.34*10^-8, 'alpha_I4star',8.72*10^-9, 'delta_I4', 15, 'K_4', 1*10^-6,  ...
    'alpha_I2',3.71*10^-5,  'alpha_I2star',3.71*10^-8, 'delta_I2', 76.78,  'K_2', 1*10^-4,...
'alpha_I12',7.3*10^-6,'alpha_I12star',7.73*10^-7,'delta_I12',10, 'K_12',1*10^-4, ...
     'alpha_I10star',5.6*10^-8,'alpha_I10',6.07*10^-8,'delta_I10',10 , 'K_10',1*10^-6, ...
    'alpha_G',8.64*10^-8, 'alpha_Gstar',1.8*10^-8, 'delta_G',49.91, 'K_G',5*10^-7 ...
);


% ========================
% 初始条件
% ========================
y0 = [500000, 0, 10, 1000, 0, 1000, 0, 0, 1000, 0, 0, 1000, 0, 0, 0, 0, 0, 0, 0, 0, 0];

% 时间范围
tspan = [0 30];

% ========================
% 求解微分方程
% ========================
[t, y] = ode45(@(t, y) model8(t, y, params), tspan, y0);



% ========================
% 提取变量
% ========================
H = y(:, 1);
I = y(:, 2);
V = y(:, 3);
D = y(:, 4);
DM =y(:, 5);
T0 = y(:, 6);
R = y(:, 7);
T1 = y(:, 8);
C = y(:, 9);
CA = y(:, 10);
T2 = y(:, 11);
B = y(:, 12);
Bstar = y(:,13);
BA = y(:, 14);
A = y(:, 15);
I2 = y(:, 16);
I4 = y(:, 17);
I10 = y(:,18);
F =y(:,19);
G = y(:,20);
I12 = y(:,21);

% ========================
% 绘制每个变量的单独图
% ========================
% ========================
% 绘制每个变量的单独图
% ========================
variables = {'H', 'I', 'V', 'D', 'DM', 'T0', 'R', 'T1', 'C', 'CA', 'T2', 'B', 'Bstar', 'BA', 'A', 'I2', 'I4', 'I10', 'F', 'G','I12'};
data = {H, I, V, D, DM, T0, R, T1, C, CA, T2, B, Bstar, BA, A, I2, I4, I10, F, G, I12};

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

figure;

% 绘制 I
plot(t, I, 'b-', 'LineWidth', 2); 
hold on;

% 绘制 V
plot(t, V, 'r--', 'LineWidth', 2);

xlabel('Time');
ylabel('Population/Concentration');
title('Dynamics of I and V');
legend('I', 'V');
grid on;

% 标出 I 的峰值
[peak_I, idx_I] = max(I);
time_I = t(idx_I);
plot(time_I, peak_I, 'bo', 'MarkerFaceColor', 'b');
text(time_I, peak_I, ['\leftarrow I peak: (', num2str(time_I, '%.2f'), ', ', num2str(peak_I, '%.2f'), ')'], ...
    'VerticalAlignment', 'bottom', 'HorizontalAlignment', 'right', 'FontSize', 10); 

% 标出 V 的峰值
[peak_V, idx_V] = max(V);
time_V = t(idx_V);
plot(time_V, peak_V, 'ro', 'MarkerFaceColor', 'r');
text(time_V, peak_V, ['\leftarrow V peak: (', num2str(time_V, '%.2f'), ', ', num2str(peak_V, '%.2f'), ')'], ...
    'VerticalAlignment', 'top', 'HorizontalAlignment', 'right', 'FontSize', 10); 

hold off;
figure;
% 绘制 T1
plot(t, F, 'b-', 'LineWidth', 2); 
hold on;

% 绘制 T2
plot(t, I4, 'r--', 'LineWidth', 2);

xlabel('Time');
ylabel('Population/Concentration');
title('Dynamics of F and I4');
legend('F', 'I4');
grid on;

% 标出 T1 的峰值
[peak_F, idx_F] = max(F);
time_F = t(idx_F);
plot(time_F, peak_F, 'bo', 'MarkerFaceColor', 'b');
text(time_F, peak_F, ['\leftarrow F peak: (', num2str(time_F, '%.2f'), ', ', num2str(peak_F, '%.2f'), ')'], ...
    'VerticalAlignment', 'bottom', 'HorizontalAlignment', 'right', 'FontSize', 10); 

% 标出 T2 的峰值
[peak_I4, idx_I4] = max(I4);
time_I4 = t(idx_I4);
plot(time_I4, peak_I4, 'ro', 'MarkerFaceColor', 'r');
text(time_I4, peak_I4, ['\leftarrow I4 peak: (', num2str(time_I4, '%.2f'), ', ', num2str(peak_I4, '%.2f'), ')'], ...
    'VerticalAlignment', 'top', 'HorizontalAlignment', 'right', 'FontSize', 10); 

hold off;

