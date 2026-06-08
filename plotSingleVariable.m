% ========================
% 绘制单个变量并标记峰值
% ========================
function plotSingleVariable(t, y, varNames, varToPlot)
    % 查找所选变量的索引
    idx = find(strcmp(varNames, varToPlot));

    % 确保所选变量在数据中存在
    if isempty(idx)
        error('所选变量 "%s" 不在数据中!', varToPlot);
    end

    % 获取对应变量的数据
    selectedVar = y(:, idx);

    % 绘图
    figure;
    plot(t, selectedVar, 'b-', 'LineWidth', 2);
    hold on;

    % 查找峰值并标记
    [peakValue, peakIndex] = max(selectedVar);
    peakTime = t(peakIndex);
    plot(peakTime, peakValue, 'bo', 'MarkerFaceColor', 'b');
    text(peakTime, peakValue, sprintf('Peak: (%.2f, %.2f)', peakTime, peakValue), ...
         'VerticalAlignment', 'bottom', 'HorizontalAlignment', 'right', 'FontSize', 10);

    % 标题和标签
    xlabel('Time');
    ylabel('Value');
    title(['Dynamics of ', varToPlot]);
    legend(varToPlot);
    grid on;

    hold off;
end
