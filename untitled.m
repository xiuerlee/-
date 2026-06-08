
for k = 1:numel(variables)
    name = variables{k};
    yk   = data{k};

    figure;
    plot(t, yk, 'b-', 'LineWidth', 2);
    grid on;

    xlabel('Time');
    ylabel(name);
    title(['Dynamics of ', name], 'Interpreter', 'none');

    % 峰值(最大值)及其时间
    [peak_val, idx] = max(yk);
    peak_time = t(idx);

    hold on;
    plot(peak_time, peak_val, 'ro', 'MarkerFaceColor', 'r', 'MarkerSize', 6);

    % 计算一个稳健的文本偏移，避免贴边或遮挡
    xl = xlim; yl = ylim;
    dx = 0.02 * (xl(2) - xl(1));
    dy = 0.02 * max(1, (yl(2) - yl(1)));  % 防止 yl(2)-yl(1)=0 导致 dy=0

    xt = peak_time + dx;
    if xt > xl(2)
        xt = peak_time - dx;
    end

    yt = peak_val + dy;
    if yt > yl(2)
        yt = peak_val - dy;
    end

    txt = sprintf('\\leftarrow peak: (t=%.4g, y=%.4g)', peak_time, peak_val);
    text(xt, yt, txt, ...
        'FontSize', 10, ...
        'Interpreter', 'tex', ...
        'VerticalAlignment', 'middle');

    hold off;
end