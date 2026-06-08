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
T0_0 = 1000;
R_0  = 0;
T1_0 = 0;
T2_0 = 0;

y0 = [T0_0, R_0, T1_0, T2_0];

tspan = [0 100];
[t, y] = ode45(@(t, y) simplifiedmodel(t, y, params), tspan, y0);

T0 = y(:, 1);
R  = y(:, 2);
T1 = y(:, 3);
T2 = y(:, 4);

N = numel(t);
w = max(11, 2*floor(0.01*N)+1);
proc = @(x) smoothdata(smoothdata(x, 'movmedian', w), 'movmean', w);

T1_p = proc(T1);
T2_p = proc(T2);
R_p  = proc(R);

c1 = [0.0000 0.4470 0.7410];   
c2 = [0.8500 0.3250 0.0980];   
c3 = [0.9290 0.6940 0.1250];  

figure('Color','w', 'Units','pixels', 'Position',[100 100 560 420]);
ax = gca;
usedExtents = zeros(0,4);

h1 = plot(t, T1_p, '-', 'LineWidth', 2, 'Color', c1); hold on;
h2 = plot(t, T2_p, '-', 'LineWidth', 2, 'Color', c2);
h3 = plot(t, R_p,  '-', 'LineWidth', 2, 'Color', c3);

[peak_T1, idx_T1] = max(T1_p); time_T1 = t(idx_T1);
[peak_T2, idx_T2] = max(T2_p); time_T2 = t(idx_T2);
[peak_R,  idx_R ] = max(R_p ); time_R  = t(idx_R );

plot(time_T1, peak_T1, 'o', 'MarkerFaceColor', h1.Color, 'MarkerEdgeColor', h1.Color);
plot(time_T2, peak_T2, 'o', 'MarkerFaceColor', h2.Color, 'MarkerEdgeColor', h2.Color);
plot(time_R,  peak_R,  'o', 'MarkerFaceColor', h3.Color, 'MarkerEdgeColor', h3.Color);

peaks = [time_T1, peak_T1; time_T2, peak_T2; time_R, peak_R];
labs  = {sprintf('(%.6g, %.6g)', time_T1, peak_T1), ...
         sprintf('(%.6g, %.6g)', time_T2, peak_T2), ...
         sprintf('(%.6g, %.6g)', time_R,  peak_R )};

[~, ord] = sort(peaks(:,2), 'descend');
for ii = 1:3
    j = ord(ii);
    usedExtents = place_label_inside_axes(ax, peaks(j,1), peaks(j,2), labs{j}, usedExtents, 9);
end

xlabel('Time');
ylabel('Population/Concentration');
title('T1, T2, R');
legend('T1', 'T2', 'R');   
grid on;
hold off;


fprintf('\n===== Cell peaks (max over tspan) =====\n');
fprintf('%-6s  %-12s  %-12s\n', 'Var', 't_peak', 'y_peak');
fprintf('%s\n', repmat('-', 1, 34));
fprintf('%-6s  %-12.6g  %-12.6g\n', 'T1', tp1, pk1);
fprintf('%-6s  %-12.6g  %-12.6g\n', 'T2', tp2, pk2);
fprintf('%-6s  %-12.6g  %-12.6g\n', 'R',  tp3, pk3);
fprintf('%s\n\n', repmat('=', 1, 34));

function [x, y] = clamp_inside(x, y, xL, yL, dx, dy)
    x = max(x, xL(1) + 1.2*dx);
    x = min(x, xL(2) - 1.2*dx);
    y = max(y, yL(1) + 1.2*dy);
    y = min(y, yL(2) - 1.2*dy);
end
function usedExtents = place_label_inside_axes(ax, x0, y0, label, usedExtents, fontSize)
    if nargin < 6 || isempty(fontSize)
        fontSize = 9;
    end

    drawnow;

    xl = xlim(ax);
    yl = ylim(ax);
    rx = xl(2) - xl(1);
    ry = yl(2) - yl(1);

    mx = 0.03 * rx;
    my = 0.03 * ry;

    dx = 0.03 * rx;
    dy = 0.06 * (ry + eps);

    dirs = [ ...
         1  1;
        -1  1;
         1 -1;
        -1 -1;
         1  0;
        -1  0;
         0  1;
         0 -1
    ];
    scales = [1 1.25 1.6 2 2.5 3 3.8 4.8];

    yNudges = [0 0.02 0.04 0.06 0.08 0.10] .* (ry + eps);

    for s = 1:numel(scales)
        for d = 1:size(dirs,1)
            sx = dirs(d,1);
            sy = dirs(d,2);

            [ha, va] = ha_va_from_dir(sx, sy);

            xt0 = x0 + sx * dx * scales(s);
            yt0 = y0 + sy * dy * scales(s);

            for nn = 1:numel(yNudges)
                xt = xt0;
                yt = yt0 + (sy>=0)*yNudges(nn) - (sy<0)*yNudges(nn);

                ht = text(ax, xt, yt, label, ...
                    'Units','data', ...
                    'FontSize', fontSize, ...
                    'Interpreter', 'none', ...
                    'HorizontalAlignment', ha, ...
                    'VerticalAlignment', va, ...
                    'Clipping', 'on');

                drawnow;
                ext = get(ht, 'Extent'); % [x y w h] in data units

                if extent_inside(ext, xl, yl, mx, my) && ~extent_overlap_any(ext, usedExtents)
                    usedExtents = [usedExtents; ext];
                    return;
                else
                    delete(ht);
                end
            end
        end
    end

    ht0 = text(ax, x0, y0, label, ...
        'Units','data', 'FontSize', fontSize, 'Interpreter','none', ...
        'HorizontalAlignment','left', 'VerticalAlignment','bottom', ...
        'Clipping','on');
    drawnow;
    ext0 = get(ht0,'Extent');
    w = ext0(3); h = ext0(4);
    delete(ht0);

    xMin = xl(1) + mx;
    xMax = xl(2) - mx - w;
    yMin = yl(1) + my;
    yMax = yl(2) - my - h;

    xt = min(max(x0, xMin), xMax);
    yt = min(max(y0, yMin), yMax);

    step = 0.04 * (ry + eps);
    maxTry = 25;
    for it = 1:maxTry
        ht = text(ax, xt, yt, label, ...
            'Units','data', ...
            'FontSize', fontSize, ...
            'Interpreter', 'none', ...
            'HorizontalAlignment','left', ...
            'VerticalAlignment','bottom', ...
            'Clipping','on');
        drawnow;
        ext = get(ht,'Extent');

        if extent_inside(ext, xl, yl, mx, my) && ~extent_overlap_any(ext, usedExtents)
            usedExtents = [usedExtents; ext];
            return;
        else
            delete(ht);
            yt = yt - step;
            if yt < yMin
                yt = yMin;
            end
        end
    end

    ht = text(ax, xt, yt, label, ...
        'Units','data', ...
        'FontSize', fontSize, ...
        'Interpreter', 'none', ...
        'HorizontalAlignment','left', ...
        'VerticalAlignment','bottom', ...
        'Clipping','on');
    drawnow;
    usedExtents = [usedExtents; get(ht,'Extent')];
end

function [ha, va] = ha_va_from_dir(sx, sy)
    if sx > 0
        ha = 'left';
    elseif sx < 0
        ha = 'right';
    else
        ha = 'center';
    end

    if sy > 0
        va = 'bottom';
    elseif sy < 0
        va = 'top';
    else
        va = 'middle';
    end
end

function ok = extent_inside(ext, xl, yl, mx, my)
    x1 = ext(1); y1 = ext(2); w = ext(3); h = ext(4);
    ok = (x1 >= xl(1)+mx) && (x1+w <= xl(2)-mx) && (y1 >= yl(1)+my) && (y1+h <= yl(2)-my);
end

function tf = extent_overlap_any(ext, usedExtents)
    tf = false;
    if isempty(usedExtents)
        return;
    end
    for i = 1:size(usedExtents,1)
        if rect_overlap(ext, usedExtents(i,:))
            tf = true;
            return;
        end
    end
end

function tf = rect_overlap(r1, r2)
    % r = [x y w h]
    x1 = r1(1); y1 = r1(2); w1 = r1(3); h1 = r1(4);
    x2 = r2(1); y2 = r2(2); w2 = r2(3); h2 = r2(4);

    tf = (x1 < x2+w2) && (x1+w1 > x2) && (y1 < y2+h2) && (y1+h1 > y2);
end
