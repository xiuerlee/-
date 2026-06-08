clear; clc;

close_existing_figures = false;  
save_figs              = false;   
save_eps               = false;
dpi_png                = 300;

outdir_base = 'figs_peak';       
use_timestamp_subdir = true;      

if close_existing_figures
    close all;
end

if save_figs
    if use_timestamp_subdir
        outdir = fullfile(outdir_base, datestr(now, 'yyyymmdd_HHMMSS'));
    else
        outdir = outdir_base;
    end
    if ~exist(outdir, 'dir')
        mkdir(outdir);
    end
else
    outdir = '';
end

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

y0 = [500000, 0, 10, 1000, 0, 1000, 0, 0, 1000, 0, 0, 1000, 0, 0, 0, 5.21, 5.24, 2.9, 0.63, 0.89, 2.64];
tspan = [0 50];

nvar = numel(y0);
opts = odeset( ...
    'RelTol', 1e-6, ...
    'AbsTol', 1e-8, ...
    'MaxStep', 0.1, ...
    'NonNegative', 1:nvar ...
);

t_eval = linspace(tspan(1), tspan(2), 2001);

[t, y] = ode45(@(t, y) fullmodel(t, y, params), t_eval, y0, opts);

H     = y(:, 1);
I     = y(:, 2);
V     = y(:, 3);
D     = y(:, 4);
DM    = y(:, 5);
T0    = y(:, 6);
R     = y(:, 7);
T1    = y(:, 8);
C     = y(:, 9);
CA    = y(:,10);
T2    = y(:,11);
B     = y(:,12);
BA    = y(:,13);
A     = y(:,14);
Bstar = y(:,15);
F     = y(:,16);
G     = y(:,17);
I2    = y(:,18);
I4    = y(:,19);
I10   = y(:,20);
I12   = y(:,21);

N = numel(t);
w = max(11, 2*floor(0.01*N)+1);
proc = @(x) smooth_preserve_edges(x, w);

H_p     = proc(H);
I_p     = proc(I);
V_p     = proc(V);
D_p     = proc(D);
DM_p    = proc(DM);
T0_p    = proc(T0);
R_p     = proc(R);
T1_p    = proc(T1);
C_p     = proc(C);
CA_p    = proc(CA);
T2_p    = proc(T2);
B_p     = proc(B);
BA_p    = proc(BA);
A_p     = proc(A);
Bstar_p = proc(Bstar);
F_p     = proc(F);
G_p     = proc(G);
I2_p    = proc(I2);
I4_p    = proc(I4);
I10_p   = proc(I10);
I12_p   = proc(I12);

plot_group_with_peaks( ...
    t, {H_p, I_p}, {'H', 'I'}, ...
    'H and I', 'Population/Concentration', ...
    'H_I', save_figs, outdir, dpi_png, save_eps);

plot_group_with_peaks( ...
    t, {D_p, DM_p}, {'D', 'DM'}, ...
    'D and DM', 'Population/Concentration', ...
    'D_DM', save_figs, outdir, dpi_png, save_eps);

plot_group_with_peaks( ...
    t, {T0_p, B_p, C_p}, {'T0', 'B', 'C'}, ...
    'T0, B and C', 'Population/Concentration', ...
    'T0_B_C', save_figs, outdir, dpi_png, save_eps);

plot_group_with_peaks( ...
    t, {T1_p, T2_p, R_p}, {'T1', 'T2', 'R'}, ...
    'T1, T2 and R', 'Population/Concentration', ...
    'T1_T2_R', save_figs, outdir, dpi_png, save_eps);

plot_group_with_peaks( ...
    t, {CA_p, Bstar_p, BA_p}, {'CA', 'B*', 'BA'}, ...
    'CA, B* and BA', 'Population/Concentration', ...
    'CA_Bstar_BA', save_figs, outdir, dpi_png, save_eps);

plot_group_with_peaks( ...
    t, {I2_p}, {'IL-2'}, ...
    'IL-2', 'Population/Concentration', ...
    'IL2', save_figs, outdir, dpi_png, save_eps);

plot_group_with_peaks( ...
    t, {G_p}, {'G'}, ...
    'G', 'Population/Concentration', ...
    'G', save_figs, outdir, dpi_png, save_eps);

plot_group_with_peaks( ...
    t, {I12_p, F_p}, {'IL-12', 'F'}, ...
    'IL-12 and F', 'Population/Concentration', ...
    'IL12_F', save_figs, outdir, dpi_png, save_eps);

plot_group_with_peaks( ...
    t, {I4_p}, {'IL-4'}, ...
    'IL-4', 'Population/Concentration', ...
    'IL4', save_figs, outdir, dpi_png, save_eps);

plot_group_with_peaks( ...
    t, {I10_p}, {'IL-10'}, ...
    'IL-10', 'Population/Concentration', ...
    'IL10', save_figs, outdir, dpi_png, save_eps);

plot_group_with_peaks( ...
    t, {V_p}, {'V'}, ...
    'V', 'Population/Concentration', ...
    'V', save_figs, outdir, dpi_png, save_eps);

plot_group_with_peaks( ...
    t, {A_p}, {'A'}, ...
    'A', 'Population/Concentration', ...
    'A', save_figs, outdir, dpi_png, save_eps);


function plot_group_with_peaks(t, ycell, leglabels, figtitle, ylab, fname, save_figs, outdir, dpi_png, save_eps)
    figure('Color','w', 'Name', fname);
    ax = gca;
    usedExtents = zeros(0,4);

    nline = numel(ycell);
    h = gobjects(nline,1);
    peaks = zeros(nline,2);
    labs = cell(nline,1);

    hold on;
    for k = 1:nline
        h(k) = plot(t, ycell{k}, 'LineWidth', 2);

        [peak_y, idx_peak] = max(ycell{k});
        peak_x = t(idx_peak);

        peaks(k,:) = [peak_x, peak_y];
        labs{k} = sprintf('(%.6g, %.6g)', peak_x, peak_y);

        plot(peak_x, peak_y, 'o', ...
            'MarkerFaceColor', h(k).Color, ...
            'MarkerEdgeColor', h(k).Color, ...
            'HandleVisibility', 'off');
    end

    [~, ord] = sort(peaks(:,2), 'descend');
    for ii = 1:nline
        j = ord(ii);
        usedExtents = place_label_inside_axes(ax, peaks(j,1), peaks(j,2), labs{j}, usedExtents, 9);
    end

    xlabel('Time');
    ylabel(ylab);
    title(figtitle);
    legend(ax, h, leglabels, 'Location', 'best', 'Interpreter', 'none');
    grid on;
    hold off;

    if save_figs
        save_one_figure(fname, outdir, dpi_png, save_eps);
    end
end

function xs = smooth_preserve_edges(x, w)
    xs = smoothdata(smoothdata(x, 'movmedian', w), 'movmean', w);

    halfw = floor(w/2);
    halfw = min(halfw, numel(x));

    xs(1:halfw) = x(1:halfw);
    xs(end-halfw+1:end) = x(end-halfw+1:end);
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
                ext = get(ht, 'Extent');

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
    x1 = r1(1); y1 = r1(2); w1 = r1(3); h1 = r1(4);
    x2 = r2(1); y2 = r2(2); w2 = r2(3); h2 = r2(4);

    tf = (x1 < x2+w2) && (x1+w1 > x2) && (y1 < y2+h2) && (y1+h1 > y2);
end

function save_one_figure(fname, outdir, dpi_png, save_eps)
    fname = regexprep(fname, '[^\w\-]', '_');

    png_path = fullfile(outdir, [fname '.png']);
    eps_path = fullfile(outdir, [fname '.eps']);

    if exist('exportgraphics', 'file') == 2
        exportgraphics(gcf, png_path, 'Resolution', dpi_png);
        if save_eps
            exportgraphics(gcf, eps_path, 'ContentType', 'vector');
        end
    else
        print(gcf, png_path, '-dpng', ['-r' num2str(dpi_png)]);
        if save_eps
            print(gcf, eps_path, '-depsc2', '-painters');
        end
    end
end
