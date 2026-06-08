%% Figure 5: successive hits on Sigma_low with visible convergence
clear; clc;

p = ati_make_params('cycle');

% Match the initial condition used in Figure 3 so that the transient
% convergence toward the return-map fixed point is visible.
x0   = [5.0; 0.15; 0.02];
u0   = 0;
tEnd = 220;

sim = ati_simulate(p, x0, u0, tEnd);

% Keep the transient hits instead of discarding the informative part.
lowHits = ati_extract_hits(sim, 'low', 0);

if numel(lowHits.t) < 4
    error('Not enough low-threshold hits were produced. Increase tEnd or change parameters.');
end

n = (1:numel(lowHits.t)).';
Tstar_num = lowHits.T(end);
Lstar_num = lowHits.L(end);
distToLast = sqrt((lowHits.T - Tstar_num).^2 + (lowHits.L - Lstar_num).^2);

figure('Color', 'w', 'Position', [100 100 920 840]);
tl = tiledlayout(3,1,'TileSpacing','compact','Padding','compact');
title(tl, 'Successive hits on \Sigma_{low}: numerical convergence toward the return-map fixed point');

nexttile;
plot(n, lowHits.T, 'o-', 'LineWidth', 1.2, 'MarkerSize', 5); hold on;
yline(Tstar_num, '--', sprintf('tail value %.4f', Tstar_num), 'LabelHorizontalAlignment', 'left');
ylabel('T_n');
grid on;

nexttile;
plot(n, lowHits.L, 's-', 'LineWidth', 1.2, 'MarkerSize', 5); hold on;
yline(Lstar_num, '--', sprintf('tail value %.4f', Lstar_num), 'LabelHorizontalAlignment', 'left');
ylabel('L_n');
grid on;

nexttile;
semilogy(n, max(distToLast, 1e-14), 'd-', 'LineWidth', 1.2, 'MarkerSize', 5);
ylabel('||(T_n,L_n)-(T^*,L^*)||');
xlabel('Return index n');
grid on;
