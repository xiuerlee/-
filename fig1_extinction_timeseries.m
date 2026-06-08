%% Figure 1: extinction-type regime (R_off < 1)
clear; clc; 

p = ati_make_params('extinction');
d = ati_diagnostics(p);

disp('Diagnostics for Figure 1');
disp(d);

x0   = [8.0; 1.20; 0.15];
u0   = 0;
tEnd = 120;

sim = ati_simulate(p, x0, u0, tEnd);

figure('Color', 'w', 'Position', [100 100 900 700]);
tl = tiledlayout(4,1,'TileSpacing','compact','Padding','compact');
title(tl, sprintf('Extinction-type regime: R_{off}=%.3f, R_{on}=%.3f', d.Roff, d.Ron));

nexttile;
plot(sim.t, sim.y(:,1), 'LineWidth', 1.5);
ylabel('T(t)'); grid on;

nexttile;
plot(sim.t, sim.y(:,2), 'LineWidth', 1.5); hold on;
yline(p.Ilow, '--', 'I_{low}');
yline(p.Ihigh, '--', 'I_{high}');
ylabel('I(t)'); grid on;

nexttile;
plot(sim.t, sim.y(:,3), 'LineWidth', 1.5);
ylabel('L(t)'); grid on;

nexttile;
stairs(sim.t, sim.u, 'LineWidth', 1.5);
ylabel('u(t)'); xlabel('Time'); ylim([-0.1 1.1]); grid on;
