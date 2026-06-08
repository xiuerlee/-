%% Figure 4: phase portrait of the order-1 ATI switching cycle
clear; clc;

p = ati_make_params('cycle');
x0   = [8.0; 0.8; 0.10];
u0   = 0;
tEnd = 300;

sim = ati_simulate(p, x0, u0, tEnd);
mask = sim.t >= 140;   % keep the tail after the transient

figure('Color', 'w', 'Position', [100 100 800 600]);
hold on;
plot(sim.y(mask & sim.u==0,1), sim.y(mask & sim.u==0,2), 'LineWidth', 1.5);
plot(sim.y(mask & sim.u==1,1), sim.y(mask & sim.u==1,2), 'LineWidth', 1.5);

highHits = ati_extract_hits(sim, 'high', 140);
lowHits  = ati_extract_hits(sim, 'low',  140);
plot(highHits.T, highHits.I, 'o', 'MarkerSize', 6, 'MarkerFaceColor', 'auto');
plot(lowHits.T,  lowHits.I,  's', 'MarkerSize', 6, 'MarkerFaceColor', 'auto');

xlabel('T'); ylabel('I'); grid on; box on;
legend({'off-leg', 'on-leg', 'hit at I_{high}', 'hit at I_{low}'}, 'Location', 'best');
title('Phase portrait of the asymptotic order-1 ATI cycle');
