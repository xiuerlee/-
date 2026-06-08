%% Figure 3: threshold-triggered ATI switching with visible transient
clear; clc; 

p = ati_make_params('cycle');
d = ati_diagnostics(p);

% Use an initial condition farther from the attracting cycle so that the
% transient approach is visible in the figure.
x0   = [5.0; 0.15; 0.02];
u0   = 0;
tEnd = 220;

sim = ati_simulate(p, x0, u0, tEnd);

% Display basic diagnostics in the command window.
fprintf('Figure 3 diagnostics:\n');
fprintf('R_off = %.4f\n', d.Roff);
fprintf('R_on  = %.4f\n', d.Ron);
fprintf('I_off^* = %.4f\n', d.Ioff_star);

figure('Color', 'w', 'Position', [100 100 980 760]);
tl = tiledlayout(3,1,'TileSpacing','compact','Padding','compact');
title(tl, sprintf(['Threshold-triggered ATI switching under a cycle-producing parameter set: ', ...
    'R_{off}=%.3f, R_{on}=%.3f, I_{high}=%.2f < I_{off}^*=%.3f'], ...
    d.Roff, d.Ron, p.Ihigh, d.Ioff_star));

% Panel 1: I(t) with threshold lines and event markers.
nexttile;
plot(sim.t, sim.y(:,2), 'LineWidth', 1.5); hold on;
yline(p.Ilow, '--', 'I_{low}', 'LabelHorizontalAlignment', 'left');
yline(p.Ihigh, '--', 'I_{high}', 'LabelHorizontalAlignment', 'left');

highHits = ati_extract_hits(sim, 'high', 0);
lowHits  = ati_extract_hits(sim, 'low', 0);
if ~isempty(highHits.t)
    plot(highHits.t, highHits.I, 'o', 'MarkerSize', 5, 'LineWidth', 1.0);
end
if ~isempty(lowHits.t)
    plot(lowHits.t, lowHits.I, 's', 'MarkerSize', 5, 'LineWidth', 1.0);
end

ylabel('I(t)');
grid on;
xlim([0 tEnd]);
legend({'I(t)','I_{low}','I_{high}','high hits','low hits'}, 'Location', 'best');

% Panel 2: latent reservoir dynamics.
nexttile;
plot(sim.t, sim.y(:,3), 'LineWidth', 1.5);
ylabel('L(t)');
grid on;
xlim([0 tEnd]);

% Panel 3: switching state.
nexttile;
stairs(sim.t, sim.u, 'LineWidth', 1.5);
ylabel('u(t)');
xlabel('Time');
ylim([-0.1 1.1]);
yticks([0 1]);
grid on;
xlim([0 tEnd]);
