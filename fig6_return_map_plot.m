%% Figure 6: projected return map T_{n+1} versus T_n
clear; clc;

p = ati_make_params('cycle');
x0   = [8.0; 0.8; 0.10];
u0   = 0;
tEnd = 320;

sim = ati_simulate(p, x0, u0, tEnd);
lowHits = ati_extract_hits(sim, 'low', 120);

Tn   = lowHits.T(1:end-1);
Tnp1 = lowHits.T(2:end);

figure('Color', 'w', 'Position', [100 100 700 600]);
plot(Tn, Tnp1, 'o-', 'LineWidth', 1.2, 'MarkerSize', 5); hold on;
lo = min([Tn; Tnp1]);
hi = max([Tn; Tnp1]);
plot([lo hi], [lo hi], 'k--', 'LineWidth', 1.1);

xlabel('T_n'); ylabel('T_{n+1}'); grid on; box on;
title('Projected reduced return map on \Sigma_{low}');
legend({'numerical iterates', 'diagonal'}, 'Location', 'best');
