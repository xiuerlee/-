%% Figure 2: barrier-type exclusion in the (T,L)-plane
clear; clc;

p = ati_make_params('barrier');
d = ati_diagnostics(p);

if ~isfield(p, 'Omega')
    error('Barrier parameter set must contain Omega.');
end

fprintf('Barrier off-condition value = %.6f (must be <= 0)\n', d.barrier_off);

x0   = [2.5; 0.8; 0.02];
u0   = 0;
tEnd = 80;

sim = ati_simulate(p, x0, u0, tEnd);

Lline = linspace(p.Omega.Lmin, p.Omega.Lmax, 200);
Tcrit = (p.delta * p.Ihigh - p.a * Lline) ./ ((1 - p.alpha) * p.beta * p.k * p.Ihigh);

figure('Color', 'w', 'Position', [100 100 800 600]);
plot(sim.y(:,1), sim.y(:,3), 'LineWidth', 1.3); hold on;
rectangle('Position', [p.Omega.Tmin, p.Omega.Lmin, p.Omega.Tmax-p.Omega.Tmin, p.Omega.Lmax-p.Omega.Lmin], ...
    'LineStyle', '--', 'LineWidth', 1.5);
plot(Tcrit, Lline, 'k--', 'LineWidth', 1.2);
plot(sim.y(1,1), sim.y(1,3), 'o', 'MarkerFaceColor', 'k');
text(sim.y(1,1), sim.y(1,3), '  start');

xlabel('T'); ylabel('L'); grid on; box on;
legend({'trajectory', '\Omega', 'g_{off}=0 on \Sigma_{high}', 'start'}, 'Location', 'best');
title('Barrier-type exclusion plot in the (T,L)-plane');
