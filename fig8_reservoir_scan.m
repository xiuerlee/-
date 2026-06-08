%% Figure 8: scan of the latent-reservoir maintenance rate rho
clear; clc;

p0 = ati_make_params('cycle');
rhoVec = linspace(0.01, 0.14, 20);  % keep rho < dL = 0.20

periodVec = nan(size(rhoVec));
peakIVec  = nan(size(rhoVec));
dutyVec   = nan(size(rhoVec));

for i = 1:numel(rhoVec)
    p = p0;
    p.rho = rhoVec(i);
    p.lambdaL = p.a + p.dL - p.rho;

    x0 = [8.0; 0.8; 0.10];
    sim = ati_simulate(p, x0, 0, 260);
    cls = ati_classify_behavior(sim, 120, 0.06);

    if cls == 1
        m = ati_cycle_metrics(sim, 120);
        periodVec(i) = m.periodMean;
        peakIVec(i)  = m.peakI;
        dutyVec(i)   = m.dutyOn;
    end
end

figure('Color', 'w', 'Position', [100 100 850 700]);
tl = tiledlayout(3,1,'TileSpacing','compact','Padding','compact');

nexttile;
plot(rhoVec, periodVec, 'o-', 'LineWidth', 1.2, 'MarkerSize', 5);
ylabel('cycle period'); grid on;

nexttile;
plot(rhoVec, peakIVec, 'o-', 'LineWidth', 1.2, 'MarkerSize', 5);
ylabel('peak I'); grid on;

nexttile;
plot(rhoVec, dutyVec, 'o-', 'LineWidth', 1.2, 'MarkerSize', 5);
ylabel('on-treatment fraction'); xlabel('\rho'); grid on;

title(tl, 'Dependence of ATI switching metrics on the reservoir maintenance rate \rho');
