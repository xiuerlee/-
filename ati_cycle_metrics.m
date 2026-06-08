function metrics = ati_cycle_metrics(sim, tTransient)
%ATI_CYCLE_METRICS Summary metrics for the tail of a simulation.

if nargin < 2
    tTransient = 0;
end

mask = sim.t >= tTransient;
t = sim.t(mask);
Y = sim.y(mask,:);
U = sim.u(mask);

metrics.peakI = max(Y(:,2));
metrics.meanI = trapz(t, Y(:,2)) / (t(end) - t(1));
metrics.meanL = trapz(t, Y(:,3)) / (t(end) - t(1));
metrics.dutyOn = trapz(t, U) / (t(end) - t(1));

highHits = ati_extract_hits(sim, 'high', tTransient);
lowHits  = ati_extract_hits(sim, 'low',  tTransient);

nPairs = min(numel(highHits.t), numel(lowHits.t));
if nPairs >= 2
    if highHits.t(1) < lowHits.t(1)
        pairTimes = lowHits.t(1:nPairs) - highHits.t(1:nPairs);
        fullTimes = highHits.t(2:nPairs) - highHits.t(1:nPairs-1);
        metrics.onDurMean = mean(pairTimes(1:end-1));
        metrics.periodMean = mean(fullTimes);
    else
        pairTimes = highHits.t(1:nPairs) - lowHits.t(1:nPairs);
        fullTimes = lowHits.t(2:nPairs) - lowHits.t(1:nPairs-1);
        metrics.offDurMean = mean(pairTimes(1:end-1));
        metrics.periodMean = mean(fullTimes);
    end
else
    metrics.periodMean = NaN;
end
end
