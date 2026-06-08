function classId = ati_classify_behavior(sim, tTransient, relTol)
%ATI_CLASSIFY_BEHAVIOR Crude classification for parameter scans.
%   0 = no sustained recurrent switching
%   1 = stable order-1 cycle (numerically regular in the tail)
%   2 = recurrent switching but not numerically clean order-1 tail

if nargin < 2
    tTransient = 120;
end
if nargin < 3
    relTol = 0.05;
end

highHits = ati_extract_hits(sim, 'high', tTransient);
lowHits  = ati_extract_hits(sim, 'low',  tTransient);

if numel(highHits.t) < 4 || numel(lowHits.t) < 4
    classId = 0;
    return;
end

% Tail regularity checks.
nh = min(6, numel(highHits.t));
nl = min(6, numel(lowHits.t));
lastHighT = highHits.T(end-nh+1:end);
lastHighL = highHits.L(end-nh+1:end);
lastLowT  = lowHits.T(end-nl+1:end);
lastLowL  = lowHits.L(end-nl+1:end);

highIntervals = diff(highHits.t(end-nh+1:end));
lowIntervals  = diff(lowHits.t(end-nl+1:end));

regularHigh = all(abs(highIntervals - mean(highIntervals)) <= relTol * max(mean(highIntervals), eps));
regularLow  = all(abs(lowIntervals  - mean(lowIntervals))  <= relTol * max(mean(lowIntervals),  eps));
clusterHigh = std(lastHighT) < relTol * max(mean(lastHighT), 1e-6) && std(lastHighL) < relTol * max(mean(lastHighL), 1e-6);
clusterLow  = std(lastLowT)  < relTol * max(mean(lastLowT),  1e-6) && std(lastLowL)  < relTol * max(mean(lastLowL),  1e-6);

if regularHigh && regularLow && clusterHigh && clusterLow
    classId = 1;
else
    classId = 2;
end
end
