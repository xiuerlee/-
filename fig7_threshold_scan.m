%% Figure 7: regime diagram in the (I_low, I_high)-plane
clear; clc; close all;

p0 = ati_make_params('cycle');
d0 = ati_diagnostics(p0);

IlowVec  = linspace(0.10, 2.50, 24);
IhighVec = linspace(0.50, max(6.50, d0.Ioff_star + 1.50), 30);

classMap = nan(numel(IhighVec), numel(IlowVec));

for i = 1:numel(IlowVec)
    for j = 1:numel(IhighVec)
        if IhighVec(j) <= IlowVec(i)
            continue;
        end

        p = p0;
        p.Ilow   = IlowVec(i);
        p.Ihigh  = IhighVec(j);
        p.DeltaI = p.Ihigh - p.Ilow;

        try
            classMap(j,i) = localClassifyThresholdPoint(p);
        catch ME
            warning('fig7:pointFailed', ...
                'Classification failed at (Ilow, Ihigh)=(%.4g, %.4g): %s', ...
                p.Ilow, p.Ihigh, ME.message);
            classMap(j,i) = nan;
        end
    end
end

figure('Color', 'w', 'Position', [100 100 860 700]);
imagesc(IlowVec, IhighVec, classMap);
set(gca, 'YDir', 'normal');
colormap(parula(3));
cb = colorbar;
cb.Ticks = [0 1 2];
cb.TickLabels = {'no sustained switching', 'stable order-1 cycle', 'mixed / irregular recurrent switching'};

xlabel('I_{low}');
ylabel('I_{high}');
title(sprintf(['Threshold-plane regime diagram ', ...
    '(R_{off}=%.3f, R_{on}=%.3f, I_{off}^*=%.3f)'], d0.Roff, d0.Ron, d0.Ioff_star));
grid on; box on; hold on;
plot(IlowVec, d0.Ioff_star * ones(size(IlowVec)), 'k--', 'LineWidth', 1.2);
text(IlowVec(2), d0.Ioff_star + 0.12, 'I_{off}^*', 'FontSize', 10, 'BackgroundColor', 'w');

%% ----- local helper functions -----
function classId = localClassifyThresholdPoint(p)
x0List = [ ...
    5.0,  8.0,  8.0; ...
    max(0.05, 0.50*p.Ilow), 0.50*(p.Ilow + p.Ihigh), p.Ihigh + 0.60; ...
    0.02, 0.10, 0.15];

u0List = [0, 0, 1];
tEnd = 320;
tTransient = 80;

labels = zeros(1, numel(u0List));
tailPts = nan(numel(u0List), 2);

for kk = 1:numel(u0List)
    sim = ati_simulate(p, x0List(:,kk), u0List(kk), tEnd);
    labels(kk) = localTailClass(sim, tTransient);

    lowHits = ati_extract_hits(sim, 'low', tTransient);
    if ~isempty(lowHits.t)
        tailPts(kk,:) = [lowHits.T(end), lowHits.L(end)];
    end
end

if all(labels == 0)
    classId = 0;
    return;
end

idx1 = find(labels == 1);
if numel(idx1) >= 2
    refPts = tailPts(idx1,:);
    refPts = refPts(all(isfinite(refPts),2), :);
    if size(refPts,1) >= 2
        spread = max(vecnorm(refPts - mean(refPts,1), 2, 2));
        if spread < 0.08
            classId = 1;
            return;
        end
    elseif size(refPts,1) == 1
        classId = 1;
        return;
    end
end

classId = 2;
end

function label = localTailClass(sim, tTransient)
highHits = ati_extract_hits(sim, 'high', tTransient);
lowHits  = ati_extract_hits(sim, 'low',  tTransient);

if numel(highHits.t) < 4 || numel(lowHits.t) < 4
    label = 0;
    return;
end

nh = min(6, numel(highHits.t));
nl = min(6, numel(lowHits.t));

hInt = diff(highHits.t(end-nh+1:end));
lInt = diff(lowHits.t(end-nl+1:end));

cvH = std(hInt) / max(mean(hInt), eps);
cvL = std(lInt) / max(mean(lInt), eps);

hTail = [highHits.T(end-nh+1:end), highHits.L(end-nh+1:end)];
lTail = [lowHits.T(end-nl+1:end),  lowHits.L(end-nl+1:end)];

spreadH = max(vecnorm(hTail - mean(hTail,1), 2, 2));
spreadL = max(vecnorm(lTail - mean(lTail,1), 2, 2));

if cvH < 0.05 && cvL < 0.05 && spreadH < 0.08 && spreadL < 0.08
    label = 1;
else
    label = 2;
end
end
