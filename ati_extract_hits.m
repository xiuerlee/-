function hits = ati_extract_hits(sim, whichType, tTransient)
%ATI_EXTRACT_HITS Extract threshold-hitting points after a transient time.
%   hits is a struct with fields t, T, I, L, idx.
%
%   This version is robust to the case where no matching events exist.

if nargin < 3
    tTransient = 0;
end

mask = sim.events.t >= tTransient & sim.events.type == string(whichType);
idx  = find(mask);

hits.idx = idx;
hits.t   = sim.events.t(mask);

% No matching event after the transient: return empty column vectors.
if isempty(idx) || isempty(sim.events.y)
    hits.T = zeros(0,1);
    hits.I = zeros(0,1);
    hits.L = zeros(0,1);
    return;
end

Y = sim.events.y(mask, :);

% Be defensive about shape, in case a single row/event is returned in an
% unexpected form.
if isempty(Y)
    hits.T = zeros(0,1);
    hits.I = zeros(0,1);
    hits.L = zeros(0,1);
    return;
end

if size(Y,2) < 3
    error('ati_extract_hits:badEventArray', ...
        'sim.events.y must have at least 3 columns [T, I, L].');
end

hits.T = Y(:,1);
hits.I = Y(:,2);
hits.L = Y(:,3);
end
