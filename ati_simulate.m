function sim = ati_simulate(p, x0, u0, tEnd, odeOpts)
%ATI_SIMULATE Segment-by-segment simulation of the reduced ATI hybrid model.
%   sim = ATI_SIMULATE(p, x0, u0, tEnd)
%
%   State x = [T; I; L].
%   Mode u = 0: off-treatment, u = 1: on-treatment.

if nargin < 5 || isempty(odeOpts)
    odeOpts = odeset('RelTol', 1e-8, 'AbsTol', 1e-10, 'MaxStep', 0.1);
end

x  = x0(:);
u  = u0;
t0 = 0;

if numel(x) ~= 3
    error('x0 must be a 3-vector [T0; I0; L0].');
end

% Avoid spurious immediate event detection when starting exactly on a threshold.
smallShift = 1e-9;
if u == 0 && abs(x(2) - p.Ihigh) < 1e-12
    x(2) = x(2) - smallShift;
elseif u == 1 && abs(x(2) - p.Ilow) < 1e-12
    x(2) = x(2) + smallShift;
end

T = t0;
Y = x.';
U = u;

te = [];
ye = [];
modeBefore = [];
modeAfter  = [];
eventType  = strings(0,1);

while t0 < tEnd
    segOpts = odeset(odeOpts, 'Events', @(t,y) localEvent(t, y, p, u));
    sol = ode45(@(t,y) localRHS(t, y, p, u), [t0, tEnd], x, segOpts);

    % Append current segment, skipping its first point to avoid duplicates.
    tSeg = sol.x.';
    ySeg = sol.y.';
    if numel(tSeg) > 1
        T = [T; tSeg(2:end)]; %#ok<AGROW>
        Y = [Y; ySeg(2:end,:)]; %#ok<AGROW>
        U = [U; repmat(u, numel(tSeg)-1, 1)]; %#ok<AGROW>
    end

    % No event: simulation ends.
    if isempty(sol.xe)
        break;
    end

    % Record switch.
    tEvent = sol.xe(end);
    yEvent = sol.ye(:,end).';
    if u == 0
        thisType = "high";
    else
        thisType = "low";
    end

    te = [te; tEvent]; %#ok<AGROW>
    ye = [ye; yEvent]; %#ok<AGROW>
    modeBefore = [modeBefore; u]; %#ok<AGROW>
    modeAfter  = [modeAfter; 1-u]; %#ok<AGROW>
    eventType  = [eventType; thisType]; %#ok<AGROW>

    % Append the same event point once more with the updated mode, so that
    % stairs(T, U) reflects the jump in mode.
    T = [T; tEvent]; %#ok<AGROW>
    Y = [Y; yEvent]; %#ok<AGROW>
    U = [U; 1-u]; %#ok<AGROW>

    % Restart from the switching point.
    t0 = tEvent;
    x  = yEvent(:);
    u  = 1 - u;

    if u == 0 && abs(x(2) - p.Ihigh) < 1e-12
        x(2) = x(2) - smallShift;
    elseif u == 1 && abs(x(2) - p.Ilow) < 1e-12
        x(2) = x(2) + smallShift;
    end
end

sim.t = T;
sim.y = Y;
sim.u = U;
sim.events.t = te;
sim.events.y = ye;
sim.events.modeBefore = modeBefore;
sim.events.modeAfter  = modeAfter;
sim.events.type = eventType;
sim.p = p;
end

function dydt = localRHS(~, y, p, u)
T = y(1);
I = y(2);
L = y(3);
q = p.beta * p.k * (1 - p.eps * u);
lambdaL = p.rho - p.a - p.dL;

dydt = [p.s - p.dT * T - q * T * I; ...
        (1 - p.alpha) * q * T * I + p.a * L - p.delta * I; ...
        p.alpha * q * T * I + lambdaL * L];
end

function [value, isterminal, direction] = localEvent(~, y, p, u)
I = y(2);
if u == 0
    value = I - p.Ihigh;
    direction = +1;
else
    value = I - p.Ilow;
    direction = -1;
end
isterminal = 1;
end
