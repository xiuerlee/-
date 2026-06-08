function d = ati_diagnostics(p)
%ATI_DIAGNOSTICS Analytical quantities used in the thesis.

lambdaL = p.a + p.dL - p.rho;
B       = (1 - p.alpha) + p.alpha * p.a / lambdaL;
qoff    = p.beta * p.k;
qon     = qoff * (1 - p.eps);

Roff = qoff * p.s / (p.dT * p.delta) * B;
Ron  = qon  * p.s / (p.dT * p.delta) * B;

d.lambdaL = lambdaL;
d.B       = B;
d.Roff    = Roff;
d.Ron     = Ron;
d.qoff    = qoff;
d.qon     = qon;

if Roff > 1
    d.Toff_star = p.delta / (qoff * B);
    d.Ioff_star = (p.s - p.dT * d.Toff_star) / (qoff * d.Toff_star);
    d.Loff_star = p.alpha * qoff * d.Toff_star * d.Ioff_star / lambdaL;
else
    d.Toff_star = NaN; d.Ioff_star = NaN; d.Loff_star = NaN;
end

if Ron > 1
    d.Ton_star = p.delta / (qon * B);
    d.Ion_star = (p.s - p.dT * d.Ton_star) / (qon * d.Ton_star);
    d.Lon_star = p.alpha * qon * d.Ton_star * d.Ion_star / lambdaL;
else
    d.Ton_star = NaN; d.Ion_star = NaN; d.Lon_star = NaN;
end

% Pure-parameter quantities from the corollary.
d.Tminus_star = p.s / (p.dT + qoff * p.Ihigh);
d.Tplus_star  = p.s / p.dT;
d.Lminus_star = p.alpha * qoff * (1 - p.eps) * d.Tminus_star * p.Ilow / lambdaL;
d.Lplus_star  = p.alpha * qoff * d.Tplus_star  * p.Ihigh / lambdaL;

d.moff_star = qoff * p.s * p.Ilow / (p.dT + qoff * p.Ihigh) * ...
    ((1 - p.alpha) + p.alpha * p.a * (1 - p.eps) / lambdaL) - p.delta * p.Ihigh;

d.mon_star = p.delta * p.Ilow - qoff * (1 - p.eps) * p.s * p.Ihigh / p.dT * ...
    ((1 - p.alpha) + p.alpha * p.a / lambdaL);

d.muoff_star = qoff * p.s / (p.dT + qoff * p.Ihigh) * ...
    ((1 - p.alpha) * p.Ihigh + p.alpha * p.a * (1 - p.eps) * p.Ilow / lambdaL) ...
    - p.delta * p.Ihigh;

d.muon_star = p.delta * p.Ilow - qoff * (1 - p.eps) * p.s / p.dT * ...
    ((1 - p.alpha) * p.Ilow + p.alpha * p.a * p.Ihigh / lambdaL);

if isfield(p, 'Omega')
    d.barrier_off = (1 - p.alpha) * qoff * p.Omega.Tmax * p.Ihigh + p.a * p.Omega.Lmax - p.delta * p.Ihigh;
    d.barrier_on  = (1 - p.alpha) * qon  * p.Omega.Tmin * p.Ilow  + p.a * p.Omega.Lmin - p.delta * p.Ilow;
end
end
