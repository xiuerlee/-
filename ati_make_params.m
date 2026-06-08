function p = ati_make_params(regime)
%ATI_MAKE_PARAMS Parameter sets for the reduced ATI hybrid model.
%   p = ATI_MAKE_PARAMS('extinction') returns a set with R_off < 1.
%   p = ATI_MAKE_PARAMS('cycle') returns a set with R_off > 1 > R_on
%   and I_high < I_off^*, which numerically yields a stable order-1 cycle.
%   p = ATI_MAKE_PARAMS('barrier') uses the same dynamical parameters as the
%   cycle case, but also attaches a rectangular Omega for the barrier plot.

regime = lower(string(regime));

switch regime
    case "extinction"
        p.name   = 'extinction';
        p.s      = 10.0;
        p.dT     = 1.0;
        p.beta   = 0.05;
        p.k      = 1.0;
        p.eps    = 0.80;
        p.alpha  = 0.05;
        p.a      = 0.10;
        p.rho    = 0.05;
        p.dL     = 0.20;
        p.delta  = 1.0;
        p.Ilow   = 0.50;
        p.Ihigh  = 2.00;

    case "cycle"
        p.name   = 'cycle';
        p.s      = 10.0;
        p.dT     = 1.0;
        p.beta   = 0.20;
        p.k      = 1.0;
        p.eps    = 0.80;
        p.alpha  = 0.05;
        p.a      = 0.10;
        p.rho    = 0.05;
        p.dL     = 0.20;
        p.delta  = 1.0;
        p.Ilow   = 0.50;
        p.Ihigh  = 2.00;

    case "barrier"
        p = ati_make_params('cycle');
        p.name = 'barrier';
        p.Omega.Tmin = 0.0;
        p.Omega.Tmax = 3.0;
        p.Omega.Lmin = 0.0;
        p.Omega.Lmax = 0.10;

    otherwise
        error('Unknown regime "%s". Use extinction, cycle, or barrier.', regime);
end

p.lambdaL = p.a + p.dL - p.rho;
p.qoff    = p.beta * p.k;
p.qon     = p.beta * p.k * (1 - p.eps);
p.DeltaI  = p.Ihigh - p.Ilow;
end
