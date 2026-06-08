function dz = model_Tcells_nd1(~, z, p)

t0  = z(1); r   = z(2); t1  = z(3); t2  = z(4);
i2  = z(5); f   = z(6); i4  = z(7); i10 = z(8);
g   = z(9); i12 = z(10);

% 调节因子
phi1 = (i12./(1+i12)).*(f./(1+f)) ./ (1+g) ./ (1+i4);
phi2 = (i4 ./(1+i4 ))              ./ (1+g) ./ (1+i12) ./ (1+f);
phiR = (g  ./(1+g  ))              ./ (1+i4) ./ (1+i12) ./ (1+f);

% T 细胞方程
dt0  = p.s_lambda - p.a1*t0.*phi1 - p.a2*t0.*phi2 - p.aR*t0.*phiR - t0;
dr   = p.aR*t0.*phiR + p.bR*r.*(i2./(1+i2)) - p.dR*r;

dt1  = p.a1*t0.*phi1 + p.b11*t1.*(i2./(1+i2)) ...
     - p.b13*t1.*(i10./(1+i10)) - p.b14*t1.*(g./(1+g)) - p.d1*t1;

dt2  = p.a2*t0.*phi2 + p.b20*t2.*(i4./(1+i4)) + p.b21*t2.*(i2./(1+i2)) ...
     - p.b23*t2.*(i10./(1+i10)) - p.b24*t2.*(g./(1+g)) - p.d2*t2;

% 细胞因子方程 + 统一进入项
di2  = p.c_I2*t1   + p.c_I2s*t2  - p.d_I2*i2  + p.j_I2;
df   = p.c_F*t1    + p.s_F       - p.d_F *f   + p.j_F;
di4  = p.c_I4*t2   + p.s_I4      - p.d_I4*i4  + p.j_I4;
di10 = p.c_I10*t2  + p.c_I10s*r  - p.d_I10*i10 + p.j_I10;
dg   = p.c_G*r     + p.s_G       - p.d_G *g   + p.j_G;
di12 = 0;

dz = [dt0; dr; dt1; dt2; di2; df; di4; di10; dg; di12];
end
