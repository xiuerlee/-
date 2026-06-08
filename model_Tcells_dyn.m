function dydt = model_Tcells_dyn(~, y, params)
T0  = y(1);
R   = y(2);
T1  = y(3);
T2  = y(4);
F   = y(5);
I2  = y(6);
I4  = y(7);
I10 = y(8);
I12 = y(9);
G   = y(10);


DM = params.DM;


phi1 = (I12/(params.K_12 + I12)) * (F/(params.K_F + F)) ...
     * 1/(1 + G/params.K_Gd) * 1/(1 + I4/params.K_4d);

phi2 = (I4 /(params.K_4 + I4 )) ...
     * 1/(1 + G/params.K_Gd) * 1/(1 + I12/params.K_12d) * 1/(1 + F/params.K_Fd);

phiR = (G  /(params.K_G  + G  )) ...
     * 1/(1 + I12/params.K_12d) * 1/(1 + I4/params.K_4d) * 1/(1 + F/params.K_Fd);

J1 = params.alpha_1 * T0 * DM * phi1;  % T0 -> T1
J2 = params.alpha_2 * T0 * DM * phi2;  % T0 -> T2
JR = params.alpha_R * T0 * DM * phiR;  % T0 -> R

dT0 = params.lambda_0 - (J1 + J2 + JR) - params.delta_0 * T0;

dR  = JR ...
    - params.delta_R * R ...
    + (params.beta_R  * I2 /(params.K_2 + I2)) * R;

dT1 = J1 ...
    + (params.beta_11 * I2 /(params.K_2  + I2 )) * T1 ...
    - (params.beta_13 * I10/(params.K_10 + I10)) * T1 ...
    - (params.beta_14 * G  /(params.K_G   + G  )) * T1 ...
    - params.delta_1 * T1;

dT2 = J2 ...
    + (params.beta_20 * I4 /(params.K_4  + I4 )) * T2 ...
    + (params.beta_21 * I2 /(params.K_2  + I2 )) * T2 ...
    - (params.beta_23 * I10/(params.K_10 + I10)) * T2 ...
    - (params.beta_24 * G  /(params.K_G   + G  )) * T2 ...
    - params.delta_2 * T2;

dF   = params.alpha_F      * T1 + params.alpha_Fstar  * DM - params.delta_F   * F;
dI2  = params.alpha_I2     * T1 + params.alpha_I2star * T2 - params.delta_I2  * I2;
dI4  = params.alpha_I4     * T2 + params.alpha_I4star * DM - params.delta_I4  * I4;
dI10 = params.alpha_I10    * T2 + params.alpha_I10star* R  - params.delta_I10 * I10;
dI12 = 0;
dG   = params.alpha_G      * R  + params.alpha_Gstar  * DM - params.delta_G   * G;

dydt = [dT0; dR; dT1; dT2; dF; dI2; dI4; dI10; dI12; dG];
dydt = dydt(:);
end
