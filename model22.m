% 模型函数
function dydt = model22(~, y, params)
    H = y(1);
    I = y(2);
    V = y(3);
    D = y(4);
    Dstar = y(5);
    DM = y(6);
    T0 = y(7);
    R = y(8);
    T1 = y(9);
     C = y(10);
    CA = y(11);
    T2 = y(12);
    B = y(13);
    BA = y(14);
    A = y(15);
    Bstar =y(16);
    F =y(17);
    G =y(18);
    I2 =y(19);
    I4 =y(20);
    I10 =y(21);
    I12 =y(22);

    
   


    dH_dt = params.lambda_H - params.tau * H * V - params.delta_H * H;
    dI_dt = params.tau * H * V - (params.r_C * CA * I * F)/(params.K_F + F)  - params.delta_I * I;
    dV_dt = params.n * params.delta_I * I - params.r_A * A * V - params.delta_V * V;
    dD_dt = params.lambda_D - params.alpha_D * D* V -params.delta_D * D;
    dDstar_dt = params.alpha_D * D* V - (params.beta_D0 * F * Dstar) / (params.K_F + F) - params.delta_Dstar * Dstar
    dDM_dt = (params.beta_D0 * F * Dstar) / (params.K_F + F)- (params.beta_D1 * I10 * DM) / (params.K_10 + I10) - (params.beta_D2 * G * DM) / (params.K_G + G) - params.delta_DM * DM;
    dT0_dt = params.lambda_0 - (params.alpha_1 * T0 * DM * I12) / (params.K_12 + I12) * (1 / (1 + G * params.betaG1 / params.K_G)) * (1 / (1+ I4 * params.beta4 / params.K_4)) - (params.alpha_2 * T0 * DM * I4) / (params.K_4 + I4)  * 1 / (1+ G * params.betaG2 / params.K_G) * 1 / (1+ I12 * params.beta12 / params.K_12) - (params.alpha_R * T0 * DM * G) / (params.K_G + G) * 1 / (1+ I12 * params.beta12R / params.K_12) * (1 / (1+ I4 * params.beta4R / params.K_4)) - params.delta_0 * T0;
    dR_dt = (params.alpha_R * T0 * DM * G) / (params.K_G + G) * 1 / (1+ I12 * params.beta12R / params.K_12) * (1 / (1+ I4 * params.beta4R / params.K_4))- params.delta_R * R + (params.beta_R * I2 * R) / (params.K_2 + I2);
    dT1_dt = (params.alpha_1 * T0 * DM * I12) / (params.K_12 + I12)  * (1 / (1 + G * params.betaG1 / params.K_G)) * (1 / (1+ I4 * params.beta4 / params.K_4)) + (params.beta_10 * F * T1) / (params.K_F + F) + (params.beta_11 * I2 * T1) / (params.K_2 + I2) ...
             - (params.beta_12 * I4 * T1) / (params.K_4 + I4) -(params.beta_13 * I10 * T1) / (params.K_10 + I10)  - params.delta_1 * T1;
    dC_dt = params.lambda_C - params.s_1 * DM * C - params.delta_C * C;
    dCA_dt = params.s_1 * DM * C + (params.alpha_C * I2 * CA) / (params.K_2 + I2)-params.delta_CA * CA;
    dT2_dt = (params.alpha_2 * T0 * DM * I4) / (params.K_4 + I4) * 1 / (1+ G * params.betaG2 / params.K_G) * 1 / (1+ I12 * params.beta12 / params.K_12)  + (params.beta_20 * I4 * T2) / (params.K_4 + I4)  - (params.beta_23 * I10 * T2) / (params.K_10 + I10) -(params.beta_22 * F * T2) / (params.K_F + F) - params.delta_2 * T2 + (params.beta_21 * I2 * T2) / (params.K_2 + I2);
    dB_dt = params.lambda_B - params.s_2 * T2 * B - params.delta_B * B;
    dBA_dt = params.s_3 * T2 * Bstar + (params.alpha_Bstar * I4 * BA) / (params.K_4 + I4) - params.delta_BA * BA  + (params.alpha_B * I2 * BA) / (params.K_2 + I2);
    dA_dt = params.pi_A * BA - params.delta_A * A;
    dBstar_dt = params.s_2 * T2 * B - params.s_3 * T2 *Bstar - params.delta_Bstar * Bstar;
    dF_dt = params.alpha_F * T1 + params.alpha_Fstar * CA - params.delta_F * F;
    dG_dt = params.alpha_G * R + params.alpha_Gstar * DM -params.delta_G * G;
    dI2_dt = params.alpha_I2 * T1 - params.delta_I2 * I2 + params.alpha_I2star * T2 + params.alpha_IC * CA;
    dI4_dt = params.alpha_I4 * T2 + params.alpha_I4star * DM -params.delta_I4 * I4;
    dI10_dt =params.alpha_I10star * R +params.alpha_I10 * T2 - params.delta_I10 * I10;
    dI12_dt =params.alpha_I12star * DM - params.delta_I12 * I12;
    
    dydt = [dH_dt; dI_dt; dV_dt; dD_dt; dDstar_dt; dDM_dt; dT0_dt; dR_dt; dT1_dt; dC_dt; dCA_dt;dT2_dt; dB_dt; dBA_dt; dA_dt;dBstar_dt;dF_dt;dG_dt;dI2_dt;dI4_dt;dI10_dt;dI12_dt;];
    dydt = dydt(:); % 确保 dydt 是列向量
end