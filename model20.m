% 模型函数
function dydt = model20(~, y, params)
    H = y(1);
    I = y(2);
    V = y(3);
    D = y(4);
    DM = y(5);
    T0 = y(6);
    R = y(7);
    T1 = y(8);
     C = y(9);
    CA = y(10);
    T2 = y(11);
    B = y(12);
    BA = y(13);
    A = y(14);

    
   

 fF = (params.alpha_F * T1 + params.alpha_Fstar * CA) / (params.delta_F);
 fI2 =(params.alpha_I2 * T1 + params.alpha_I2star * T2 + params.alpha_IC * CA) / (params.delta_I2);
 fI4 = (params.alpha_I4 * T2 + params.alpha_I4star * DM) / (params.delta_I4);
 fI10 = (params.alpha_I10star * R +params.alpha_I10 * T2) / (params.delta_I10);
 fI12 = (params.alpha_I12star * DM) / (params.delta_I12);
 fG = (params.alpha_G * R + params.alpha_Gstar * DM) / (params.delta_G);
fBstar = (params.s_2 * T2 * B) / (params.s_3 * T2 + params.delta_Bstar);

    dH_dt = params.lambda_H - params.tau * H * V - params.delta_H * H;
    dI_dt = params.tau * H * V - (params.r_C * CA * I * fF)/(params.K_F + fF) - params.delta_I * I;
    dV_dt = params.n * params.delta_I * I - params.r_A * A * V - params.delta_V * V;
    dD_dt = params.lambda_D - params.alpha_D * D* V -params.delta_D * D;
    dDM_dt = params.alpha_D * D* V- (params.beta_D1 * fI10 * DM) / (params.K_10 + fI10) - (params.beta_D2 * fG * DM) / (params.K_G + fG) - params.delta_DM * DM;
    dT0_dt = params.lambda_0 - (params.alpha_1 * T0 * DM * fI12) / (params.K_12 + fI12) * (1 / (1 + fG * params.betaG1 / params.K_G)) * (1 / (1+ fI4 * params.beta4 / params.K_4)) - (params.alpha_2 * T0 * DM * fI4) / (params.K_4 + fI4)  * 1 / (1+ fG * params.betaG2 / params.K_G) * 1 / (1+ fI12 * params.beta12 / params.K_12) - (params.alpha_R * T0 * DM * fG) / (params.K_G + fG) * 1 / (1+ fI12 * params.beta12R / params.K_12) * (1 / (1+ fI4 * params.beta4R / params.K_4)) - params.delta_0 * T0;
    dR_dt = (params.alpha_R * T0 * DM * fG) / (params.K_G + fG) * 1 / (1+ fI12 * params.beta12R / params.K_12) * (1 / (1+ fI4 * params.beta4R / params.K_4))- params.delta_R * R + (params.beta_R * fI2 * R) / (params.K_2 + fI2);
    dT1_dt = (params.alpha_1 * T0 * DM * fI12) / (params.K_12 + fI12)  * (1 / (1 + fG * params.betaG1 / params.K_G)) * (1 / (1+ fI4 * params.beta4 / params.K_4)) + (params.beta_10 * fF * T1) / (params.K_F + fF) + (params.beta_11 * fI2 * T1) / (params.K_2 + fI2) ...
             - (params.beta_12 * fI4 * T1) / (params.K_4 + fI4) -(params.beta_13 * fI10 * T1) / (params.K_10 + fI10) - (params.beta_14 * fG * T1) / (params.K_G + fG) - params.delta_1 * T1;
    dC_dt = params.lambda_C - params.s_1 * DM * C - params.delta_C * C;
    dCA_dt = params.s_1 * DM * C + (params.alpha_C * fI2 * CA) / (params.K_2 + fI2)-params.delta_CA * CA;
    dT2_dt = (params.alpha_2 * T0 * DM * fI4) / (params.K_4 + fI4) * 1 / (1+ fG * params.betaG2 / params.K_G) * 1 / (1+ fI12 * params.beta12 / params.K_12)  + (params.beta_20 * fI4 * T2) / (params.K_4 + fI4)  - (params.beta_23 * fI10 * T2) / (params.K_10 + fI10) - (params.beta_24 * fG * T2) / (params.K_G + fG) -(params.beta_22 * fF * T2) / (params.K_F + fF) - params.delta_2 * T2 + (params.beta_21 * fI2 * T2) / (params.K_2 + fI2);
    dB_dt = params.lambda_B - params.s_2 * T2 * B - params.delta_B * B;
    dBA_dt = params.s_3 * T2 * fBstar + (params.alpha_Bstar * fI4 * BA) / (params.K_4 + fI4) - params.delta_BA * BA  + (params.alpha_B * fI2 * BA) / (params.K_2 + fI2);
    dA_dt = params.pi_A * BA - params.delta_A * A;
    
    dydt = [dH_dt; dI_dt; dV_dt; dD_dt; dDM_dt; dT0_dt; dR_dt; dT1_dt; dC_dt; dCA_dt;dT2_dt; dB_dt; dBA_dt; dA_dt;];
    dydt = dydt(:); % 确保 dydt 是列向量
end