function dydt = model_Tcells_2comp(~, y, params)
T0_LN   = y(1);
R_LN    = y(2);
T1_LN   = y(3);
T2_LN   = y(4);
F_LN    = y(5);
I2_LN   = y(6);
I4_LN   = y(7);
I10_LN  = y(8);
I12_LN  = y(9);
G_LN    = y(10);
T0_PB   = y(11);
R_PB    = y(12);
T1_PB   = y(13);
T2_PB   = y(14);
F_PB    = y(15);
I2_PB   = y(16);
I4_PB   = y(17);
I10_PB  = y(18);
I12_PB  = y(19);
G_PB    = y(20);

%--------------------%
%  读参数 params     %
%--------------------%

DM = params.DM;   % 抗原量

% 你原模型里的参数
lambda_0 = params.lambda_0;

alpha_1  = params.alpha_1;
alpha_2  = params.alpha_2;
alpha_R  = params.alpha_R;

delta_0  = params.delta_0;
delta_1  = params.delta_1;
delta_2  = params.delta_2;
delta_R  = params.delta_R;

beta_R   = params.beta_R;
beta_11  = params.beta_11;
beta_13  = params.beta_13;
beta_14  = params.beta_14;
beta_20  = params.beta_20;
beta_21  = params.beta_21;
beta_23  = params.beta_23;
beta_24  = params.beta_24;

alpha_F      = params.alpha_F;
alpha_Fstar  = params.alpha_Fstar;
delta_F      = params.delta_F;

alpha_I2     = params.alpha_I2;
alpha_I2star = params.alpha_I2star;
delta_I2     = params.delta_I2;

alpha_I4     = params.alpha_I4;
alpha_I4star = params.alpha_I4star;
delta_I4     = params.delta_I4;

alpha_I10     = params.alpha_I10;
alpha_I10star = params.alpha_I10star;
delta_I10     = params.delta_I10;

alpha_G      = params.alpha_G;
alpha_Gstar  = params.alpha_Gstar;
delta_G      = params.delta_G;

% Hill 常数
K_12  = params.K_12;
K_F   = params.K_F;
K_Gd  = params.K_Gd;
K_4d  = params.K_4d;
K_4   = params.K_4;
K_12d = params.K_12d;
K_Fd  = params.K_Fd;
K_G   = params.K_G;
K_2   = params.K_2;
K_10  = params.K_10;

% 迁移 / 交换参数
% T cell: LN -> PB
k_T0_LN_PB = params.k_T0_LN_PB;
k_T1_LN_PB = params.k_T1_LN_PB;
k_T2_LN_PB = params.k_T2_LN_PB;
k_R_LN_PB  = params.k_R_LN_PB;

% T cell: PB -> LN
k_T0_PB_LN = params.k_T0_PB_LN;
k_T1_PB_LN = params.k_T1_PB_LN;
k_T2_PB_LN = params.k_T2_PB_LN;
k_R_PB_LN  = params.k_R_PB_LN;

% cytokine 交换（LN <-> PB）
k_cyto_LN_PB = params.k_cyto_LN_PB;
k_cyto_PB_LN = params.k_cyto_PB_LN;

% PB baseline 源项
sF_PB   = params.sF_PB;
sI2_PB  = params.sI2_PB;
sI4_PB  = params.sI4_PB;
sI10_PB = params.sI10_PB;
sI12_PB = params.sI12_PB;
sG_PB   = params.sG_PB;

%--------------------%
%  φ 函数 (LN 内)    %
%--------------------%

phi1 = ( I12_LN/(K_12 + I12_LN) ) .* ( F_LN/(K_F + F_LN) ) ...
     .* 1./(1 + G_LN./K_Gd) .* 1./(1 + I4_LN./K_4d);

phi2 = ( I4_LN/(K_4 + I4_LN) ) ...
     .* 1./(1 + G_LN./K_Gd) .* 1./(1 + I12_LN./K_12d) ...
     .* 1./(1 + F_LN./K_Fd);

phiR = ( G_LN/(K_G + G_LN) ) ...
     .* 1./(1 + I12_LN./K_12d) .* 1./(1 + I4_LN./K_4d) ...
     .* 1./(1 + F_LN./K_Fd);

% LN 内分化通量
J1_LN = alpha_1 * T0_LN * DM .* phi1;  % T0 -> T1
J2_LN = alpha_2 * T0_LN * DM .* phi2;  % T0 -> T2
JR_LN = alpha_R * T0_LN * DM .* phiR;  % T0 -> R


dT0_LN = lambda_0 ...
       - (J1_LN + J2_LN + JR_LN) ...
       - delta_0 * T0_LN ...
       - k_T0_LN_PB * T0_LN ...
       + k_T0_PB_LN * T0_PB;

dR_LN  = JR_LN ...
       - delta_R * R_LN ...
       + beta_R * ( I2_LN/(K_2 + I2_LN) ) * R_LN ...
       - k_R_LN_PB * R_LN ...
       + k_R_PB_LN * R_PB;

dT1_LN = J1_LN ...
       + beta_11 * ( I2_LN/(K_2 + I2_LN) ) * T1_LN ...
       - beta_13 * ( I10_LN/(K_10 + I10_LN) ) * T1_LN ...
       - beta_14 * ( G_LN/(K_G + G_LN) ) * T1_LN ...
       - delta_1 * T1_LN ...
       - k_T1_LN_PB * T1_LN ...
       + k_T1_PB_LN * T1_PB;

dT2_LN = J2_LN ...
       + beta_20 * ( I4_LN/(K_4 + I4_LN) ) * T2_LN ...
       + beta_21 * ( I2_LN/(K_2 + I2_LN) ) * T2_LN ...
       - beta_23 * ( I10_LN/(K_10 + I10_LN) ) * T2_LN ...
       - beta_24 * ( G_LN/(K_G + G_LN) ) * T2_LN ...
       - delta_2 * T2_LN ...
       - k_T2_LN_PB * T2_LN ...
       + k_T2_PB_LN * T2_PB;

dF_LN   = alpha_F  * T1_LN + alpha_Fstar  * DM ...
        - delta_F  * F_LN ...
        - k_cyto_LN_PB * F_LN ...
        + k_cyto_PB_LN * F_PB;

dI2_LN  = alpha_I2 * T1_LN + alpha_I2star * T2_LN ...
        - delta_I2 * I2_LN ...
        - k_cyto_LN_PB * I2_LN ...
        + k_cyto_PB_LN * I2_PB;

dI4_LN  = alpha_I4 * T2_LN + alpha_I4star * DM ...
        - delta_I4 * I4_LN ...
        - k_cyto_LN_PB * I4_LN ...
        + k_cyto_PB_LN * I4_PB;

dI10_LN = alpha_I10 * T2_LN + alpha_I10star * R_LN ...
        - delta_I10 * I10_LN ...
        - k_cyto_LN_PB * I10_LN ...
        + k_cyto_PB_LN * I10_PB;

% I12_LN：按你原模型 dI12 = 0，这里只加交换
dI12_LN = - k_cyto_LN_PB * I12_LN ...
          + k_cyto_PB_LN * I12_PB;

dG_LN   = alpha_G * R_LN + alpha_Gstar * DM ...
        - delta_G * G_LN ...
        - k_cyto_LN_PB * G_LN ...
        + k_cyto_PB_LN * G_PB;

%--------------------%
%  PB 方程           %
%--------------------%

% 假设 PB 的死亡率 = LN：delta_0, delta_1, delta_2, delta_R

dT0_PB = - delta_0 * T0_PB ...
         + k_T0_LN_PB * T0_LN ...
         - k_T0_PB_LN * T0_PB;

dR_PB  = - delta_R * R_PB ...
         + k_R_LN_PB * R_LN ...
         - k_R_PB_LN * R_PB;

dT1_PB = - delta_1 * T1_PB ...
         + k_T1_LN_PB * T1_LN ...
         - k_T1_PB_LN * T1_PB;

dT2_PB = - delta_2 * T2_PB ...
         + k_T2_LN_PB * T2_LN ...
         - k_T2_PB_LN * T2_PB;

dF_PB   = k_cyto_LN_PB * F_LN ...
        - k_cyto_PB_LN * F_PB ...
        - delta_F * F_PB ...
        + sF_PB;

dI2_PB  = k_cyto_LN_PB * I2_LN ...
        - k_cyto_PB_LN * I2_PB ...
        - delta_I2 * I2_PB ...
        + sI2_PB;

dI4_PB  = k_cyto_LN_PB * I4_LN ...
        - k_cyto_PB_LN * I4_PB ...
        - delta_I4 * I4_PB ...
        + sI4_PB;

dI10_PB = k_cyto_LN_PB * I10_LN ...
        - k_cyto_PB_LN * I10_PB ...
        - delta_I10 * I10_PB ...
        + sI10_PB;

dI12_PB = k_cyto_LN_PB * I12_LN ...
        - k_cyto_PB_LN * I12_PB ...
        + sI12_PB;

dG_PB   = k_cyto_LN_PB * G_LN ...
        - k_cyto_PB_LN * G_PB ...
        - delta_G * G_PB ...
        + sG_PB;


dydt = [
    dT0_LN; dR_LN; dT1_LN; dT2_LN; ...
    dF_LN; dI2_LN; dI4_LN; dI10_LN; dI12_LN; dG_LN; ...
    dT0_PB; dR_PB; dT1_PB; dT2_PB; ...
    dF_PB; dI2_PB; dI4_PB; dI10_PB; dI12_PB; dG_PB ...
];

dydt = dydt(:);

end
