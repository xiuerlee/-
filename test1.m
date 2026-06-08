H = y(:, 1);
I = y(:, 2);
V = y(:, 3);
D = y(:, 4);
DM =y(:, 5);
T0 = y(:, 6);
R = y(:, 7);
T1 = y(:, 8);
C = y(:, 9);
CA = y(:, 10);
T2 = y(:, 11);
B = y(:, 12);
BA = y(:, 13);
A = y(:, 14);
Bstar =y(:, 15);
F =y(:, 16);
G =y(:, 17);
I2 =y(:, 18);
I4 =y(:, 19);
I10 =y(:, 20);
I12 =y(:, 21);

dif1=(params.alpha_1 .*DM .* I12) ./ (params.K_12 + I12) .* F./(params.K_F + F) .* (1 ./ (1 + G ./ params.K_G)) .* (1 ./ (1+ I4 ./ params.K_4))
dif2=(params.alpha_2 .*DM .* I4) ./ (params.K_4 + I4) .* 1 ./ (1+ G ./ params.K_G) .* 1 ./ (1+ I12 ./ params.K_12) .* (1 ./ (1 + F ./ params.K_F))
figure;

plot(t, dif1, 'b-', t, dif2); 

