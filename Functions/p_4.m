%{
p = 4  (8th order interior, 4th order boundary)

coeff.H_diag      % diagonal entries of H that are != 1 
                  % (length = boundary_pnts = 6)

Matrix Q
coeff.Q_int_offset   % Span of interior stencil offsets (-3:3)
coeff.Q_int          % Interior coefficients (length = 7)

coeff.Q_left   % cell array {6 x 1}, left boundary row stencils
coeff.Q_right  % mirrored right boundary stencils
%}

%% p = 4 (8th order interior, 4th order boundary)
% Optimized free parameters from Fortran source
q16_val = 0.08314829949122060462305047907908720666335;
q17_val = -0.9521334029619388274601963790830716099197e-2;
q47_val = -0.3510216710115618609017136924794334791187e-1;

%% ===== H diagonal entries (Length = 8) =====
h11 = 1498139 / 5080320; h22 = 1107307 / 725760;
h33 = 20761 / 80640;     h44 = 1304999 / 725760;
h55 = 299527 / 725760;   h66 = 103097 / 80640;
h77 = 670091 / 725760;   h88 = 5127739 / 5080320;

H_diag_vals = [h11, h22, h33, h44, h55, h66, h77, h88];
H_diag = [H_diag_vals, fliplr(H_diag_vals)];

%% ===== Interior Stencil (8th order central) =====
Q_int_offset = -4:4;
% Interior coefficients for 8th order: 
% [1/280, -4/105, 1/5, -4/5, 0, 4/5, -1/5, 4/105, -1/280]
Q_int = [1/280, -4/105, 1/5, -4/5, 0, 4/5, -1/5, 4/105, -1/280];

%% ===== Boundary Q coefficients (Derivation from Fortran) =====
q16 = q16_val; q17 = q17_val; q47 = q47_val;

q11 = -1;
q12 = 59065123 / 91445760 + q16 / 3 + 2 / 3 * q17;
q13 = 771343 / 10160640 - 8 / 5 * q16 - 3 * q17;
q14 = -8276887 / 20321280 + 3 * q16 + 5 * q17;
q15 = 17658817 / 91445760 - 8 / 3 * q16 - 10 / 3 * q17;
q18 = -1394311 / 182891520 - q16 / 15 - q17 / 3;

q23 = q47 / 45 + 14 / 3 * q16 + 77 / 9 * q17 - 14866699 / 130636800;
q24 = 18734719 / 13063680 - 35 / 3 * q16 - 175 / 9 * q17 - q47 / 9;
q25 = -2642179 / 3265920 + 35 / 3 * q16 + 140 / 9 * q17 + 2 / 9 * q47;
q26 = 1736509 / 13063680 - 14 / 3 * q16 - 14 / 9 * q17 - 2 / 9 * q47;
q27 = -13219 / 1244160 - 35 / 9 * q17 + q47 / 9;
q28 = 1407281 / 114307200 + q16 / 3 + 13 / 9 * q17 - q47 / 45;

q34 = -3056891 / 4354560 + 14 * q16 + 70 / 3 * q17 + q47 / 3;
q35 = 765701 / 653184 - 56 / 3 * q16 - 245 / 9 * q17 - 8 / 9 * q47;
q36 = -238939 / 414720 + 42 / 5 * q16 + 7 * q17 + q47;
q37 = 754291 / 21772800 + 14 / 3 * q17 - 8 / 15 * q47;
q38 = 762499 / 22861440 - 2/3 * q16 - 20 / 9 * q17 + q47 / 9;

q45 = -10064459 / 26127360 + 35 / 3 * q16 + 175 / 9 * q17 + 10 / 9 * q47;
q46 = 62249 / 77760 - 7 * q16 - 35 / 3 * q17 - 5 / 3 * q47;
q48 = -8276887 / 91445760 + 2 / 3 * q16 + 10 / 9 * q17 - 2 / 9 * q47;

q56 = 792095 / 2612736 + 7 / 3 * q16 + 70 / 9 * q17 + 10 / 9 * q47;
q57 = -42403 / 207360 - 35 / 9 * q17 - 8 / 9 * q47;
q58 = 13906657 / 182891520 - q16 / 3 + 5 / 9 * q17 + 2 / 9 * q47;
q59 = -1 / 280;

q67 = 1360207 / 1741824 + 7 / 3 * q17 + q47 / 3;
q68 = -289189 / 1866240 + q16 / 15 - 7 / 9 * q17 - q47 / 9;
q69 = 4 / 105; q610 = -1 / 280;

q78 = 16676111 / 21772800 + 2 / 9 * q17 + q47 / 45;
q79 = -1 / 5; q710 = 4 / 105; q711 = -1 / 280;

q89 = 4 / 5; q810 = -1 / 5; q811 = 4 / 105; q812 = -1 / 280;

%% ===== Left boundary rows (Cell array {8 x 1}) =====
Q_left = cell(8,1);
Q_left{1} = [q11/2, q12, q13, q14, q15, q16, q17, q18];
Q_left{2} = [-q12, 0, q23, q24, q25, q26, q27, q28];
Q_left{3} = [-q13, -q23, 0, q34, q35, q36, q37, q38];
Q_left{4} = [-q14, -q24, -q34, 0, q45, q46, q47, q48];
Q_left{5} = [-q15, -q25, -q35, -q45, 0, q56, q57, q58, q59];
Q_left{6} = [-q16, -q26, -q36, -q46, -q56, 0, q67, q68, q69, q610];
Q_left{7} = [-q17, -q27, -q37, -q47, -q57, -q67, 0, q78, q79, q710, q711];
Q_left{8} = [-q18, -q28, -q38, -q48, -q58, -q68, -q78, 0, q89, q810, q811, q812];

%% ===== Right boundary (mirrored) =====
Q_right = cell(8,1);
for k = 1:8
    Q_right{k} = -fliplr(Q_left{k});
end

save('p_4.mat', 'H_diag', 'Q_int_offset', 'Q_int', 'Q_left', 'Q_right');