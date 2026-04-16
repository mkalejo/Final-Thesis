%{
p = 3  (6th order interior, 3rd order boundary)

coeff.H_diag      % diagonal entries of H that are != 1 
                  % (length = boundary_pnts = 6)

Matrix Q
coeff.Q_int_offset   % Span of interior stencil offsets (-3:3)
coeff.Q_int          % Interior coefficients (length = 7)

coeff.Q_left   % cell array {6 x 1}, left boundary row stencils
coeff.Q_right  % mirrored right boundary stencils
%}

%% SBP (3,6) Coefficients
p = 3;
% Free parameter
q56 = 5591070156686698065364559 / 7931626489314500743872000;

%% ===== H diagonal (boundary part for p=3) =====
h11 = 13649/43200;
h22 = 12013/8640;
h33 = 2711/4320;
h44 = 5359/4320;
h55 = 7877/8640;
h66 = 43801/43200;

H_diag_vals = [h11, h22, h33, h44, h55, h66];
% Under your convention, H_diag contains the non-1 diagonal entries 
% for BOTH ends (total length 12)
H_diag = [H_diag_vals, fliplr(H_diag_vals)];

%% ===== Interior Stencil =====
Q_int_offset = -3:3;
Q_int = [-1/60, 3/20, -3/4, 0, 3/4, -3/20, 1/60];

%% ===== Boundary Q coefficients =====
q11 = -1/2;
q12 = -953/16200 + q56;
q13 = 715489/259200 - 4*q56;
q14 = -62639/14400 + 6*q56;
q15 = 147127/51840 - 4*q56;
q16 = -89387/129600 + q56;
q23 = -57139/8640 + 10*q56;
q24 = 745733/51840 - 20*q56;
q25 = -18343/1728 + 15*q56;
q26 = 240569/86400 - 4*q56;
q34 = -176839/12960 + 20*q56;
q35 = 242111/17280 - 20*q56;
q36 = -182261/43200 + 6*q56;
q45 = -165041/25920 + 10*q56;
q46 = 710473/259200 - 4*q56;

%% ===== Left boundary rows (Corrected Transition) =====
Q_left = cell(6,1);
Q_left{1} = [ q11, q12, q13, q14, q15, q16 ];
Q_left{2} = [-q12, 0,    q23, q24, q25, q26 ];
Q_left{3} = [-q13,-q23,  0,   q34, q35, q36 ];
% These rows must reach the start of the interior stencil (column 7+) 
% to ensure the row sum is exactly zero.
Q_left{4} = [-q14,-q24, -q34, 0,   q45, q46, Q_int(7) ];
Q_left{5} = [-q15,-q25, -q35,-q45, 0,   q56, Q_int(6), Q_int(7) ];
Q_left{6} = [-q16,-q26, -q36,-q46,-q56, 0,   Q_int(5), Q_int(6), Q_int(7) ];

%% ===== Right boundary (SBP anti-symmetry) =====
Q_right = cell(6,1);
for k = 1:6
    Q_right{k} = -fliplr(Q_left{k});
end

save('p_3.mat', 'H_diag', 'Q_int_offset', 'Q_int', 'Q_left', 'Q_right');