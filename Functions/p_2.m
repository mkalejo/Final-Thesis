%{
p = 2nd order

coeff.H_diag      % diagonal entries of H that are != 1 
                    (length = boundary_pnts)

Matrix Q
coeff.Q_int_offset  % Span of nodes being sampled/stencil offsets, e.g. -p:p
coeff.Q_int         % Interior coefficients of matrix Q (length = 2p+1)

coeff.left   % cell array {p x 1}, each entry is a row stencil
coeff.right  % cell array {p x 1}, mirrored stencils
%}

H_diag_vals = [17/48, 59/48, 43/48, 49/48];
H_diag = [H_diag_vals, fliplr(H_diag_vals)];

% Boundary 
theta_12 = 59/96;
theta_13 = -1/12;
theta_14 = -1/32;
theta_23 = 59/96;
theta_24 = 0;
theta_34 = 59/96;

% Interior of matrix Q
% int_offset = [-2, -1, 1, 2];
Q_int = [1/12, -8/12, 0, 8/12, -1/12];

Q_left{1} = [-1/2, theta_12, theta_13, theta_14];
Q_left{2} = [-theta_12, 0, theta_23, theta_24];
Q_left{3} = [-theta_13, -theta_23, 0, theta_34, -int(1)];
Q_left{4} = [-theta_14, -theta_24, -theta_34, 0, -int(2), -int(1)];

Q_right{1} = -fliplr(Q_left{1});
Q_right{2} = -fliplr(Q_left{2});
Q_right{3} = -fliplr(Q_left{3});
Q_right{4} = -fliplr(Q_left{4});

% Save these variables into a structure
save('p_2.mat', 'H_diag', 'Q_int_offset', 'Q_int', 'Q_left', 'Q_right');



