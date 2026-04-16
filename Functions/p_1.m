%{
p = 1st order

coeff.H_diag      % diagonal entries of H that are != 1 
                    (length = boundary_pnts)

Matrix Q
coeff.Q_int_offset  % Span of nodes being sampled/stencil offsets, e.g. -p:p
coeff.Q_int         % Interior coefficients of matrix Q (length = 2p+1)

coeff.left   % cell array {p x 1}, each entry is a row stencil
coeff.right  % cell array {p x 1}, mirrored stencils
%}

H_diag_vals = [1/2, 1];
H_diag = [H_diag_vals, fliplr(H_diag_vals)];

% Matrix Q
theta_12 = 1/2;

% Q_int_offset = [-1 1];
Q_int = [-1/2, 0, 1/2];

Q_left{1} = [-1/2, theta_12];
Q_left{2} = [-theta_12, 0, 1/2];


Q_right{2} = [-1/2, 0, theta_12];
Q_right{1} = [-theta_12, 1/2];


% Save these variables into a structure
save('p_1.mat', 'H_diag', 'Q_int_offset', 'Q_int', 'Q_left', 'Q_right');



