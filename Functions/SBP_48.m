%% 1. Solve H_boundary symbolically
Hvec = sym('h', [1 p]);
x = 0:(p-1);

A = sym(zeros(p));
b = sym(zeros(p,1));
for k = 0:(p-1)
    for j = 1:p
        A(k+1,j) = x(j)^k; % left boundary nodes only
    end
    b(k+1) = sum(x.^k)/1; % integral in units of h
end

% Solve the linear system
Hsol_struct = solve(A*Hvec.' == b, Hvec);  % returns struct

% Extract and simplify each element
H_boundary = zeros(1,p,'sym');
for j = 1:p
    H_boundary(j) = simplify(Hsol_struct.(char(Hvec(j))));
end

disp('H_boundary (symbolic fractions, left 8 nodes):');
disp(H_boundary);
