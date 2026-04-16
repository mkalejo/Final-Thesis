function [BC_corrected] = check_BC_fcn(x_1, x_N, alpha, beta, BC, a, mu)
%     fprintf('>>> check_BC_fcn called with BC=[%.6f, %.6f]\n', BC(1), BC(end));
    % Get exact u at both boundaries
    u_bc = exact_soln(x_1, x_N, alpha, beta, BC, [x_1; x_N], a, mu);
    
    % Compute derivative from the exact solution formula
    % u(x) = C1 + C2*exp(a*x/mu)  =>  u'(x) = C2*(a/mu)*exp(a*x/mu)
    % Reconstruct C2 from the two boundary values
    M_sys = [1, exp(a*x_1/mu); ...
             1, exp(a*x_N/mu)];
    C = M_sys \ u_bc;
    du = [C(2)*(a/mu)*exp(a*x_1/mu); ...
          C(2)*(a/mu)*exp(a*x_N/mu)];
    
    % Recompute BC from Robin condition at each boundary
    BC_corrected = [alpha(1)*u_bc(1) + beta(1)*du(1); ...   % ← u_bc(1) for left
                    alpha(2)*u_bc(2) + beta(2)*du(2)];      % ← u_bc(2) for right

    if any(abs(BC - BC_corrected) > 1e-10)
%         fprintf('BC corrected to [%.6f, %.6f]\n', BC_corrected(1), BC_corrected(2));
    end
end