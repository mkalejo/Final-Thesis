function [u] = exact_soln(x_1, x_N, alpha, beta, BC, x, a, mu)
    % Exact solution to: -a*u' + mu*u'' = 0
    % General solution: u = C1 + C2*exp(a*x/mu)
    % Derivative:      u' = C2*(a/mu)*exp(a*x/mu)
    % Robin BC: alpha(i)*u + beta(i)*u' = BC(i)
    %
    % Special case: if alpha(i)=0, row becomes beta(i)*(a/mu)*exp(a*x/mu)*C2 = BC(i)
    % C1 does not appear — handle via the 2x2 system which naturally captures this.

    % Row i: alpha(i)*C1 + [alpha(i) + beta(i)*(a/mu)]*exp(a*x_i/mu)*C2 = BC(i)
    % Assumes, x_L = 0, x_R = 1
    
    A = [alpha(1),  (alpha(1) + beta(1)*(a/mu)); ...
         alpha(2),  (alpha(2) + beta(2)*(a/mu)) * exp(a/mu)];

    if rcond(A) < 1e-14
        error('exact_soln: singular system — alpha/beta combination is degenerate.');
    end

    C = A \ [BC(1); BC(2)];

    u = C(1) + C(2)*exp(a*x/mu);
end
