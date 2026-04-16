function [forcing, exact_soln_all, BC_correct] = exact_soln_func(N, M, x1, xN, x_exact, a)

    sigma = 1;
    exact_soln_all = zeros(N*M, 1);
    
    for i = 1:M
        fieldName = sprintf('elem_%d', i); % Ensure this matches your loop
        x = x_exact.(fieldName);
        
        idx = (i-1)*N + (1:N);
        
        % 1. The Exact Solution you want (The Bell Curve)
        u_vals = exp(-0.5 * ((x - 0.5) ./ sigma).^2);
        exact_soln_all(idx) = u_vals;
        
        % 2. The REQUIRED Forcing (The Derivative)
        % f = a * du/dx
        forcing.(fieldName) = -a * ((x - 0.5) ./ sigma^2) .* u_vals;
    end
    
    % 3. Set BC to match the start of the bell curve at x=0
    BC_correct = exp(-0.5 * ((x1 - 0.5) ./ sigma).^2);
    BC_correct(1) = exp(-0.5 * ((xN - 0.5) ./ sigma).^2); 

end