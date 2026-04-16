function [stability] = check_weight_stability(a, mu, alpha, beta)

    % Left boundary
    if abs(beta(1)) < 1e-12
        % Pure Dirichlet (beta=0): always stable, skip gamma check
        gamma_L = -1;  % force pass
    else
        gamma_L = a + 2*(mu/beta(1))*alpha(1);
    end

    % Right boundary
    if abs(beta(2)) < 1e-12
        % Pure Dirichlet (beta=0): always stable
        gamma_R = 1;   % force pass
    else
        gamma_R = a + 2*(mu/beta(end))*alpha(end);
    end

    stability = (gamma_L < 0) && (gamma_R > 0);

%     if ~stability
%         fprintf('Stability FAILED: gamma_L=%.4f (need <0), gamma_R=%.4f (need >0)\n', gamma_L, gamma_R)
%     else
%         fprintf('Stability PASSED: gamma_L=%.4f, gamma_R=%.4f\n', gamma_L, gamma_R)
%     end
end