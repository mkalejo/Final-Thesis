function [forcing, BC, fcn] = MMS_calc(MMS_fcn, x, x_1, x_N, a, mu, alpha, beta, M, slv_eqn)
%{
Description:
    Calculates the forcing function for the method of manufactured
    solutions. The variable 'fcn' is also recycled as the exact solution
    in main_driver.
Inputs:
    MMS_fcn = string specifying manufactured solution type
    x       = struct of physical nodes per element
    a       = advection speed
    mu      = diffusion coefficient
    alpha   = [alpha_L; alpha_R] Robin coefficients
    beta    = [beta_L;  beta_R]  Robin coefficients
    M       = number of elements
    BC      = initial BC guess (will be overwritten)
Outputs:
    forcing = struct of forcing terms per element (not scaled by H^-1)
    BC      = corrected boundary values from manufactured solution
    fcn     = struct of exact solution values per element
%}

    forcing = struct();
    fcn     = struct();

    % Save boundary values for BC computation
    fcn_prime_left  = 0;
    fcn_prime_right = 0;
    fcn_left        = 0;
    fcn_right       = 0;

    for i = 1:M
        fieldName = sprintf('elem_%d', i);
        xi = x.(fieldName);

        if MMS_fcn == "Quadratic"
            fcn.(fieldName)  = xi.^2;
            fcn_prime        = 2*xi;
            fcn_double_prime = 2*ones(size(xi));

            % Save boundary values from first and last element
            if i == 1
                fcn_left       = x_1.^2;
                fcn_prime_left = 2*x_1;
            elseif i == M
                fcn_right       = x_N.^2;
                fcn_prime_right = 2*x_N;
            end

        elseif MMS_fcn == "Asymptotic"
            % Asymptote at right boundary x_N
            % u(x) = 1/(x - x_N), singular at x = x_N
            denom              = x_N-xi;
            fcn.(fieldName)  = 1 ./ denom;
%             xi
%             fcn.(fieldName)
%             fcn.(fieldName)(~isfinite(fcn.(fieldName))) = NaN;
            fcn_prime        = -1 ./ denom.^2;
            fcn_double_prime =  2 ./ denom.^3;

            % Save boundary values from first and last element
            if i == 1
                fcn_left       = 1 ./(x_N-x_1);
                fcn_prime_left = (1 ./(x_N-x_1)).^2;
            elseif i == M
                fcn_right       = 1e3;
                fcn_prime_right = 1e3;
            end

        elseif MMS_fcn == "Triangular Cusp"
            fcn.(fieldName)  = abs(xi - 0.5);
            fcn_prime        = zeros(size(xi));
            fcn_double_prime = zeros(size(xi));

            % Derivative is -1 left of 0.5, +1 right of 0.5
            fcn_prime(xi < 0.5)  = -1;
            fcn_prime(xi > 0.5)  =  1;

            % Derivative undefined at x=0.5
            fcn_prime(xi == 0.5)        = 0;
            fcn_double_prime(xi == 0.5) = 1e2;

            if i == 1
                fcn_left       = abs(x_1 - 0.5);
                fcn_prime_left = -1;
            elseif i == M
                fcn_right       = abs(x_N - 0.5);
                fcn_prime_right = 1;
            end

        elseif MMS_fcn == "Gaussian Bump"
            sig              = 0.1;
            fcn.(fieldName)  = exp(-(xi - 0.5).^2 / (2*sig^2));
            fcn_prime        = -(xi - 0.5) / sig^2 .* fcn.(fieldName);
            fcn_double_prime = ((xi - 0.5).^2 / sig^4 - 1/sig^2) .* fcn.(fieldName);

            if i == 1
                fcn_left       = exp(-(x_1 - 0.5)^2 / (2*sig^2));
                fcn_prime_left = -(x_1 - 0.5) / sig^2 * fcn_left;   % use fcn_left, not fcn.(fieldName)
            elseif i == M
                fcn_right       = exp(-(x_N - 0.5)^2 / (2*sig^2));
                fcn_prime_right = -(x_N - 0.5) / sig^2 * fcn_right;  % use fcn_right, not fcn.(fieldName)
            end
        elseif MMS_fcn == "Circle family"
        
            p_exp = 2; % <-- set p = 1,2,3,... as needed
        
            fcn.(fieldName) = sqrt(1 - xi.^p_exp);
        
            fcn_prime = -(p_exp/2) * xi.^(p_exp-1) ./ sqrt(1 - xi.^p_exp);
        
            fcn_double_prime = ...
                -(p_exp/2) * ((p_exp-1)*xi.^(p_exp-2)./sqrt(1 - xi.^p_exp) + ...
                (p_exp/2)*xi.^(2*p_exp-2)./(1 - xi.^p_exp).^(3/2));
        
            if i == 1
                fcn_left = sqrt(1 - x_1^p_exp);
                fcn_prime_left = -(p_exp/2) * x_1^(p_exp-1) / sqrt(1 - x_1^p_exp);
            elseif i == M
                % Clip x slightly for the boundary evaluation to avoid Inf
                x_clip = min(x_N, 1 - 1e-2); 
                fcn_right = sqrt(1 - x_clip^p_exp);
                fcn_prime_right = -(p_exp/2) * x_clip^(p_exp-1) / sqrt(1 - x_clip^p_exp);
            end
        elseif MMS_fcn == "Squiggle 1"
            % f(x) = (x - 0.5)^(1/3)
            
            % Standard clipping for SBP-SAT MMS verification
            eps_clip = 1e-7; 
            
            % --- 1. The Function: f(x) ---
            % nthroot is essential here to return real roots for negative bases 
            % and avoid complex number warnings during plotting.
            fcn.(fieldName) = nthroot(xi - 0.5, 3);
            
            % --- 2. Create clipped distance for derivatives ---
            % This prevents division by zero if a grid point hits 0.5 exactly.
            diff = xi - 0.5;
            mask = abs(diff) < eps_clip;
            diff_safe = diff;
            diff_safe(mask) = sign(diff(mask) + eps_clip) * eps_clip; % Preserve side of singularity
            
            % --- 3. First Derivative: f'(x) = (1/3)(x - 0.5)^(-2/3) ---
            % Since the numerator of the power (2) is even, this is always positive.
            fcn_prime = (1/3) * (abs(diff_safe)).^(-2/3);
            
            % --- 4. Second Derivative: f''(x) = -(2/9)(x - 0.5)^(-5/3) ---
            % Use sign() to correctly mirror the odd power (-5/3) across x=0.5.
            fcn_double_prime = -(2/9) * sign(diff_safe) .* (abs(diff_safe)).^(-5/3);
            
            % --- 5. Boundary Evaluations ---
            if i == 1
                % Left boundary evaluation
                dL = x_1 - 0.5;
                if abs(dL) < eps_clip, dL = sign(dL + eps_clip) * eps_clip; end
                
                fcn_left = nthroot(x_1 - 0.5, 3);
                fcn_prime_left = (1/3) * (abs(dL))^(-2/3);
                
            elseif i == M
                % Right boundary evaluation
                dR = x_N - 0.5;
                if abs(dR) < eps_clip, dR = sign(dR + eps_clip) * eps_clip; end
                
                fcn_right = nthroot(x_N - 0.5, 3);
                fcn_prime_right = (1/3) * (abs(dR))^(-2/3);
            end
        elseif MMS_fcn == "Squiggle 2"
            % f(x) = 0.5 * (x - 0.5) * |x - 0.5|
            % Class: C1 Continuous 
            % Characteristics: 
            % - f(x) is continuous.
            % - f'(x) is a cusp (continuous but sharp at 0.5).
            % - f''(x) is a step/discontinuity (jumps from -1 to 1).
            
            diff = xi - 0.5;
            abs_diff = abs(diff);
            
            % --- 1. The Function: f(x) ---
            fcn.(fieldName) = 0.5 * diff .* abs_diff;
            
            % --- 2. First Derivative: f'(x) = |x - 0.5| ---
            % This is the "Cusp" point.
            fcn_prime = abs_diff;
            
            % --- 3. Second Derivative: f''(x) = sign(x - 0.5) ---
            % This represents the jump discontinuity at x = 0.5.
            % Note: sign(0) returns 0, which is the correct midpoint for the jump.
            fcn_double_prime = sign(diff);
            
            % --- 4. Boundary Evaluations ---
            if i == 1
                % Left boundary (x_1)
                dL = x_1 - 0.5;
                fcn_left = 0.5 * dL * abs(dL);
                fcn_prime_left = abs(dL);
                
            elseif i == M
                % Right boundary (x_N)
                dR = x_N - 0.5;
                fcn_right = 0.5 * dR * abs(dR);
                fcn_prime_right = abs(dR);
            end
        
        elseif MMS_fcn == "Squiggle 3"
            % Let z be the distance from the kink at 0.5
            z = xi - 0.5;
            
            % f(x) = 1/6 * (z^2) * |z|
            % This is a C2 function. 
            fcn.(fieldName) = (1/6) * (z.^2) .* abs(z);
            
            % f'(x) = 0.5 * z * |z|
            % Continuous (C1), but has a kink in the derivative.
            fcn_prime = 0.5 * z .* abs(z);
            
            % f''(x) = |z|
            % Continuous (C0), but has a sharp corner at z=0 (x=0.5).
            fcn_double_prime = abs(z);
            
            % Note: f'''(x) = sign(z), which is the Step Function you requested.
            
            % Save boundary values for the SAT terms
            if i == 1
                z_L = x_1 - 0.5;
                fcn_left       = (1/6) * (z_L^2) * abs(z_L);
                fcn_prime_left = 0.5 * z_L * abs(z_L);
            elseif i == M
                z_R = x_N - 0.5;
                fcn_right       = (1/6) * (z_R^2) * abs(z_R);
                fcn_prime_right = 0.5 * z_R * abs(z_R);
            end
        elseif MMS_fcn == "C2 Asymptote"
            % f(x) = |1 - x|^2.5
            % Singularity is at the right boundary (x = 1).
            % This is a C2 function: f, f', and f'' are all 0 at x=1.
            % f''' contains the asymptote (1/sqrt(dist)).
            
            % --- 1. The Function: f(x) ---
            dist = abs(1 - xi);
            fcn.(fieldName) = dist.^2.5;
            
            % --- 2. First Derivative: f'(x) = -2.5 * |1 - x|^1.5 ---
            fcn_prime = -2.5 * dist.^1.5;
            
            % --- 3. Second Derivative: f''(x) = 3.75 * |1 - x|^0.5 ---
            fcn_double_prime = 3.75 * dist.^0.5;
            
            % --- 4. Boundary Evaluations ---
            if i == 1
                % Left boundary (usually x=0)
                dist_L = abs(1 - x_1);
                fcn_left       = dist_L^2.5;
                fcn_prime_left = -2.5 * dist_L^1.5;
                
            elseif i == M
                % Right boundary (x=1)
                dist_R = abs(1 - x_N);
                fcn_right       = dist_R^2.5;
                fcn_prime_right = -2.5 * dist_R^1.5;
            end
        elseif MMS_fcn == "C1 Polynomial"
            % f(x) = |1 - x|^1.5
            % Singularity is now at the right boundary (x = 1).
            % This function is C1 continuous, but f'' blows up at x = 1.
            
            eps_clip = 1e-12; 
            
            % --- 1. The Function: f(x) ---
            dist = abs(1 - xi);
            fcn.(fieldName) = dist.^1.5;
            
            % --- 2. First Derivative: f'(x) = -1.5 * (1 - x)^0.5 ---
            % Note the negative sign due to the chain rule on (1-x)
            fcn_prime = -1.5 * dist.^0.5;
            
            % --- 3. Second Derivative: f''(x) = 0.75 / (1 - x)^0.5 ---
            dist_safe = max(dist, eps_clip);
            fcn_double_prime = 0.75 ./ (dist_safe.^0.5);
            
            % --- 4. Boundary Evaluations ---
            if i == 1
                % Left boundary (usually x=0)
                dist_L = abs(1 - x_1);
                fcn_left = dist_L^1.5;
                fcn_prime_left = -1.5 * dist_L^0.5;
                
            elseif i == M
                % Right boundary (x=1)
                % Even with LG nodes, we evaluate the exact limit at the boundary
                dist_R = abs(1 - x_N); 
                fcn_right = dist_R^1.5; % Will be 0 if x_N is exactly 1
                
                % f' at x=1 is 0, but f'' blows up. 
                % Use the safe distance for the right boundary derivative.
                dist_R_safe = max(dist_R, eps_clip);
                fcn_prime_right = -1.5 * dist_R_safe^0.5;
            end
        else
            error('Unknown MMS_fcn: %s', MMS_fcn)
        end

        % Forcing term: residual of manufactured solution in PDE
        % PDE: -a*u' + mu*u'' = 0, so forcing = -(-a*u' + mu*u'')
        if slv_eqn == "CD"
            forcing.(fieldName) = a*fcn_prime - mu*fcn_double_prime;
        elseif slv_eqn == "LC"
            forcing.(fieldName) = a*fcn_prime;
        end
    end

    % Compute correct BCs from manufactured solution
    if slv_eqn == "CD"
        BC = [alpha(1)*fcn_left  + beta(1)*fcn_prime_left; ...
              alpha(2)*fcn_right + beta(2)*fcn_prime_right];
    elseif slv_eqn == "LC"
        BC = [fcn_left; fcn_right];
    end

%     fprintf('MMS BC corrected to [%.6f, %.6f]\n', BC(1), BC(2))
end