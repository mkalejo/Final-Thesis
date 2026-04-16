function [u, A, f, H_x_global] = solve_linear_convection_diffusion(M, N, a, mu, alpha, beta, boundary_type, SAT_type, cmp_type, BC, D_x, H_x, e1, eN, h_elem, sigma_L, sigma_R, forcing, MMS_fcn)
%{
Description:
    Solves the SS linear convection-diffusion equation.

Inputs:
    M = Number of elements to consider
    a = Wave speed
    mu = diffusion coefficient
    BC = A vector, first column is the location, second column is the value.
         Specifies boundary function. Assumes at left boundary 
    A = A structure, containing the A matrix for all elements
    e1 = A structure, containing the e1 vector for all elements
    eN = A structure, containing the eN vector for all elements
    Q = A structure, containing the Q matrix for all elements
    H = A structure, containing the H matrix for all elements
    boundary_type = Specifies boundary type, 'boundary function' or
    'periodic'
    SAT_type = 'upwind' or 'symmetric' 
%}
    % Initializing variables
    A = struct(); 
    f = struct();

        % Check the stability of the chosen alpha and betas
    if check_weight_stability(a, mu, alpha, beta) == true 

        % Check Boundary Type 
%         if abs(alpha(1)) < 1e-12
%             tau_L = -mu / beta(1);
%         else
%             tau_L = (a*alpha(1) + mu) / (2*alpha(1));
%         end
%         
%         if abs(alpha(2)) < 1e-12
%             tau_R = -mu / beta(2);
%         else
%             tau_R = -(a*alpha(2) - mu) / (2*alpha(2));
%         end
        tau_L = mu / beta(1);
        tau_R = mu / beta(2);

        tau = [tau_L; tau_R];
%         tau = 1/h_elem * tau;

        if M == 1
            for i = 1:M
                fieldName = sprintf('elem_%d', i);
        %         prev_fieldname = sprintf('elem_%d', i-1);
        
                    if boundary_type == "Boundary function"
                            if SAT_type == "Symmetric"
                                fprintf("Can't use Symmetric SAT for 1 element with boundary function conditions. Applied Upwind SAT")
                            end
                            
                            A.(fieldName) = D_x.(fieldName) * (a*eye(size(D_x.(fieldName),1)) - mu*D_x.(fieldName)) ...
                                                - H_x.(fieldName)^(-1) * (tau(1)  * e1.(fieldName) * ( alpha(1)*e1.(fieldName)' ...
                                                + beta(1)*(e1.(fieldName)'*D_x.(fieldName)) ) ...
                                                + tau(end) * eN.(fieldName) * ( alpha(end)*eN.(fieldName)' ...
                                                + beta(end)*(eN.(fieldName)'*D_x.(fieldName)) ));
                            % If MMS, will have a forcing term and will be
                            % accounted for in f
                            if cmp_type == "MMS"
                                f.(fieldName) = forcing.(fieldName) - H_x.(fieldName)\ (tau(1)  * e1.(fieldName) * BC(1) ...
                                      + tau(end) * eN.(fieldName) * BC(end));
                            elseif cmp_type == "Exact"
                                f.(fieldName) = -H_x.(fieldName)\ (tau(1)  * e1.(fieldName) * BC(1) ...
                                      + tau(end) * eN.(fieldName) * BC(end));  
                            end
                            u = A.(fieldName) \ f.(fieldName);
                            H_x_global = H_x.(fieldName);
        %             else %periodic
        %                 if M == 1
        %                 else
        %                 end
                    end
            end
        else % for M > 1 solve globally
            % Note: e1 = rL, eN = rR

            [A, f, H_x_global] = global_A_convection_diffusion(H_x, D_x, e1, eN, a, mu, alpha, beta, tau, sigma_L, sigma_R, BC, N, M, cmp_type, forcing, MMS_fcn);
            u = A\f;
%             confirm = A*u - f
        end
    else
        fprintf("Provided alpha and beta results in an unstable solution");
    end
end