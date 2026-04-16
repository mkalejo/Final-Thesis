function [u, error_L2, error_Linf, elem_idx, u_diff, u_exact, x_elem, x_all, A, forcing] = main_driver(N, M, x_1, x_N, a, mu, alpha, beta, sigma_L, sigma_R, p, boundary_type, SAT_type, cmp_type, BC, MMS_fcn, check_BC, SBP_type, transform, slv_eqn)
%{

Description:

Inputs:
    N = A vector containing the number of nodes in each sub-domain/element
    M = Number of elements to consider
    x_1 = A vector, containing the starting node of each sub-domain
    x_N = A vector, containing the end node of each sub-domain
    BC = Specifies boundary function (if any. if not input = [])
    a = Wave speed
    mu = diffusion coefficient 
    p = Degree of approximation
        boundary_type = Specifies boundary type, 'boundary function' or
        'periodic'
    alpha = 1x2 vector containing the alpha weight. First row is the left 
            boundary. Second row is the right boundary.
    beta = 1x2 vector containing the alpha weight. First row is the left 
            boundary. Second row is the right boundary.

    Note: 
        * For LG, it is assumed that only a scalar value is defined for the 
          domain range
        * For LG, N is a scalar indicating the number of nodes in each
        elem, which is identical 

Intermediaries:
uniform_1D_x_axis.m
    x = A structure containing all the discretize elements. Is a
    structures since each element may not neccesarily have the same length.
    Where each field name is an element, where it is a assigned a vector
    of arbitrary size defined by x_1 and x_N for the corresponding
    sub-domain

CSBP_operators_elem.m
    D = A structure, containing the D matrix (differential operator)
        for all elements
    e1 = A structure, containing the e1 vector for all elements
    eN = A structure, containing the eN vector for all elements
    Q = A structure, containing the Q matrix (quadrature-weighted 
        derivative) for all elements 
    H = A structure, containing the H matrix (mimics quadrature rule) 
        for all elements

transform_comp_dom
%}

    % Define computational domain 
    xi_1 = -1;
    xi_N = 1;

    % forcing term 
    forcing = struct();
    
    % Solving for SBP operators for each element
    if SBP_type == "CSBP"
        % Discretizing the domain into elements
        [x_elem, x_all,~, ~, h_nodes, h_elem] = uniform_1D_x_axis(N, M, x_1, x_N);
        [D_x,e1, eN,~,H_x] = CSBP_operators_elem(N, M, h_nodes, p);
    elseif SBP_type == "GSBP LG"
        N = p+1;
        % Define points based on classic Legendre poly 
        [xi] = non_uniform_LG_x_axis(p, M);
        [D_xi,e1, eN,H_xi] = GSBP_LG_operators_elem(N, M, p, xi);
    end
    
    % Transform computational domain to physical domain
    if transform == true
        [D_x,H_x,~, ~, x_all, x_elem, h_elem] = transform_comp_dom(x_1, x_N, xi_1, xi_N, xi, D_xi, H_xi,N, M, e1, eN);
    end

    % correct sigma values 
%     correction = 100*mu/h_elem;
%     
%     sigma_L(1) = sigma_L(1) - correction;
%     sigma_R(1) = sigma_R(1) - correction;
 
    u_exact = zeros(N*M, 1);
    if slv_eqn == "CD" % Convection diffusion
        % Compare exact solution or use method of manufactured solution
        if cmp_type ~= "MMS"
            % Checking provided BC
            [BC] = check_BC_fcn(x_1, x_N, alpha, beta, BC, a, mu);
            [u_exact] = exact_soln(x_1, x_N, alpha, beta, BC, x_all, a, mu);
        else 
            [forcing, BC, fcn] = MMS_calc(MMS_fcn, x_elem, x_1, x_N, a, mu, alpha, beta, M, slv_eqn);
            for i = 1:M
                fieldName = sprintf('elem_%d', i);
                u_exact((i-1)*N + 1 : i*N, 1) = fcn.(fieldName);
            end
        end

        [u, A, ~, H_x_global] = solve_linear_convection_diffusion(M, N, a, mu, alpha, beta, boundary_type, SAT_type, cmp_type, BC, D_x, H_x, e1, eN, h_elem, sigma_L, sigma_R, forcing, MMS_fcn);
        
    else % Linear convection
        if cmp_type ~= "MMS"
            [forcing, u_exact, BC] = exact_soln_func(N, M, x_1, x_N, x_elem, a);
        else 
            [forcing, BC, fcn] = MMS_calc(MMS_fcn, x_elem, x_1, x_N, a, mu, alpha, beta, M, slv_eqn);
            for i = 1:M
                fieldName = sprintf('elem_%d', i);
                u_exact((i-1)*N + 1 : i*N, 1) = fcn.(fieldName);
            end
        end
        [u, A, ~, H_x_global] = solve_linear_convection(N, M, a, BC, H_x, D_x, e1, eN, forcing);
    end

    % [error_L2, error_Linf, elem_idx] = soln_error(H_global, u_exact, u, p, M, mu, MMS_name, x_global)
    [error_L2, error_Linf, elem_idx, u_diff] = soln_error(H_x_global, u_exact,u, p, M, mu, MMS_fcn, x_all);
end