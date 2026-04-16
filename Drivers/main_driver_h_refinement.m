function [u_refine, error_L2_refine, error_Linf_refine, convergence_rate, A,x,exact, forcing] = main_driver_h_refinement(N, M, x_1, x_N, a, mu, alpha, beta, sigma_L, sigma_R, p, boundary_type, SAT_type, BC, MMS_fcn, cmp_type, check_BC, SBP_type, transform, slv_eqn)
%{
Description:
    Calculate the solution for every N number of points specified in
    'M'
%}
    u_refine = struct();
    error_L2_struct = struct();
    error_Linf_struct = struct(); 
    elem_idx_struct = struct();
    u_diff_struct = struct();

    error_L2_refine   = zeros(size(M,1), 1);

    u_diff_exact = zeros(size(M,1), 1);
    u_diff   = zeros(size(M,1), 1);

    
    for i = 1:size(M,1)
        fieldName_M = sprintf('M_%d', i);

        % MMS
        if cmp_type == "MMS"
            [u_refine.(fieldName_M), error_L2_struct.(fieldName_M), error_Linf_struct.(fieldName_M), elem_idx_struct.(fieldName_M) u_diff_struct.(fieldName_M), exact, ~, x, A.(fieldName_M), forcing.(fieldName_M)] = main_driver(N, M(i), x_1, x_N, a, mu, alpha, beta, sigma_L, sigma_R, p, boundary_type, SAT_type, "MMS", BC, MMS_fcn, check_BC, SBP_type, transform, slv_eqn);
            error_L2_refine(i) = error_L2_struct.(fieldName_M); % error_L2_refine_struct.(fieldName_M).(fieldName_elem)
            error_Linf_refine(i) = error_Linf_struct.(fieldName_M);

            u_diff(i) = mean(u_diff_struct.(fieldName_M));
            plot_exact_sbp_solns(x, exact,u_refine.(fieldName_M),N, MMS_fcn, cmp_type,M(i),mu, p)
        else
            % Exact 
            % [u, error_L2, error_Linf, elem_idx, u_diff, u_exact, x_elem, x_all, A, forcing]
            [u_refine.(fieldName_M), error_L2_struct.(fieldName_M), error_Linf_struct.(fieldName_M), elem_idx_struct.(fieldName_M), u_diff_struct.(fieldName_M), exact, ~, x, A.(fieldName_M), forcing.(fieldName_M)] = main_driver(N, M(i), x_1, x_N, a, mu, alpha, beta, sigma_L, sigma_R, p, boundary_type, SAT_type, "Exact", BC, MMS_fcn, check_BC, SBP_type, transform, slv_eqn);
            error_L2_refine(i) = error_L2_struct.(fieldName_M); % use to be error_L2_refine_struct.(fieldName_M).(fieldName_elem)
            error_Linf_refine(i) = error_Linf_struct.(fieldName_M);

            u_diff_exact(i) = mean(u_diff_struct.(fieldName_M));
            plot_exact_sbp_solns(x, exact, u_refine.(fieldName_M), N, MMS_fcn, cmp_type, M(i),mu, p)
        end
    end

    % Convergence rate: log(error) vs log(h), slope should be positive ~3
    h_vec = 1./M;
    p_fit = polyfit(log(h_vec), log(error_L2_refine), 1);
    convergence_rate = p_fit(1);
    fprintf('Convergence rate: %.4f\n', convergence_rate);
    plot_error(M, error_L2_refine, cmp_type, MMS_fcn, mu, p);  % pass M not h_vec
end