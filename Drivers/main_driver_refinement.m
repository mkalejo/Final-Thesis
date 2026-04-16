function [u_refine_exact, error_refine_exact, convergence_rate_exact, convergence_rate_mms] = main_driver_refinement(grid_refinement, M, x_1, x_N, a, mu, alpha, beta, p, boundary_type, SAT_type, BC, MMS_fcn, cmp_type, check_BC, SBP_type, transform)
%{
Description:
    Calculate the solution for every N number of points specified in
    'grid_refinement'
%}
    u_refine_exact = struct();
    u_refine_mms = struct();
    error_refine_struct_exact = struct();
    error_refine_struct_mms = struct();
    u_diff_struct_exact = struct();
    u_diff_struct_mms = struct();

    error_refine_exact = zeros(size(grid_refinement,1), 1);
    error_refine_mms = zeros(size(grid_refinement,1), 1);

    u_diff_exact = zeros(size(grid_refinement,1), 1);
    x = struct();

    u_diff_mms = zeros(size(grid_refinement,1), 1);
    exact_mms = struct();

    convergence_rate_mms = 0;
    
    for i = 1:size(grid_refinement,1)
        fieldName_N = sprintf('N_%d', i);
        % Currently only coded for one element
        fieldName_elem = sprintf('elem_%d', 1);

        % Exact 
        [u_refine_exact.(fieldName_N), error_refine_struct_exact.(fieldName_N), u_diff_struct_exact.(fieldName_N), exact, x] = main_driver(grid_refinement(i), M, x_1, x_N, a, mu, alpha, beta, p, boundary_type, SAT_type, "Exact", BC, MMS_fcn, check_BC, SBP_type, transform);
        error_refine_exact(i) = error_refine_struct_exact.(fieldName_N).(fieldName_elem);
        
        u_diff_exact(i) = mean(u_diff_struct_exact.(fieldName_N).(fieldName_elem));

        % MMS
        if cmp_type == "MMS"
            [u_refine_mms.(fieldName_N), error_refine_struct_mms.(fieldName_N), u_diff_struct_mms.(fieldName_N), exact_mms, x] = main_driver(grid_refinement(i), M, x_1, x_N, a, mu, alpha, beta, p, boundary_type, SAT_type, "MMS", BC, MMS_fcn, check_BC, SBP_type, transform);
            error_refine_mms(i) = error_refine_struct_mms.(fieldName_N).(fieldName_elem);
            u_diff_mms(i) = mean(u_diff_struct_mms.(fieldName_N).(fieldName_elem));
            plot_exact_sbp_solns(x.(fieldName_elem), exact_mms.(fieldName_elem),u_refine_mms.(fieldName_N).(fieldName_elem),grid_refinement(i), MMS_fcn, cmp_type,M)
        else
            plot_exact_sbp_solns(x.(fieldName_elem), exact.(fieldName_elem), u_refine_exact.(fieldName_N).(fieldName_elem), grid_refinement(i), MMS_fcn, cmp_type,M)
        end
    end

    p_exact = polyfit(log(grid_refinement), log(error_refine_exact),1);
    convergence_rate_exact = p_exact(1);

    if cmp_type == "MMS"
        p_mms = polyfit(log(grid_refinement), log(error_refine_mms),1);
        convergence_rate_mms = p_mms(1);
    end
    
    plot_error(grid_refinement,error_refine_exact,error_refine_mms, cmp_type)
end