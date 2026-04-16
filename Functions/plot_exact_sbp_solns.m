function [] = plot_exact_sbp_solns(x, exact, approx, grid_refinement, MMS_fcn, cmp_type,M, mu, p)
%{
Description:
     Plots the exact vs approximated solution using SBP. Approximated solution can either be for MMS or no forcing term    
%}
    if MMS_fcn == "Asymptotic"
%             [xs, idx] = sort(x);
%             fs = exact(idx);
    
            % Find where the jump across the asymptote occurs
%             [~, k] = min(abs(xs - 1));
            
            % Force a break in the line
%             fs(k) = NaN;
            figure 
            plot(x, exact, x, approx, 'LineWidth', 1.5) 
            legend("Exact Solution", "SBP Solution")
%             plot(x, approx) 
%             legend("SBP Solution")
            xlabel("X")
            ylabel("Y")
%             ylim([-100,100])
            title("Exact vs SBP Solution Using MMS for N = "+grid_refinement+", M = " +M+" For a "+MMS_fcn+" Function, \mu = "+mu+", p = "+p)
            grid on
    else
            figure 
            plot(x, exact, x, approx, 'LineWidth', 1.5) 
            legend("Exact Solution", "SBP Solution")
%             plot(x, exact, x, approx) 
%             legend("SBP Solution")
            xlabel("X")
            ylabel("Y")
            if cmp_type == "MMS"
                title("Exact vs Aproximate Solution Using MMS for N = "+grid_refinement+", M = " +M+ " For a "+MMS_fcn+" Function, \mu = "+mu+", p = "+p)
            else
                title("Exact vs Aproximate Solution for N = "+grid_refinement+", M = " +M+", \mu = "+mu+", p = "+p)
            end
            grid on
    end
end