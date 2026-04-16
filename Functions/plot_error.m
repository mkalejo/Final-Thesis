function [] = plot_error(M, error_refine_approx, cmp_type, MMS_fcn, mu, p)
    figure
    if cmp_type == "MMS"
            loglog(M, error_refine_approx, '*-', 'LineWidth', 1.5)
            title(['L2 Error (H-norm) for ', char(MMS_fcn), ' Function, \mu = ', num2str(mu), ', p = ', num2str(p)])
            legend("MMS Error")
    else
            loglog(M, error_refine_approx, '*-', 'LineWidth', 1.5)
            title("L2 Error (H-norm) Compared Against Exact Solution")
    end
        set(gca, 'XDir', 'normal');
        xlabel("Number of Elements, M")
        ylabel("Solution Error")
        grid on
        grid minor % Essential for seeing the log-scale decades
end