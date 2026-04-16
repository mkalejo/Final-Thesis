% function [error, u_diff] = soln_error(H_global, u_exact,u)
% % Currently only coded for a single element
%     u_diff = abs(u_exact-u);
% %     [max_error, index] = max(u_diff);
%     error = sqrt(u_diff'*H_global*u_diff);
% end

function [error_L2, error_Linf, elem_idx, u_diff] = soln_error(H_global, u_exact, u, p, M, mu, MMS_name, x_global)
    % p: order, M: number of elements, mu: diffusion, MMS_name: string for title
    nodes_per_elem = p + 1;
    u_diff = abs(u_exact - u);
    
    % Basic Error Calcs
    error_L2 = sqrt(u_diff' * H_global * u_diff);
    [error_Linf, max_idx] = max(u_diff);
    elem_idx = ceil(max_idx / nodes_per_elem);
    
    % --- Neighbor Logic ---
    % If max error is in elem 1, neighbor is elem 2. Otherwise, look left.
    if elem_idx == 1
        neighbor_idx = 2;
    else
        neighbor_idx = elem_idx - 1;
    end
    
    % Extract indices for the two elements
    idx_curr = (elem_idx-1)*nodes_per_elem + (1:nodes_per_elem);
    idx_neigh = (neighbor_idx-1)*nodes_per_elem + (1:nodes_per_elem);
    
    % Plotting
    figure; hold on; grid on;
    
    % 1. Plot SBP Solution (Two separate lines)
    p1 = plot(x_global(idx_curr), u(idx_curr), 'r-o', 'LineWidth', 1.5);
    p2 = plot(x_global(idx_neigh), u(idx_neigh), 'b-s', 'LineWidth', 1.5);
    
    % 2. Plot Exact Solution (The 6 points/nodes)
    p3 = plot(x_global(idx_curr), u_exact(idx_curr), 'k--', 'LineWidth', 1);
    plot(x_global(idx_neigh), u_exact(idx_neigh), 'k--', 'LineWidth', 1); % Same handle for legend

    % Calculate the local node (1 to p+1)
    % mod(max_idx-1, nodes_per_elem) gives 0 to p, then we add 1
    local_node_idx = mod(max_idx - 1, nodes_per_elem) + 1;
    
    % Print Statement
    fprintf('--------------------------------------------------\n');
    fprintf('L_inf Error: %e\n', error_Linf);
    fprintf('Location: Element %d, Local Node %d\n', elem_idx, local_node_idx);
    fprintf('--------------------------------------------------\n');
    
    % Formatting
    title_str = sprintf('Local Error Analysis: %s (M=%d, \\mu=%.1e, p=%d)', MMS_name, M, mu, p);
    title(title_str);
    xlabel('x'); ylabel('u(x)');
    legend([p3, p1], 'Exact Solution', 'SBP Solution', 'Location', 'best');
    
    fprintf('L_inf: %e in Elem %d. Plotting Elems %d and %d.\n', ...
            error_Linf, elem_idx, elem_idx, neighbor_idx);
end