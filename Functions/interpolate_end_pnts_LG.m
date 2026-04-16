function [u_all] = interpolate_end_pnts_LG(u_interior,N,M)
%{
Description:
    Interpolates the solution at both end points of each element
%}
    % Initialize
    pts_per_elem = N + 2; % [Left Bound, N internal nodes, Right Bound]

    if p == 2
        t_alpha_xi = [(sqrt(15)+5)/6 -2/3 (-sqrt(15)+5)/6];
        t_beta_xi = [(-sqrt(15)+5)/6 -2/3 (-qrt(15)+5)/6];
    end

    for i = 1:M
        
        idx_start_interior = (i-1) * N +1;
        idx_end_interior = i*N;

        u_1 = t_alpha_xi'*u_interior(idx_start_interior:idx_end_interior);
        u_N = t_beta_xi'*u_interior(idx_start_interior:idx_end_interior);

        idx_start_all = (i-1) * pts_per_elem + 1;
        idx_end_all   = i * pts_per_elem;

        u_all(idx_start_all:idx_end_all) = [u_1; u_interior(idx_start_interior:idx_end_interior); u_N];
    end
end