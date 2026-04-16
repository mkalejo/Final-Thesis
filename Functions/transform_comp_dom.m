function [D_x,H_x,x1,xN, x_interior, x_elem, h_elem] = transform_comp_dom(x1_end_pnt, xN_end_pnt, xi_1, xi_N, xi, D_xi, H_xi, N, M,rL,rR)
%{
Description:
    Transforms computational domain. 

    Dx = dxi/dx * df/dxi
       = (xi_R - xi_L)/(x_R-x_L)*D_xi
%}

    h_elem = (xN_end_pnt-x1_end_pnt)/M;
%     pts_per_elem = N + 2; % [Left Bound, N internal nodes, Right Bound]
%     x_all = zeros(N * pts_per_elem, 1);
    x_interior = zeros(M*N,1);

    x_elem = struct();

    for i = 1:M
        fieldName = sprintf('elem_%d', i);

        % Initialize element end points
        x1.(fieldName) = x1_end_pnt + (i-1)*h_elem; 
        xN.(fieldName) = x1_end_pnt + i*h_elem;


        % x points in each element 
        x_elem.(fieldName) = xi.(fieldName)*(xN.(fieldName)-x1.(fieldName))/(xi_N-xi_1) ...
                           +(xi_N*x1.(fieldName)-xi_1*xN.(fieldName))/(xi_N-xi_1);

%         idx_start_all = (i-1) * pts_per_elem + 1;
%         idx_end_all   = i * pts_per_elem;
%         x_all(idx_start_all:idx_end_all) = [x1(i); xi_physical; xN(i)];

        idx_start_interior = (i-1) * N +1;
        idx_end_interior = i*N;

        % All x points in one vector
        x_interior(idx_start_interior:idx_end_interior) = x_elem.(fieldName);

        dxi_dx.(fieldName) = (xi_N - xi_1)/(xN.(fieldName)-x1.(fieldName));
        dx_dxi.(fieldName) = (xN.(fieldName)-x1.(fieldName))/(xi_N - xi_1);
    
        D_x.(fieldName) = dxi_dx.(fieldName)*D_xi.(fieldName);
    
        H_x.(fieldName) = dx_dxi.(fieldName) * H_xi.(fieldName);

    end
end