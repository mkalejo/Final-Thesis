function [u, A_global, f_global, H_x_global] = solve_linear_convection(N, M, a, BC, Hx, Dx, rL, rR, forcing)
%{
Description:
    Solves the SS linear convection equation.

Inputs:
    N = A vector containing the number of nodes in each sub-domain/element
    M = Number of elements to consider
    x_1 = A vector, containing the starting node of each sub-domain
    x_N = A vector, containing the end node of each sub-domain
    SAT_type = Upwind or Symmetric; Only handles upwind for now
%}

    A_global = zeros(N*M,N*M);

    H_x_global = zeros(N*M,N*M);
    
    f_global = zeros(N*M,1);

    for i = 1:M
        fieldName = sprintf('elem_%d', i);

        % Initialize indices 
        row_i_1 = N*(i-1)+1;
        row_i_end = N*i;

        blk1_i_1 = N*(i-2)+1;
        blk1_i_end = N*(i-1);
        
        blk2_i_1 = N*(i-1)+1;
        blk2_i_end = N*i;

        % Creating global H
        H_x_global(row_i_1:row_i_end, blk2_i_1:blk2_i_end) = Hx.(fieldName);

        if i == 1 % Left-most element
            A_global(row_i_1:row_i_end, blk2_i_1:blk2_i_end) = -a*Dx.(fieldName)-a*Hx.(fieldName)\(rL.(fieldName)*rL.(fieldName)');
        
            f_global(row_i_1:row_i_end,1) = -forcing.(fieldName) - a*Hx.(fieldName)\(rL.(fieldName) * BC(1));
        
        else
            % Block (i-1)
            A_global(row_i_1:row_i_end, blk1_i_1:blk1_i_end) = a*Hx.(fieldName)\(rL.(fieldName)*rR.(fieldName)');
            
            % Block i
            A_global(row_i_1:row_i_end, blk2_i_1:blk2_i_end) = -a*Dx.(fieldName)-a*Hx.(fieldName)\(rL.(fieldName)*rL.(fieldName)');
            
            f_global(row_i_1:row_i_end,1) = -forcing.(fieldName);
        end
    end
    
    u = A_global\f_global;
end