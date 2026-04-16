function [x, x_all, x1, xN, h_nodes, h_elem] = uniform_1D_x_axis(N, M, x1_end_pnt, xN_end_pnt)

%{
Description:
    Discretizes each !D subdomain, where each sub-domain are of arbitrary
    length.

    Assumes uniform spacing

Inputs:
    N = A vector containing the number of nodes in each sub-domain/element
    M = Number of sub-domains/elements to consider
    x_1 = A vector, containing the starting node of each sub-domain
    x_N = A vector, containing the end node of each sub-domain 

Output:
    x = A structure containing all the discretize elements. Is a
    structures since each element may not neccesarily have the same length.
    Where each field name is an element, where it is a assigned a vector
    of arbitrary size defined by x_1 and x_N for the corresponding
    sub-domain
%}

    % Initializing structure
    x = struct();
    x1 = struct();
    xN = struct();
    h_nodes = struct();
    x_all = zeros((N-1)*M+1, 1);
    
    for i = 1:M
        fieldName = sprintf('elem_%d', i);
        % Spacing between each element 
        h_elem = (xN_end_pnt-x1_end_pnt)/M;

        % Initialize left and right end points for each element
        x1.(fieldName) = x1_end_pnt + (i-1)*h_elem; 
        xN.(fieldName) = x1_end_pnt + i*h_elem;

        % Spacing between nodes of each element 
        h_nodes = (xN.(fieldName)-x1.(fieldName))/(N-1);

        x.(fieldName) = (x1.(fieldName):h_nodes:xN.(fieldName))';

        x_all((i-1)*N+1 : i*N) = x.(fieldName);
    end
end