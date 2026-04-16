function [D,e1, eN,Q,H] = CSBP_operators_p_1(N, M, xi_1, xi_N)

%{
Description:
    Initializes the SBP Operators for each element/sub-domain.

Inputs:
    N = A vector containing the number of nodes in each sub-domain/element
    M = Number of sub-domains/elements to consider
    xi_1 = A vector, containing the starting node of each sub-domain
    xi_N = A vector, containing the end node of each sub-domain
    a = Wave Speed

Output:
    A = A structure, containing the A matrix for all elements
    e1 = A structure, containing the e1 vector for all elements
    eN = A structure, containing the eN vector for all elements
    Q = A structure, containing the Q matrix for all elements
    H = A structure, containing the H matrix for all elements
%}
    % Initializing Structures
    D = struct();
    e1 = struct();
    eN = struct();
    Q = struct();
    H = struct();

    % Creating SBP Operators for each element
    for i = 1:M
        fieldName = sprintf('elem_%d', i);
        
        h = (xi_N(i)-xi_1(i))/(N(i)-1);
    
        e1.(fieldName) = zeros(N(i),1);
        eN.(fieldName) = e1.(fieldName);
        e1.(fieldName)(1,1) = 1;
        eN.(fieldName)(N(i),1) = 1;
    
        Q.(fieldName) = zeros(N(i),N(i));
        Q.(fieldName)(1,1) = -1/2;
        Q.(fieldName)(1,2) = 1/2;
        Q.(fieldName)(N(i), N(i)-1) = -1/2;
        Q.(fieldName)(N(i),N(i)) = 1/2;
    
        for j = 2:N(i)-1
            Q.(fieldName)(j,j-1) = -1/2;
            Q.(fieldName)(j,j+1) = 1/2;
        end
    
        H.(fieldName) = eye(N(i)); %Multiply with deltax
        H.(fieldName)(1,1) = 1/2;
        H.(fieldName)(N(i),N(i)) = 1/2;
    
        H.(fieldName) = h*H.(fieldName);
    
        D.(fieldName) = H.(fieldName)\(Q.(fieldName));
        constant = D.(fieldName)*ones(N,1);
    end
end