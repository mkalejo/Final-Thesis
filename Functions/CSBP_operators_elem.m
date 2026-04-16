function [D,e1, eN,Q,H,check] = CSBP_operators_elem(N, M, h_nodes, p)

%{
Description:
    Initializes the SBP Operators for each element/sub-domain.

Inputs:
    N = A vector containing the number of nodes in each sub-domain/element
    M = Number of sub-domains/elements to consider
    xi_1 = A vector, containing the starting node of each sub-domain
    xi_N = A vector, containing the end node of each sub-domain
    a = Wave Speed
    p = Order of accuracy 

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

    boundary_pnts = 2*p;
    interior_pnts = 2*p+1;

    % Initialize coeff table 
    coeff = load(sprintf('p_%d.mat', p));

    % Creating SBP Operators for each element
    for i = 1:M
        fieldName = sprintf('elem_%d', i);
    
        e1.(fieldName) = zeros(N,1);
        eN.(fieldName) = e1.(fieldName);
        e1.(fieldName)(1,1) = 1;
        eN.(fieldName)(N,1) = 1;

        % Matrix H corresponds to the composite trapezoidal Quadrature Rule
        % The first 2p diagonal entries are subbed in
        H.(fieldName) = eye(N);
        H.(fieldName)([1:boundary_pnts, (N-boundary_pnts+1):N], [1:boundary_pnts, (N-boundary_pnts+1):N]) ...
            = diag(coeff.H_diag);

        H.(fieldName) = h_nodes*H.(fieldName);

        % Matrix Q
        % Filling Boundary Values 
        for j = 1:boundary_pnts
            Q.(fieldName)(j,1:length(coeff.Q_left{j})) = coeff.Q_left{j}; % Left boundary 
            Q.(fieldName)(N+1-j,(N-length(coeff.Q_right{j})+1):N) = coeff.Q_right{j}; % Right boundary 
        end
        % Filling Interior
        for j = interior_pnts:N-interior_pnts+1
            Q.(fieldName)(j,(j-p):(j+p)) ...
                = coeff.Q_int;
        end
        D.(fieldName) = (H.(fieldName)\(Q.(fieldName)));

        % Check if D*1 = 0 (derivative of a constant fc'n = zero)
        check = D.(fieldName)*ones(N,1);
    end
end