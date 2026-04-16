function [D_xi,rL, rR,H_xi] = GSBP_LG_operators_elem(N, M, p, xi)
%{
Description:
    Calculates the LG SBP operators.

    For now these are hard coded
%}
    for i = 1:M
        fieldName = sprintf('elem_%d', i);
        
        if p == 2
            D_xi.(fieldName) = [-sqrt(15)/2  2*sqrt(15)/3 -sqrt(15)/6;...
                                -sqrt(15)/6       0        sqrt(15)/6;...
                                 sqrt(15)/6 -2*sqrt(15)/3  sqrt(15)/2];

            H_xi.(fieldName) = ones(N,N);
            H_xi.(fieldName) = diag([5/9,8/9,5/9]);
    
%             Q_xi.(fieldName) = sqrt(15)*[-5/18  10/27 -5/54;...
%                                          -4/27    0    4/27;...
%                                           5/54 -10/27  5/18];

            rL.(fieldName) = [(sqrt(15)+5)/6; -2/3; (-sqrt(15)+5)/6];
            rR.(fieldName) = [(-sqrt(15)+5)/6; -2/3; (sqrt(15)+5)/6];

        elseif p == 3 % N = 4 Nodes
%             w = ones(N,1);
%             for j = 1:N
%                 for k = 1:N
%                     if k ~= j
%                         w(j) = w(j) / (xi.(fieldName)(j) - xi.(fieldName)(k));
%                     end
%                 end
%             end
%             
%             D_xi.(fieldName) = zeros(N);
%             for k = 1:N
%                 for j = 1:N
%                     if k ~= j
%                         D_xi.(fieldName)(k,j) = w(j) / w(k) / (xi.(fieldName)(k) - xi.(fieldName)(j));
%                     end
%                 end
%                 D_xi.(fieldName)(k,k) = -sum(D_xi.(fieldName)(k,[1:k-1,k+1:N]));
%             end
            % --- Quadrature weights (diagonal of H) ---
            w1 = (18 - sqrt(30)) / 36;
            w2 = (18 + sqrt(30)) / 36;
            
            H_xi.(fieldName) = diag([w1, w2, w2, w1]);
            
            % --- Derivative matrix D (built from Lagrange basis, bary-centric) ---
            xi_vec = xi.(fieldName);
            N = 4;
            
            % Barycentric weights
            bw = ones(N,1);
            for j = 1:N
                for k = 1:N
                    if k ~= j
                        bw(j) = bw(j) / (xi_vec(j) - xi_vec(k));
                    end
                end
            end

            D_mat = zeros(N,N);
            for k = 1:N
                for j = 1:N
                    if k ~= j
                        D_mat(k,j) = (bw(j)/bw(k)) / (xi_vec(k) - xi_vec(j));
                    end
                end
                D_mat(k,k) = -sum(D_mat(k,:));   % row-sum = 0 (constants preserved)
            end
            
            D_xi.(fieldName) = D_mat;
            
            % --- Extrapolation vectors: evaluate each Lagrange basis at x = ±1 ---
            rL_vec = zeros(N,1);
            rR_vec = zeros(N,1);
            for j = 1:N
                % L_j(-1)
                val_L = 1; val_R = 1;
                for k = 1:N
                    if k ~= j
                        val_L = val_L * (-1 - xi_vec(k)) / (xi_vec(j) - xi_vec(k));
                        val_R = val_R * ( 1 - xi_vec(k)) / (xi_vec(j) - xi_vec(k));
                    end
                end
                rL_vec(j) = val_L;
                rR_vec(j) = val_R;
            end
            
            rL.(fieldName) = rL_vec;
            rR.(fieldName) = rR_vec;
            
%             % =========================================================
%             % Verification
%             % =========================================================
%             H = H_xi.(fieldName);
%             D = D_xi.(fieldName);
%             rL_v = rL.(fieldName);
%             rR_v = rR.(fieldName);
%             
%             Q = H * D;
%             B = rR_v * rR_v' - rL_v * rL_v';
%             fprintf('norm(Q + Q'' - B) = %.4e\n', norm(Q + Q' - B, 'fro'));
            % Expected: ~1e-15 (machine precision)
            
        elseif p == 4 % N = 5 Nodes
            H_xi.(fieldName) = diag([0.2369268850, 0.4786286705, 0.5688888889, 0.4786286705, 0.2369268850]);
        
            D_xi.(fieldName) = [ -3.153153153,  4.728728729, -2.509509510,  1.090090090, -0.156156156;
                                 -1.181181181,  0.000000000,  2.057057057, -1.090090090,  0.214214214;
                                  0.452452452, -1.509509510,  0.000000000,  1.509509510, -0.452452452;
                                 -0.214214214,  1.090090090, -2.057057057,  0.000000000,  1.181181181;
                                  0.156156156, -1.090090090,  2.509509510, -4.728728729,  3.153153153 ];

            rL.(fieldName) = [ 1.553414167; -0.963471015;  0.533333333; -0.320432551;  0.197156066];
            rR.(fieldName) = [ 0.197156066; -0.320432551;  0.533333333; -0.963471015;  1.553414167];
        end
    end
end