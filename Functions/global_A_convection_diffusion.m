function [A_global, f_global, H_x_global] = global_A_convection_diffusion(Hx, Dx, rL, rR, a, mu, alpha, beta, tau, sigma_L, sigma_R, BC, N, M, cmp_type, forcing, MMS_fcn)
%{
Description:
    Assembles the global matrix, A, using the H_x, D_x, r_L and r_R vectors 
    of each element using the semidiscrete form for the
    convection-diffusion equation. Refer to equation 4.70, 4.76 and 4.77.
    The inputs sigma are predetermined using the Baumen-Oden interface
    conditions. 

    The blocks of matrix A are solved per element row-wise, where each 
    block consists of N number of rows. Each row block consists of 
    tri-block columns, representing the current element and its neighbours; 
    In total, this consists of N*3 number of columns, where each block has 
    N number of columns. 

    Let i = 1:M, then it follows that:
    The (i-1) block consists of the coefficients multiplied by u_(i-1).
    The i block consists of the coefficients multiplied by u_i.
    The (i+1) block consists of the coefficients multiplied by u_(i+1).

    Therfore A is N*M x N*M. 
%}
    A_global = zeros(N*M,N*M);

    H_x_global = zeros(N*M,N*M);
    
    f_global = zeros(N*M,1);

    %     sigma_R = [0; -1; -mu/(H_x.elem_1(end,end))]; 
%     sigma_L = [a; 1; -mu/(H_x.elem_1(1,1))];

%     [sigma_L,sigma_R] = check_baumen_oden(sigma_L, sigma_R, a, mu);

    for i = 1:M
        fieldName = sprintf('elem_%d', i);

        % Initialize indices 
        row_i_1 = N*(i-1)+1;
        row_i_end = N*i;

        blk1_i_1 = N*(i-2)+1;
        blk1_i_end = N*(i-1);
        
        blk2_i_1 = N*(i-1)+1;
        blk2_i_end = N*i;

        blk3_i_1 = N*i+1;
        blk3_i_end = N*(i+1);

        % Initialize variables 
%         [sigma_L,sigma_R] = check_baumen_oden(sigma_L, sigma_R, a, mu);

        inv_Hx = inv(Hx.(fieldName));

        wL = sigma_L(1)*Hx.(fieldName)\rL.(fieldName);
        yL = sigma_L(2)*Hx.(fieldName)\rL.(fieldName);
        zL = sigma_L(3)*Hx.(fieldName)\(Dx.(fieldName)'*rL.(fieldName));

        wR = sigma_R(1)*Hx.(fieldName)\rR.(fieldName);
        yR = sigma_R(2)*Hx.(fieldName)\rR.(fieldName);
        zR = sigma_R(3)*Hx.(fieldName)\(Dx.(fieldName)'*rR.(fieldName));

        % Creating global H
        H_x_global(row_i_1:row_i_end, blk2_i_1:blk2_i_end) = Hx.(fieldName);

        if i == 1 % Left-most element
            sL = tau(1)*Hx.(fieldName)\rL.(fieldName)*(alpha(1)*rL.(fieldName)'+beta(1)*rL.(fieldName)'*Dx.(fieldName));
            % No Block (i-1)
            % Block i
            A_global(row_i_1:row_i_end, blk2_i_1:blk2_i_end) = a*Dx.(fieldName) - mu*Dx.(fieldName)*Dx.(fieldName) ...
                                                             - wR*rR.(fieldName)' ...
                                                             - yR*(rR.(fieldName)'*Dx.(fieldName))...
                                                             - zR*rR.(fieldName)' ...
                                                             - sL;
            % Block (i+1)
            A_global(row_i_1:row_i_end, blk3_i_1:blk3_i_end) = (wR*rL.(fieldName)'...
                                                               +yR*rL.(fieldName)'*Dx.(fieldName) ...
                                                               +zR*rL.(fieldName)');
            if cmp_type == "MMS"
                f_global(row_i_1:row_i_end,1) = forcing.(fieldName) - tau(1)  *Hx.(fieldName)\(rL.(fieldName) * BC(1));
            elseif cmp_type == "Exact"
                f_global(row_i_1:row_i_end,1) = -tau(1)*Hx.(fieldName)\(rL.(fieldName)* BC(1));
            end

        elseif i == M % Right-most element
            sR = tau(2)*Hx.(fieldName)\rR.(fieldName)*(alpha(2)*rR.(fieldName)'+beta(2)*rR.(fieldName)'*Dx.(fieldName));

            % Block (i-1)
            A_global(row_i_1:row_i_end, blk1_i_1:blk1_i_end) = (wL*rR.(fieldName)'...
                                                               +yL*rR.(fieldName)'*Dx.(fieldName) ...
                                                               +zL*rR.(fieldName)');
    
            % Block i
%             if MMS_fcn ~= "Asymptotic"
                A_global(row_i_1:row_i_end, blk2_i_1:blk2_i_end) = a*Dx.(fieldName) - mu*Dx.(fieldName)*Dx.(fieldName) ...
                                                                 - wL*rL.(fieldName)' ...
                                                                 - yL*rL.(fieldName)'*Dx.(fieldName) ...
                                                                 - zL*rL.(fieldName)' ...
                                                                 - sR;
%             else % Don't enforce a right boundary term
%                 A_global(row_i_1:row_i_end, blk2_i_1:blk2_i_end) = a*Dx.(fieldName) - mu*Dx.(fieldName)*Dx.(fieldName) ...
%                                                                  - wL*rL.(fieldName)' ...
%                                                                  - yL*rL.(fieldName)'*Dx.(fieldName) ...
%                                                                  - zL*rL.(fieldName)';
%             end
    
            % No Block (i+1)

            if cmp_type == "MMS" 
%                 if MMS_fcn == "Asymptotic" % Don't enforce a right boundary term
%                     f_global(row_i_1:row_i_end,1) = forcing.(fieldName);
%                 else
                    f_global(row_i_1:row_i_end,1) = forcing.(fieldName) - tau(end) * Hx.(fieldName)\(rR.(fieldName) * BC(end));
%                 end
            elseif cmp_type == "Exact"
                f_global(row_i_1:row_i_end,1) = -tau(end) * Hx.(fieldName) \ (rR.(fieldName) * BC(end));
            end
        
        else % Middle elements 
            % Block (i-1)

            A_global(row_i_1:row_i_end, blk1_i_1:blk1_i_end) = (wL*rR.(fieldName)'...
                                                               +yL*rR.(fieldName)'*Dx.(fieldName) ...
                                                               +zL*rR.(fieldName)');
    
            % Block i
            A_global(row_i_1:row_i_end, blk2_i_1:blk2_i_end) = a*Dx.(fieldName) - mu*Dx.(fieldName)*Dx.(fieldName) ...
                                                             - (wL*rL.(fieldName)'+ wR*rR.(fieldName)') ...
                                                             - (yL*rL.(fieldName)'*Dx.(fieldName)+ yR*rR.(fieldName)'*Dx.(fieldName)) ...
                                                             - (zL*rL.(fieldName)'+ zR*rR.(fieldName)');
    
            % Block (i+1)
            A_global(row_i_1:row_i_end, blk3_i_1:blk3_i_end) = (wR*rL.(fieldName)'...
                                                               +yR*rL.(fieldName)'*Dx.(fieldName) ...
                                                               +zR*rL.(fieldName)');

            if cmp_type == "MMS"
                if i == M/2 && MMS_fcn == "Triangular Cusp"
                    f_global(row_i_1:row_i_end,1) = forcing.(fieldName)+2*yR;
                elseif i == (M/2+1) && MMS_fcn == "Triangular Cusp"
                    f_global(row_i_1:row_i_end,1) = forcing.(fieldName)-2*y_L;
                else
                    f_global(row_i_1:row_i_end,1) = forcing.(fieldName);
                end
            elseif cmp_type == "Exact"
%                 if i == M/2
%                     i
%                     f_global(row_i_1:row_i_end,1) = +2*yR;
%                 elseif i == (M/2+1)
%                     i
%                     f_global(row_i_1:row_i_end,1) = +2*yL;
%                 else
                    f_global(row_i_1:row_i_end,1) = zeros(N,1);  
%                 end
            end
        end
    end
%     fprintf('M=%d: cond(A)=%.2e, h=%.4f\n', M, cond(A_global), 1/M)
end