function [xi] = non_uniform_LG_x_axis(p, M)
%{
Description:
    Solves the roots of the classic Legrendre poly to obtain point on the
    computational domain, xi. Where xi excludes the endpoints, alpha_xi and
    beta_xi.

    For now the xi values are hardcoded. 
%}
    for i = 1:M
        fieldName = sprintf('elem_%d', i);
        if p == 2
            xi.(fieldName) = [-sqrt(15)/5; 0; sqrt(15)/5];

        elseif p == 3
            a = sqrt(3/7 + 2/7*sqrt(6/5));
            b = sqrt(3/7 - 2/7*sqrt(6/5));
            
            xi.(fieldName) = [-a; -b; b; a];     
        
        elseif p == 4
            xi.(fieldName) = [-0.9061798459; -0.5384693101; 0.0000000000; 0.5384693101; 0.9061798459];
        end
    end
end