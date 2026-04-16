function [sigma_L,sigma_R] = check_baumen_oden(sigma_L, sigma_R, a, mu)
%{
Description:
    Check if the Baumen-Oden interface SAT conditions are satisfied in
    order to guarantee that the semidiscrete form is stable and conserved.
%}

    if sigma_R(1)> a/2 && sigma_L(1) ~= (sigma_R(1)-a)
        sigma_R(1) = a/2;
        sigma_L(1) = (sigma_R(1) -a);
        fprintf("Chosen sigma_L(1) or sigma_L(1) does not satisfy ..." + ...
            "stability. Corrected to sigma_R(1) = %d"+sigma_R(1)+ " and ..." + ...
            "sigma_L(1) = %d"+sigma_L(1));
    end

    if (mu+sigma_R(2) + sigma_R(3)) ~= 0 || (-mu+sigma_L(2) + sigma_L(3)) ~= 0 ...
        || (-sigma_R(3)-sigma_L(2)) ~= 0 || (-sigma_R(2)-sigma_L(3)) ~= 0 ...
        || (sigma_R(2)-sigma_L(2)) ~= -mu
        sigma_R(2) = 1;
        sigma_R(3) = -(mu+sigma_R(2));
        sigma_L(2) = -sigma_R(3);
        sigma_L(3) = -sigma_R(2);

        fprintf("Chosen sigma_L(2:3) or sigma_L(2:3) does not satisfy" + ...
            "stability. Corrected to sigma_R(2) = %d" + "sigma_R(2)"+ ", sigma_R(3) =  %d" + ...
            +sigma_R(3) + ", sigma_L(2) = %d"+sigma_L(2)+", sigma_L(3) = %d"+sigma_L(3));
    end
end