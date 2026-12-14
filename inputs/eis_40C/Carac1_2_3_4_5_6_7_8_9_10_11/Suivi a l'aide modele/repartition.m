function [F_V1 F_V3 F_V5 CS_V1 CS_V3 CS_V5]=figures(Results)
%% Reorder the matrix
%  T=[B f_start Rs  R1 C1 gamma1 C2 gamma2 error_real error_imag];

[values order] = sort(Results(:,1));
Results1= Results(order,:); % The final matrix

F_V1=Results1(1:48,:);
F_V3=Results1(49:96,:);
F_V5=Results1(97:144,:);
CS_V1=Results1(145:160,:);
CS_V3=Results1(161:192,:);
CS_V5=Results1(193:224,:);
end