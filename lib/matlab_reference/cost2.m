function p = cost(p,Rs,R1,Z,W,gamma)

Zm=sqrt(sum(real(Z(2:end)-Rs-R1./(1+(R1*p(1).*(j.*W(2:end)).^(1-p(2))))-1./(p(3).*(j.*W(2:end)).^(1-gamma))).^2+imag(Z(2:end)-R1./(1+(R1*p(1).*(j.*W(2:end)).^(1-p(2))))-1./(p(3).*(j.*W(2:end)).^(1-gamma))).^2));
% Zm=sum(real(Z(2:end)-Rs-R1./(1+(R1*p(1).*(j.*W(2:end)).^(1-p(2))))+1./(p(3).*(j.*W(2:end)).^(1-gamma))).^2);
% Zm=Rs+R1./(1+(R1*p(1).*(j.*W(2:end)).^(1-p(2))))+1./(p(3).*(j.*W(2:end)).^(1-gamma));
% error=sum((abs(Z(2:end))-abs(Zm)).^2); %module
N=size(Zm);

p=Zm*(1/N(1));
end