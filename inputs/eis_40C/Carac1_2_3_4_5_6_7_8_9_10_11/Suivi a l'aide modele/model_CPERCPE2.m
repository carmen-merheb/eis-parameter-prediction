function T=model_CPERCPE(filename)
[ W,Z ] = resultats_experimentaux_ghossein3(filename);
X=W./(2*pi);
X_original=X; % frequecy
Y=Z; % Complex impedance
Rs=real(Y(1));
f_start=X(1);
%% BF
    pente_BF=(-imag(Y(end))-(-imag(Y(end-1))))/(real(Y(end))-real(Y(end-1)));
    gamma=atan(1/pente_BF)/(pi/2);
    C2=-1/(imag(Y(end))*(2*pi*X(end))^(1-gamma));
Z2=1./((j.*W).^(1-gamma).*C2);


Z_temp=Z-(Rs+Z2);


% asymptote basse freq
a=polyfit(real(Y(end-1:end)),-imag(Y(end-1:end)),1);
R1_2=-a(2)/(a(1))-Rs;% ax+b=y.
%HF
R1=real(Z_temp(end));

Diff_R1=real(Z_temp)-(R1/2);
index=find(Diff_R1>0);
c=polyfit(X(index-1:index),real(Z_temp(index(1)-1:index(1))),1);
f1=(R1/2-c(2))/c(1);
d=polyfit(X(index-1:index),-imag(Z_temp(index(1)-1:index(1))),1);
imag_max=d(1)*f1+d(2);


syms x
assume(x<1 & x>0)
alpha1=solve(R1/2*sin(x*pi/2)-imag_max*cos(x*pi/2)==imag_max,x);
gamma1=double(1-alpha1);
C1=(1/(2*pi*R1^(1/(1-gamma1))*f1))^(1-gamma1);
%% Optimisation
x0=[C1 gamma1 C2];

LB=[ 0 0 0 ]; % Lower Bounds
UB=[ 3500 1 3500 ]; % Upper Bounds
[x fval]= fminsearchbnd(@(p)cost2(p,Rs,R1,Z,W,gamma),x0,LB,UB,optimset('MaxFunEvals',100000,'MaxIter',100000));

Y_model=double(Rs+R1./(1+R1.*x(1).*(W*j).^(1-x(2))))+1./(x(3).*(j.*W).^(1-gamma));

% figure        
%                 plot(real(Y),-imag(Y),'+K','linewidth',2,'MarkerSize',6);
%                       hold on
%                 plot(real(Y_model),-imag(Y_model),'or','linewidth',2,'MarkerSize',6)
%                
%                grid on
%             set(gca,'GridLineStyle','-','LineWidth',1)
%             set(gca,'FontSize',16)
%             xlabel('Real (Ohm)','fontsize',16);
%             ylabel('-Imag (Ohm)','fontsize',16);
%             title(['RCPE CPE ' filename]);
%             legend('Mesures','Modèle CPE')
 [row col]=size(Y);           
 error_real=sum(abs(real(Y)-real(Y_model))./real(Y))/col*100;
C=-1./((imag(Y).*W));
Cmodel=-1./((imag(Y_model).*W));
 error_C=sum(abs(C-Cmodel)./C)/col*100;

 T=[f_start Rs R1 x(1) x(2) x(3) gamma error_real error_C];
end