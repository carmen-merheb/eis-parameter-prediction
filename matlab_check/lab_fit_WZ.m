function T = lab_fit_WZ(W, Z)
% The body of the laboratory's model_CPERCPE2.m, unchanged, taking the angular frequencies W and the complex
% impedance Z (capacitive part, high to low frequency) instead of a file name.
% Output: [f_start Rs R1 Q1 gamma1 Q2 gamma2]
X = W./(2*pi); Y = Z;
Rs = real(Y(1)); f_start = X(1);
pente_BF = (-imag(Y(end))-(-imag(Y(end-1))))/(real(Y(end))-real(Y(end-1)));
gamma = atan(1/pente_BF)/(pi/2);
C2 = -1/(imag(Y(end))*(2*pi*X(end))^(1-gamma));
Z2 = 1./((1j.*W).^(1-gamma).*C2);
Z_temp = Z-(Rs+Z2);
R1 = real(Z_temp(end));
Diff_R1 = real(Z_temp)-(R1/2);
index = find(Diff_R1>0);
c = polyfit(X(index-1:index), real(Z_temp(index(1)-1:index(1))), 1);
f1 = (R1/2-c(2))/c(1);
d = polyfit(X(index-1:index), -imag(Z_temp(index(1)-1:index(1))), 1);
imag_max = d(1)*f1+d(2);
syms x
assume(x<1 & x>0)
alpha1 = solve(R1/2*sin(x*pi/2)-imag_max*cos(x*pi/2)==imag_max, x);
gamma1 = double(1-alpha1);
C1 = (1/(2*pi*R1^(1/(1-gamma1))*f1))^(1-gamma1);
x0 = [C1 gamma1 C2];
[x, ~] = fminsearchbnd(@(p)cost2(p,Rs,R1,Z,W,gamma), x0, [0 0 0], [3500 1 3500], optimset('MaxFunEvals',100000,'MaxIter',100000));
T = [f_start Rs R1 x(1) x(2) x(3) gamma];
end
