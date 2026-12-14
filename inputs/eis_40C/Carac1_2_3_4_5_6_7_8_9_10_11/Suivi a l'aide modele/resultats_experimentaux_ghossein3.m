function [ W,Z ] = resultats_experimentaux_ghossein(filename)
%UNTITLED Summary of this function goes here
%   Detailed explanation goes here

T1=importdata(filename);
num=T1.data;
%--------------------------------------------------------------------------
%On coupe à 1.5kHz
% %--------------------------------------------------------------------------
num=num(1:end,1:end);



%%% on ne prend que la partie electrode du spectre
k=0;
Z=num(:,3)+1i*num(:,4);
W=num(:,2)*2*pi; % 2*pi*f     
            
while (-imag(Z(length(Z)-k))>=0)

  W2(k+1)=W(length(Z)-k);
  Z2(k+1)=Z(length(Z)-k);
    k=k+1;
end


W_electrode=W2;
Z_electrode=Z2;
Rmin=min(num(:,2));
W=fliplr(W_electrode);
Z=fliplr(Z_electrode);
%%%% on rééchantillone
%          resampling_factor=1;
%          [ W,Z] = reechantillonnage( W,Z,resampling_factor);

      
end

