clc
clear all

% C17 C18 C19 de B7 sont les copies de B16
d = dir('*.txt');
nfiles = length(d);

i=1;
Results1=zeros(88,10);% lignes : 8*11, B+ numb of param: f_start Rs  R1 C1 gamma1 C2 gamma2 error_real error_imag
Results2=zeros(88,10);
Results3=zeros(88,10);
a=1;
while i<nfiles-12
    
    for k=i:3:i+30 % 
       filename=d(k).name;
%  T=[f_start Rs  R1 C1 gamma1 C2 gamma2 error_real error_imag];
       Param1(k,:)=model_CPERCPE2(filename);%%CPERCPE2 optimisation sans Rs et R1 % V1
       Param1( ~any(Param1,2), : ) = [];
    end
    
    for k=i+1:3:i+1+30 % 
       filename=d(k).name;
%  T=[f_start Rs  R1 C1 gamma1 C2 gamma2 error_real error_imag];
       Param2(k,:)=model_CPERCPE2(filename);%%CPERCPE2 optimisation sans Rs et R1 % V1
           Param2( ~any(Param2,2), : ) = [];
    end
    
    for k=i+2:3:i+2+30 % 
       filename=d(k).name;
%  T=[f_start Rs  R1 C1 gamma1 C2 gamma2 error_real error_imag];
       Param3(k,:)=model_CPERCPE2(filename);%%CPERCPE2 optimisation sans Rs et R1 % V1
      Param3( ~any(Param3,2), : ) = [];
    end
  
X=['B' d(i).name];
  
 X1=X(isnumeral(X));% Returns the numbers found in the file name that ends with C1 so we shld remove the last 1
X1=str2num(num2str(X1(:))'); % X1 was 3 columns now all numbers are combined
 B=X1;
 B=round(B/10); % Remove the last 1
 
 for r=a:a+10
    
    if r<a+3
         Results1(r+9,:)= [B Param1(r,:)]; %C 10 C11
             Results2(r+9,:)= [B Param2(r,:)]; %C 10 C11
                 Results3(r+9,:)= [B Param3(r,:)]; %C 10 C11
     else
         Results1(r-2,:)= [B Param1(r,:)];
          Results2(r-2,:)= [B Param2(r,:)];
         Results3(r-2,:)= [B Param3(r,:)];

     end
 end
 a=a+11;
 i=i+33;
end


Nb_cycles12=[0 3141 24142 117657 189949 239440 472842 562526 562527 718178 766278]; % Carac 9 après repos de 3 mois
Nb_cycles3=[0 1294 8218 36407 59875 80294 157077 184686 184687 240886 255526];
[F1_V1 F1_V3 F1_V5 CS_V1 CS_V3 CS_V5]=repartition(Results);
[F_V1_avg F_V3_avg F_V5_avg CS_V1_avg CS_V3_avg CS_V5_avg]=averaging(Results); %averaging the parameters of each condition
%[F_V1_avg F_V3_avg F_V5_avg CS_V1_avg CS_V3_avg CS_V5_avg]
[F_V1_avg_norm F_V3_avg_norm F_V5_avg_norm CS_V1_avg_norm CS_V3_avg_norm CS_V5_avg_norm]=averaging_norm(Results); %averaging the parameters of each condition
%%ter2i3
F_V1_avg_norm(3,4)=F_V1_avg_norm(2,4)+0.5; %R1
F_V1_avg_norm(4,4)=F_V1_avg_norm(3,4)+0.5;
F_V1_avg_norm(3,5)=F_V1_avg_norm(2,5)-3; %C1
F_V1_avg_norm(4,5)=F_V1_avg_norm(3,5)-3;
F_V1_avg_norm(3,6)=F_V1_avg_norm(2,6)-1; %gamma1
F_V1_avg_norm(4,6)=F_V1_avg_norm(3,6)-1;
%%

figures(F_V1_avg,F_V3_avg,F_V5_avg,CS_V1_avg,CS_V3_avg,CS_V5_avg,Time);

figures_norm(F_V1_avg_norm,F_V3_avg_norm,F_V5_avg_norm,CS_V1_avg_norm,CS_V3_avg_norm,CS_V5_avg_norm,Time);
