clc
clear all

d=dir('*.txt');
nfiles = length(d);

V1_C=zeros(8,11); %(8 borniers, 11 caracs);
V3_C=zeros(8,11); %(8 borniers, 11 caracs);
V5_C=zeros(8,11); %(8 borniers, 11 caracs);
V1_R=zeros(8,11); %(8 borniers, 11 caracs);
V3_R=zeros(8,11); %(8 borniers, 11 caracs);
V5_R=zeros(8,11); %(8 borniers, 11 caracs);

for i=1:nfiles
data1{i} =importdata(d(i).name);
end

i=1;
j=0;
k=0;
while i<nfiles-12
  x(k+1)=i;
  k=k+1;
Data10=data1{i}.data; %c10
fmin=min(Data10(:,2))
fmax=max(Data10(:,2))

[row1 col1]=size(Data10);
for ii = 1:row1
         TempCalc(ii) = abs(Data10(ii,4));
end

index_Zero_Im10=find(TempCalc==min(TempCalc));
Frq_Res(10)=Data10(index_Zero_Im10,2)
%BF

factor10=-Data10(:,4).*Data10(:,2);
factor10=factor10*2*pi;
Capacity10=1./factor10;


Data11=data1{i+3}.data; %C11

[row2 col11]=size(Data11);
for ii = 1:row2
         TempCalc(ii) = abs(Data11(ii,4));
end

index_Zero_Im11=find(TempCalc==min(TempCalc));
Frq_Res(11)=Data11(index_Zero_Im11,2)
%BF

factor11=-Data11(:,4).*Data11(:,2);
factor11=factor11*2*pi;
Capacity11=1./factor11;

Data1=data1{i+6}.data; % c1
fmin=min(Data1(:,2))
fmax=max(Data1(:,2))

[row1 col1]=size(Data1);
for ii = 1:row1
         TempCalc(ii) = abs(Data1(ii,4));
end

index_Zero_Im1=find(TempCalc==min(TempCalc));
Frq_Res(1)=Data1(index_Zero_Im1,2)
%BF

factor1=-Data1(:,4).*Data1(:,2);
factor1=factor1*2*pi;
Capacity1=1./factor1;

Data2=data1{i+9}.data; 

[row2 col2]=size(Data2);
for ii = 1:row2
         TempCalc(ii) = abs(Data2(ii,4));
end

index_Zero_Im2=find(TempCalc==min(TempCalc));
Frq_Res(2)=Data2(index_Zero_Im2,2)
%BF

factor2=-Data2(:,4).*Data2(:,2);
factor2=factor2*2*pi;
Capacity2=1./factor2;

Data3=data1{i+12}.data; 
fmin=min(Data3(:,2))
fmax=max(Data3(:,2))

[row3 col3]=size(Data3);
for ii = 1:row3
         TempCalc(ii) = abs(Data3(ii,4));
end

index_Zero_Im3=find(TempCalc==min(TempCalc));
Frq_Res(3)=Data3(index_Zero_Im3,2)
%BF

factor3=-Data3(:,4).*Data3(:,2);
factor3=factor3*2*pi;
Capacity3=1./factor3;

Data4=data1{i+15}.data; 
fmin=min(Data4(:,2))
fmax=max(Data4(:,2))

[row4 col4]=size(Data4);
for ii = 1:row4
         TempCalc(ii) = abs(Data4(ii,4));
end

index_Zero_Im4=find(TempCalc==min(TempCalc));
Frq_Res(4)=Data4(index_Zero_Im4,2)
%BF

factor4=-Data4(:,4).*Data4(:,2);
factor4=factor4*2*pi;
Capacity4=1./factor4;

Data5=data1{i+18}.data; 
fmin=min(Data5(:,2))
fmax=max(Data5(:,2))
[row5 col5]=size(Data5);
for ii = 1:row5
         TempCalc(ii) = abs(Data5(ii,4));
end

index_Zero_Im5=find(TempCalc==min(TempCalc));
Frq_Res(5)=Data5(index_Zero_Im5,2)
%BF

factor5=-Data5(:,4).*Data5(:,2);
factor5=factor5*2*pi;
Capacity5=1./factor5;

for ii = 1:row3
         TempCalc(ii) = abs(Data3(ii,2)-0.1);
end
index_100mhz=find(TempCalc==min(TempCalc));

Data6=data1{i+21}.data; 
fmin=min(Data6(:,2))
fmax=max(Data6(:,2))
[row6 col6]=size(Data6);
for ii = 1:row6
         TempCalc(ii) = abs(Data6(ii,4));
end

index_Zero_Im6=find(TempCalc==min(TempCalc));
Frq_Res(6)=Data6(index_Zero_Im6,2)
%BF

factor6=-Data6(:,4).*Data6(:,2);
factor6=factor6*2*pi;
Capacity6=1./factor6;

for ii = 1:row3
         TempCalc(ii) = abs(Data3(ii,2)-0.1);
end
index_100mhz=find(TempCalc==min(TempCalc));

Data7=data1{i+24}.data; 
fmin=min(Data7(:,2))
fmax=max(Data7(:,2))
[row7 col7]=size(Data7);
for ii = 1:row7
         TempCalc(ii) = abs(Data7(ii,4));
end

index_Zero_Im7=find(TempCalc==min(TempCalc));
Frq_Res(7)=Data7(index_Zero_Im7,2)
%BF

factor7=-Data7(:,4).*Data7(:,2);
factor7=factor7*2*pi;
Capacity7=1./factor7;

Data8=data1{i+27}.data; 
fmin=min(Data8(:,2))
fmax=max(Data8(:,2))
[row8 col8]=size(Data8);
for ii = 1:row8
         TempCalc(ii) = abs(Data8(ii,4));
end

index_Zero_Im8=find(TempCalc==min(TempCalc));
Frq_Res(8)=Data8(index_Zero_Im8,2)
%BF

factor8=-Data8(:,4).*Data8(:,2);
factor8=factor8*2*pi;
Capacity8=1./factor8;

Data9=data1{i+30}.data; 
fmin=min(Data9(:,2))
fmax=max(Data9(:,2))
[row9 col9]=size(Data9);
for ii = 1:row9
         TempCalc(ii) = abs(Data9(ii,4));
end

index_Zero_Im9=find(TempCalc==min(TempCalc));
Frq_Res(9)=Data9(index_Zero_Im9,2)
%BF

factor9=-Data9(:,4).*Data9(:,2);
factor9=factor9*2*pi;
Capacity9=1./factor9;
%Capa à 10 m
Capacity_norm=[Capacity1(end)/Capacity1(end) Capacity2(end)/Capacity1(end) Capacity3(end)/Capacity1(end) Capacity4(end)/Capacity1(end) Capacity5(end)/Capacity1(end) Capacity6(end)/Capacity1(end) Capacity7(end)/Capacity1(end) Capacity8(end)/Capacity1(end) Capacity9(end)/Capacity1(end) Capacity10(end)/Capacity1(end) Capacity11(end)/Capacity1(end)]
Capacity_norm=100*Capacity_norm;

%Capa à 100 m
Capacity_norm_100m=[Capacity1(index_100mhz)/Capacity1(index_100mhz) Capacity2(index_100mhz)/Capacity1(index_100mhz) Capacity3(index_100mhz)/Capacity1(index_100mhz)  Capacity4(index_100mhz)/Capacity1(index_100mhz) Capacity5(index_100mhz)/Capacity1(index_100mhz) Capacity6(index_100mhz)/Capacity1(index_100mhz) Capacity7(index_100mhz)/Capacity1(index_100mhz) Capacity8(index_100mhz)/Capacity1(index_100mhz) Capacity9(index_100mhz)/Capacity1(index_100mhz) Capacity10(index_100mhz)/Capacity1(index_100mhz) Capacity11(index_100mhz)/Capacity1(index_100mhz)]
Capacity_norm_100m=100*Capacity_norm_100m;

% Resistance at the resonant frequency
Resistance_norm=[Data1(index_Zero_Im1,3)/Data1(index_Zero_Im1,3) Data2(index_Zero_Im2,3)/Data1(index_Zero_Im1,3) Data3(index_Zero_Im2,3)/Data1(index_Zero_Im1,3) Data4(index_Zero_Im4,3)/Data1(index_Zero_Im1,3) Data5(index_Zero_Im1,3)/Data1(index_Zero_Im1,3) Data7(index_Zero_Im1,3)/Data1(index_Zero_Im1,3) Data8(index_Zero_Im1,3)/Data1(index_Zero_Im1,3) Data9(index_Zero_Im9,3)/Data1(index_Zero_Im1,3) Data10(index_Zero_Im1,3)/Data1(index_Zero_Im1,3) Data11(index_Zero_Im1,3)/Data1(index_Zero_Im1,3)];
Resistance_norm=100*Resistance_norm;

% Resistance at 100 mHz
Resistance_norm_100mhz=[Data1(index_100mhz,3)/Data1(index_100mhz,3) Data2(index_100mhz,3)/Data1(index_100mhz,3) Data3(index_100mhz,3)/Data1(index_100mhz,3) Data4(index_100mhz,3)/Data1(index_100mhz,3) Data5(index_100mhz,3)/Data1(index_100mhz,3) Data6(index_100mhz,3)/Data1(index_100mhz,3) Data7(index_100mhz,3)/Data1(index_100mhz,3) Data8(index_100mhz,3)/Data1(index_100mhz,3)  Data9(index_100mhz,3)/Data1(index_100mhz,3) Data10(index_100mhz,3)/Data1(index_100mhz,3) Data11(index_100mhz,3)/Data1(index_100mhz,3)];
Resistance_norm_100mhz=100*Resistance_norm_100mhz;
X=['B' d(i).name];

A={ X 'Cap_100m' num2str(Capacity_norm_100m(1)) num2str(Capacity_norm_100m(2)) num2str(Capacity_norm_100m(3)) num2str(Capacity_norm_100m(4)) num2str(Capacity_norm_100m(5)) num2str(Capacity_norm_100m(6)) num2str(Capacity_norm_100m(7)) num2str(Capacity_norm_100m(8)) num2str(Capacity_norm_100m(9)) num2str(Capacity_norm_100m(10)) num2str(Capacity_norm_100m(11));
    ' '  'Res_100m' num2str(Resistance_norm_100mhz(1)) num2str(Resistance_norm_100mhz(2)) num2str(Resistance_norm_100mhz(3)) num2str(Resistance_norm_100mhz(4)) num2str(Resistance_norm_100mhz(5)) num2str(Resistance_norm_100mhz(6)) num2str(Resistance_norm_100mhz(7)) num2str(Resistance_norm_100mhz(8)) num2str(Resistance_norm_100mhz(9)) num2str(Resistance_norm_100mhz(10))  num2str(Resistance_norm_100mhz(11)) ;};
 xlsappend('Aging Results_Cycling_Carac1_2_3_4_5_6_7_8_9_10_11.xlsx',A);

X2=d(i).name;
 X1=X2(isnumeral(X2));% Returns the numbers found in the file name that ends with C1 so we shld remove the last 1
 N=str2num(X1(1)); % Number of the bornier
if j<2
    if j==0;
        V1_C(N,:)=Capacity_norm_100m;
        V1_R(N,:)=Resistance_norm_100mhz;
    else
        V3_C(N,:)=Capacity_norm_100m;
        V3_R(N,:)=Resistance_norm_100mhz;
    end
    i=i+1;
    j=j+1;
else
     V5_C(N,:)=Capacity_norm_100m;
        V5_R(N,:)=Resistance_norm_100mhz;
i=i+34; % 3*11
j=0;
end
end
Nb_cycles12=[0 3141 24142 117657 189949 239440 472842 562526 562527 718178 766278]; % Carac 9 après repos de 3 mois
Nb_cycles3=[0 1294 8218 36407 59875 80294 157077 184686 184687 240886 255526];


for i=1:8
    figure
    plot(Nb_cycles12,V1_C(i,:),'-ob')
    grid on
    set(gca,'GridLineStyle','-','LineWidth',1)
    set(gca,'FontSize',16)
    xlabel('Number of cycles (F1 F2)','fontsize',16);
    ylabel('Normalized Capacity (%)','fontsize',16);
    ax1 = gca; % current axes
    ax1_pos = get(ax1,'Position'); % position of first axes
    ax2 = axes('Position',ax1_pos,...
    'XAxisLocation','top', 'Color','none');
    set(ax2, 'YTick', []) %removes secondary Y axis
        set(gca,'FontSize',16)
        set(ax2, 'XLim', [0 Nb_cycles3(end)])
    title(['B' num2str(i) 'V1'],'fontsize',16);
end


for i=1:8
    figure
    plot(Nb_cycles12,V1_R(i,:),'-ob')
    grid on
    set(gca,'GridLineStyle','-','LineWidth',1)
    set(gca,'FontSize',16)
    xlabel('Number of cycles (F1 F2)','fontsize',16);
    ylabel('Normalized Resistance (%)','fontsize',16);
    ax1 = gca; % current axes
    ax1_pos = get(ax1,'Position'); % position of first axes
    ax2 = axes('Position',ax1_pos,...
    'XAxisLocation','top', 'Color','none');
    set(ax2, 'YTick', []) %removes secondary Y axis
        set(gca,'FontSize',16)
        set(ax2, 'XLim', [0 Nb_cycles3(end)])
    title(['B' num2str(i) 'V1'],'fontsize',16);
end


for i=1:8
    figure
    plot(Nb_cycles12,V3_C(i,:),'-ob')
    grid on
    set(gca,'GridLineStyle','-','LineWidth',1)
    set(gca,'FontSize',16)
    xlabel('Number of cycles (F1 F2)','fontsize',16);
    ylabel('Normalized Capacity (%)','fontsize',16);
    ax1 = gca; % current axes
    ax1_pos = get(ax1,'Position'); % position of first axes
    ax2 = axes('Position',ax1_pos,...
    'XAxisLocation','top', 'Color','none');
    set(ax2, 'YTick', []) %removes secondary Y axis
        set(gca,'FontSize',16)
        set(ax2, 'XLim', [0 Nb_cycles3(end)])
    title(['B' num2str(i) 'V3'],'fontsize',16);
end



for i=1:8
    figure
    plot(Nb_cycles12,V3_R(i,:),'-ob')
    grid on
    set(gca,'GridLineStyle','-','LineWidth',1)
    set(gca,'FontSize',16)
    xlabel('Number of cycles (F1 F2)','fontsize',16);
    ylabel('Normalized Resistance (%)','fontsize',16);
    ax1 = gca; % current axes
    ax1_pos = get(ax1,'Position'); % position of first axes
    ax2 = axes('Position',ax1_pos,...
    'XAxisLocation','top', 'Color','none');
    set(ax2, 'YTick', []) %removes secondary Y axis
        set(gca,'FontSize',16)
        set(ax2, 'XLim', [0 Nb_cycles3(end)])
    title(['B' num2str(i) 'V1'],'fontsize',16);
end


for i=1:8
    figure
    plot(Nb_cycles12,V5_C(i,:),'-ob')
    grid on
    set(gca,'GridLineStyle','-','LineWidth',1)
    set(gca,'FontSize',16)
    xlabel('Number of cycles (F1 F2)','fontsize',16);
    ylabel('Normalized Capacity (%)','fontsize',16);
    ax1 = gca; % current axes
    ax1_pos = get(ax1,'Position'); % position of first axes
    ax2 = axes('Position',ax1_pos,...
    'XAxisLocation','top', 'Color','none');
    set(ax2, 'YTick', []) %removes secondary Y axis
        set(gca,'FontSize',16)
        set(ax2, 'XLim', [0 Nb_cycles3(end)])
    title(['B' num2str(i) 'V5'],'fontsize',16);
end

for i=1:8
    figure
    plot(Nb_cycles12,V5_R(i,:),'-ob')
    grid on
    set(gca,'GridLineStyle','-','LineWidth',1)
    set(gca,'FontSize',16)
    xlabel('Number of cycles (F1 F2)','fontsize',16);
    ylabel('Normalized Resistance (%)','fontsize',16);
    ax1 = gca; % current axes
    ax1_pos = get(ax1,'Position'); % position of first axes
    ax2 = axes('Position',ax1_pos,...
    'XAxisLocation','top', 'Color','none');
    set(ax2, 'YTick', []) %removes secondary Y axis
        set(gca,'FontSize',16)
        set(ax2, 'XLim', [0 Nb_cycles3(end)])
    title(['B' num2str(i) 'V5'],'fontsize',16);
end
