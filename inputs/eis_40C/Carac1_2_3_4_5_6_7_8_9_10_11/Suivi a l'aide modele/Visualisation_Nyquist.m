clc
clear all

d = dir('*.txt');
nfiles = length(d);

i=1;
Results=zeros(224,10);% lignes : 28*16, B+ numb of param: f_start Rs  R1 C1 gamma1 C2 gamma2 error_real error_imag
mycolors=jet(16);
while i<=nfiles-18
     filename=d(i).name;
     [ W,Z ] = resultats_experimentaux_ghossein3(filename);
figure

plot(real(Z),-imag(Z),'linewidth',2,'MarkerSize',6,'color',mycolors(1,:));
           
               
               grid on
            set(gca,'GridLineStyle','-','LineWidth',1)
            set(gca,'FontSize',16)
            xlabel('real(Z)','fontsize',16);
            ylabel('-imag(Z)','fontsize',16);
            title([filename]);
    hold on
    for k=i+1:i+18 % 16 is the number of carac
filename=d(k).name;
     [ W,Z ] = resultats_experimentaux_ghossein3(filename);
     plot(real(Z),-imag(Z),'linewidth',2,'MarkerSize',6,'color',mycolors(k-i,:))
    end
 legend('C1','C2','C3','C4','C5','C6','C7','C8','C9','C10','C11','C12','C13','C14','C15','C16','C17','C18','C19')

 i=i+19;
 end


