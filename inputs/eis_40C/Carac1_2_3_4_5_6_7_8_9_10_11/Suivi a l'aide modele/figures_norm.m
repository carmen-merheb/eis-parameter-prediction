function figures(F_V1_avg,F_V3_avg,F_V5_avg,CS_V1_avg,CS_V3_avg,CS_V5_avg,Time)


%% F_V1
% fstart
figure
plot(Time,F_V1_avg(:,2),'ob','linewidth',3,'MarkerSize',6);  
               grid on
            set(gca,'GridLineStyle','-','LineWidth',1)
            set(gca,'FontSize',16)
            xlabel('Time(h)','fontsize',16);
            ylabel('Frequency (Hz)','fontsize',16);
            title(['f_start F V1']);
            
% RS
figure
subplot(2,2,1);
plot(Time,F_V1_avg(:,3),'ob','linewidth',3,'MarkerSize',6);
           
               
               grid on
            set(gca,'FontSize',16)
            xlabel('Temps de vieillissement (h)','fontsize',16);
            ylabel('R_s (%)','fontsize',16);
 
   % R1
subplot(2,2,2);

plot(Time,F_V1_avg(:,3),'ob','linewidth',3,'MarkerSize',6);
           
               
               grid on
            set(gca,'FontSize',16)
            xlabel('Temps de vieillissement (h)','fontsize',16);
            ylabel('R_1 (%)','fontsize',16);

   % C1
subplot(2,2,3);

plot(Time,F_V1_avg(:,5),'ob','linewidth',3,'MarkerSize',6);
           
               
               grid on
            set(gca,'FontSize',16)
            xlabel('Temps de vieillissement (h)','fontsize',16);
            ylabel('C_1 (%)','fontsize',16);
            
 % gamma1
 subplot(2,2,4);

plot(Time,F_V1_avg(:,6),'ob','linewidth',3,'MarkerSize',6);
           
               
               grid on
            set(gca,'FontSize',16)
            xlabel('Temps de vieillissement (h)','fontsize',16);
            ylabel('\gamma_1 (%)','fontsize',16);
            % C2
figure
subplot(2,2,1);

plot(Time,F_V1_avg(:,7),'ob','linewidth',3,'MarkerSize',6);
           
               
               grid on
            set(gca,'FontSize',16)
            xlabel('Temps de vieillissement (h)','fontsize',16);
            ylabel('C_2 (%)','fontsize',16);
            
 % gamma2
subplot(2,2,2);

plot(Time,F_V1_avg(:,8),'ob','linewidth',3,'MarkerSize',6);
           
               
               grid on
            set(gca,'FontSize',16)
            xlabel('Temps de vieillissement (h)','fontsize',16);
            ylabel('\gamma_2 (%)','fontsize',16);
 % Error real
figure
plot(Time,F_V1_avg(:,9),'ob','linewidth',3,'MarkerSize',6);
           
               
               grid on
            set(gca,'FontSize',16)
            xlabel('Time(h)','fontsize',16);
            ylabel('error real (%)','fontsize',16);
            title(['error real F V1']);
  % Error imag
figure
plot(Time,F_V1_avg(:,6),'ob','linewidth',3,'MarkerSize',6);
           
               
               grid on
            set(gca,'GridLineStyle','-','LineWidth',1)
            set(gca,'FontSize',16)
            xlabel('Time(h)','fontsize',16);
            ylabel('error imag (%)','fontsize',16);
            title(['error imag F V1']);
 %% F_V3
% fstart
figure
plot(Time,F_V3_avg(:,2),'og','linewidth',3,'MarkerSize',6);  
               grid on
            set(gca,'FontSize',16)
            xlabel('Time(h)','fontsize',16);
            ylabel('Frequency (Hz)','fontsize',16);
            title(['f_start F V1']);
            
% RS
figure
subplot(2,2,1);
plot(Time,F_V3_avg(:,3),'og','linewidth',3,'MarkerSize',6);
           
               
               grid on
            set(gca,'FontSize',16)
            xlabel('Temps de vieillissement (h)','fontsize',16);
            ylabel('R_s (%)','fontsize',16);
 
   % R1
subplot(2,2,2);

plot(Time,F_V3_avg(:,3),'og','linewidth',3,'MarkerSize',6);
           
               
               grid on
            set(gca,'FontSize',16)
            xlabel('Temps de vieillissement (h)','fontsize',16);
            ylabel('R_1 (%)','fontsize',16);

   % C1
subplot(2,2,3);

plot(Time,F_V3_avg(:,5),'og','linewidth',3,'MarkerSize',6);
           
               
               grid on
            set(gca,'FontSize',16)
            xlabel('Temps de vieillissement (h)','fontsize',16);
            ylabel('C_1 (%)','fontsize',16);
            
 % gamma1
 subplot(2,2,4);

plot(Time,F_V3_avg(:,6),'og','linewidth',3,'MarkerSize',6);
           
               
               grid on
            set(gca,'FontSize',16)
            xlabel('Temps de vieillissement (h)','fontsize',16);
            ylabel('\gamma_1 (%)','fontsize',16);
            % C2
figure
subplot(2,2,1);

plot(Time,F_V3_avg(:,7),'og','linewidth',3,'MarkerSize',6);
           
               
               grid on
            set(gca,'FontSize',16)
            xlabel('Temps de vieillissement (h)','fontsize',16);
            ylabel('C_2 (%)','fontsize',16);
            
 % gamma2
subplot(2,2,2);

plot(Time,F_V3_avg(:,8),'og','linewidth',3,'MarkerSize',6);
           
               
               grid on
            set(gca,'FontSize',16)
            xlabel('Temps de vieillissement (h)','fontsize',16);
            ylabel('\gamma_2 (%)','fontsize',16);
 % Error real
figure
plot(Time,F_V3_avg(:,9),'og','linewidth',3,'MarkerSize',6);
           
               
               grid on
            set(gca,'GridLineStyle','-','LineWidth',1)
            set(gca,'FontSize',16)
            xlabel('Time(h)','fontsize',16);
            ylabel('error real (%)','fontsize',16);
            title(['error real F V3']);
  % Error imag
figure
plot(Time,F_V3_avg(:,6),'og','linewidth',3,'MarkerSize',6);
           
               
               grid on
            set(gca,'GridLineStyle','-','LineWidth',1)
            set(gca,'FontSize',16)
            xlabel('Time(h)','fontsize',16);
            ylabel('error imag (%)','fontsize',16);
            title(['error imag F V3']);
       
 %% F_V5
% fstart
figure
plot(Time(1:end-3),F_V5_avg(:,2),'or','linewidth',3,'MarkerSize',6);  
               grid on
            set(gca,'FontSize',16)
            xlabel('Time(h)','fontsize',16);
            ylabel('Frequency (Hz)','fontsize',16);
            title(['f_start F V1']);
            
% RS
figure
subplot(2,2,1);
plot(Time(1:end-3),F_V5_avg(:,3),'or','linewidth',3,'MarkerSize',6);
           
               
               grid on
            set(gca,'FontSize',16)
            xlabel('Temps de vieillissement (h)','fontsize',16);
            ylabel('R_s (%)','fontsize',16);
 
   % R1
subplot(2,2,2);

plot(Time(1:end-3),F_V5_avg(:,3),'or','linewidth',3,'MarkerSize',6);
           
               
               grid on
            set(gca,'FontSize',16)
            xlabel('Temps de vieillissement (h)','fontsize',16);
            ylabel('R_1 (%)','fontsize',16);

   % C1
subplot(2,2,3);

plot(Time(1:end-3),F_V5_avg(:,5),'or','linewidth',3,'MarkerSize',6);
           
               
               grid on
            set(gca,'FontSize',16)
            xlabel('Temps de vieillissement (h)','fontsize',16);
            ylabel('C_1 (%)','fontsize',16);
            
 % gamma1
 subplot(2,2,4);

plot(Time(1:end-3),F_V5_avg(:,6),'or','linewidth',3,'MarkerSize',6);
           
               
               grid on
            set(gca,'FontSize',16)
            xlabel('Temps de vieillissement (h)','fontsize',16);
            ylabel('\gamma_1 (%)','fontsize',16);
            % C2
figure
subplot(2,2,1);

plot(Time(1:end-3),F_V5_avg(:,7),'or','linewidth',3,'MarkerSize',6);
           
               
               grid on
            set(gca,'FontSize',16)
            xlabel('Temps de vieillissement (h)','fontsize',16);
            ylabel('C_2 (%)','fontsize',16);
            
 % gamma2
subplot(2,2,2);

plot(Time(1:end-3),F_V5_avg(:,8),'or','linewidth',3,'MarkerSize',6);
           
               
               grid on
            set(gca,'FontSize',16)
            xlabel('Temps de vieillissement (h)','fontsize',16);
            ylabel('\gamma_2 (%)','fontsize',16);
 % Error real
figure
plot(Time(1:end-3),F_V5_avg(:,9),'or','linewidth',3,'MarkerSize',6);
           
               
               grid on
            set(gca,'GridLineStyle','-','LineWidth',1)
            set(gca,'FontSize',16)
            xlabel('Time(h)','fontsize',16);
            ylabel('error real (%)','fontsize',16);
            title(['error real F V5']);
  % Error imag
figure
plot(Time(1:end-3),F_V5_avg(:,6),'or','linewidth',3,'MarkerSize',6);
           
               
               grid on
            set(gca,'GridLineStyle','-','LineWidth',1)
            set(gca,'FontSize',16)
            xlabel('Time(h)','fontsize',16);
            ylabel('error imag (%)','fontsize',16);
            title(['error imag F V5']);
            
%% CS_V1
% fstart
figure
plot(Time,CS_V1_avg(:,2),'ob','linewidth',3,'MarkerSize',6);  
               grid on
            set(gca,'GridLineStyle','-','LineWidth',1)
            set(gca,'FontSize',16)
            xlabel('Time(h)','fontsize',16);
            ylabel('Frequency (Hz)','fontsize',16);
            title(['f_start CSV1']);
            
% RS
figure
plot(Time,CS_V1_avg(:,3),'ob','linewidth',3,'MarkerSize',6);
           
               
               grid on
            set(gca,'GridLineStyle','-','LineWidth',1)
            set(gca,'FontSize',16)
            xlabel('Time(h)','fontsize',16);
            ylabel('Resistance (Ohm)','fontsize',16);
            title(['Rs CSV1']);
 
   % R1
figure
plot(Time,CS_V1_avg(:,3),'ob','linewidth',3,'MarkerSize',6);
           
               
               grid on
            set(gca,'GridLineStyle','-','LineWidth',1)
            set(gca,'FontSize',16)
            xlabel('Time(h)','fontsize',16);
            ylabel('Resistance (Ohm)','fontsize',16);
            title(['R1 CSV1']);

   % C1
figure
plot(Time,CS_V1_avg(:,5),'ob','linewidth',3,'MarkerSize',6);
           
               
               grid on
            set(gca,'GridLineStyle','-','LineWidth',1)
            set(gca,'FontSize',16)
            xlabel('Time(h)','fontsize',16);
            ylabel('Capacity (F)','fontsize',16);
            title(['C1 CSV1']);
            
 % gamma1
figure
plot(Time,CS_V1_avg(:,6),'ob','linewidth',3,'MarkerSize',6);
           
               
               grid on
            set(gca,'GridLineStyle','-','LineWidth',1)
            set(gca,'FontSize',16)
            xlabel('Time(h)','fontsize',16);
            ylabel('Gamma','fontsize',16);
            title(['gamma1 CSV1']);

            % C2
figure
plot(Time,CS_V1_avg(:,7),'ob','linewidth',3,'MarkerSize',6);
           
               
               grid on
            set(gca,'GridLineStyle','-','LineWidth',1)
            set(gca,'FontSize',16)
            xlabel('Time(h)','fontsize',16);
            ylabel('Capacity (F)','fontsize',16);
            title(['Capacity2 CSV1']);
            
 % gamma2
figure
plot(Time,CS_V1_avg(:,8),'ob','linewidth',3,'MarkerSize',6);
           
               
               grid on
            set(gca,'GridLineStyle','-','LineWidth',1)
            set(gca,'FontSize',16)
            xlabel('Time(h)','fontsize',16);
            ylabel('gamma2','fontsize',16);
            title(['gamma2 CSV1']);
 % Error real
figure
plot(Time,CS_V1_avg(:,9),'ob','linewidth',3,'MarkerSize',6);
           
               
               grid on
            set(gca,'GridLineStyle','-','LineWidth',1)
            set(gca,'FontSize',16)
            xlabel('Time(h)','fontsize',16);
            ylabel('error real (%)','fontsize',16);
            title(['error real CSV1']);
  % Error imag
figure
plot(Time,CS_V1_avg(:,10),'ob','linewidth',3,'MarkerSize',6);
           
               
               grid on
            set(gca,'GridLineStyle','-','LineWidth',1)
            set(gca,'FontSize',16)
            xlabel('Time(h)','fontsize',16);
            ylabel('error imag (%)','fontsize',16);
            title(['error imag CSV1']);
     %% CS_V3
% fstart
figure
plot(Time,CS_V3_avg(:,2),'ob','linewidth',3,'MarkerSize',6);  
               grid on
            set(gca,'GridLineStyle','-','LineWidth',1)
            set(gca,'FontSize',16)
            xlabel('Time(h)','fontsize',16);
            ylabel('Frequency (Hz)','fontsize',16);
            title(['f_start CSV3']);
            
% RS
figure
plot(Time,CS_V3_avg(:,3),'ob','linewidth',3,'MarkerSize',6);
           
               
               grid on
            set(gca,'GridLineStyle','-','LineWidth',1)
            set(gca,'FontSize',16)
            xlabel('Time(h)','fontsize',16);
            ylabel('Resistance (Ohm)','fontsize',16);
            title(['Rs CSV3']);
 
   % R1
figure
plot(Time,CS_V3_avg(:,3),'ob','linewidth',3,'MarkerSize',6);
           
               
               grid on
            set(gca,'GridLineStyle','-','LineWidth',1)
            set(gca,'FontSize',16)
            xlabel('Time(h)','fontsize',16);
            ylabel('Resistance (Ohm)','fontsize',16);
            title(['R1 CSV3']);

   % C1
figure
plot(Time,CS_V3_avg(:,5),'ob','linewidth',3,'MarkerSize',6);
           
               
               grid on
            set(gca,'GridLineStyle','-','LineWidth',1)
            set(gca,'FontSize',16)
            xlabel('Time(h)','fontsize',16);
            ylabel('Capacity (F)','fontsize',16);
            title(['C1 CSV3']);
            
 % gamma1
figure
plot(Time,CS_V3_avg(:,6),'ob','linewidth',3,'MarkerSize',6);
           
               
               grid on
            set(gca,'GridLineStyle','-','LineWidth',1)
            set(gca,'FontSize',16)
            xlabel('Time(h)','fontsize',16);
            ylabel('Gamma','fontsize',16);
            title(['gamma1 CSV3']);

            % C2
figure
plot(Time,CS_V3_avg(:,7),'ob','linewidth',3,'MarkerSize',6);
           
               
               grid on
            set(gca,'GridLineStyle','-','LineWidth',1)
            set(gca,'FontSize',16)
            xlabel('Time(h)','fontsize',16);
            ylabel('Capacity (F)','fontsize',16);
            title(['Capacity2 CSV3']);
            
 % gamma2
figure
plot(Time,CS_V3_avg(:,8),'ob','linewidth',3,'MarkerSize',6);
           
               
               grid on
            set(gca,'GridLineStyle','-','LineWidth',1)
            set(gca,'FontSize',16)
            xlabel('Time(h)','fontsize',16);
            ylabel('gamma2','fontsize',16);
            title(['gamma2 CSV3']);
 % Error real
figure
plot(Time,CS_V3_avg(:,9),'ob','linewidth',3,'MarkerSize',6);
           
               
               grid on
            set(gca,'GridLineStyle','-','LineWidth',1)
            set(gca,'FontSize',16)
            xlabel('Time(h)','fontsize',16);
            ylabel('error real (%)','fontsize',16);
            title(['error real CSV3']);
  % Error imag
figure
plot(Time,CS_V3_avg(:,10),'ob','linewidth',3,'MarkerSize',6);
           
               
               grid on
            set(gca,'GridLineStyle','-','LineWidth',1)
            set(gca,'FontSize',16)
            xlabel('Time(h)','fontsize',16);
            ylabel('error imag (%)','fontsize',16);
            title(['error imag CSV3']);
            
               %% CS_V5
% fstart
figure
plot(Time,CS_V5_avg(:,2),'ob','linewidth',3,'MarkerSize',6);  
               grid on
            set(gca,'GridLineStyle','-','LineWidth',1)
            set(gca,'FontSize',16)
            xlabel('Time(h)','fontsize',16);
            ylabel('Frequency (Hz)','fontsize',16);
            title(['f_start CSV5']);
            
% RS
figure
plot(Time,CS_V5_avg(:,3),'ob','linewidth',3,'MarkerSize',6);
           
               
               grid on
            set(gca,'GridLineStyle','-','LineWidth',1)
            set(gca,'FontSize',16)
            xlabel('Time(h)','fontsize',16);
            ylabel('Resistance (Ohm)','fontsize',16);
            title(['Rs CSV5']);
 
   % R1
figure
plot(Time,CS_V5_avg(:,3),'ob','linewidth',3,'MarkerSize',6);
           
               
               grid on
            set(gca,'GridLineStyle','-','LineWidth',1)
            set(gca,'FontSize',16)
            xlabel('Time(h)','fontsize',16);
            ylabel('Resistance (Ohm)','fontsize',16);
            title(['R1 CSV5']);

   % C1
figure
plot(Time,CS_V5_avg(:,5),'ob','linewidth',3,'MarkerSize',6);
           
               
               grid on
            set(gca,'GridLineStyle','-','LineWidth',1)
            set(gca,'FontSize',16)
            xlabel('Time(h)','fontsize',16);
            ylabel('Capacity (F)','fontsize',16);
            title(['C1 CSV5']);
            
 % gamma1
figure
plot(Time,CS_V5_avg(:,6),'ob','linewidth',3,'MarkerSize',6);
           
               
               grid on
            set(gca,'GridLineStyle','-','LineWidth',1)
            set(gca,'FontSize',16)
            xlabel('Time(h)','fontsize',16);
            ylabel('Gamma','fontsize',16);
            title(['gamma1 CSV5']);

            % C2
figure
plot(Time,CS_V5_avg(:,7),'ob','linewidth',3,'MarkerSize',6);
           
               
               grid on
            set(gca,'GridLineStyle','-','LineWidth',1)
            set(gca,'FontSize',16)
            xlabel('Time(h)','fontsize',16);
            ylabel('Capacity (F)','fontsize',16);
            title(['Capacity2 CSV5']);
            
 % gamma2
figure
plot(Time,CS_V5_avg(:,8),'ob','linewidth',3,'MarkerSize',6);
           
               
               grid on
            set(gca,'GridLineStyle','-','LineWidth',1)
            set(gca,'FontSize',16)
            xlabel('Time(h)','fontsize',16);
            ylabel('gamma2','fontsize',16);
            title(['gamma2 CSV5']);
 % Error real
figure
plot(Time,CS_V5_avg(:,9),'ob','linewidth',3,'MarkerSize',6);
           
               
               grid on
            set(gca,'GridLineStyle','-','LineWidth',1)
            set(gca,'FontSize',16)
            xlabel('Time(h)','fontsize',16);
            ylabel('error real (%)','fontsize',16);
            title(['error real CSV5']);
  % Error imag
figure
plot(Time,CS_V5_avg(:,10),'ob','linewidth',3,'MarkerSize',6);
           
               
               grid on
            set(gca,'GridLineStyle','-','LineWidth',1)
            set(gca,'FontSize',16)
            xlabel('Time(h)','fontsize',16);
            ylabel('error imag (%)','fontsize',16);
            title(['error imag CSV5']);
end