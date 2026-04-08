function [TotCO2,time] = LIP_CO2_forcing(A)
%generate a timeline of CO2 forcing from LIPs for SCION 

dt = 0.1; 

t = 0:dt:300;

plotit = 0; 
%% data constraints from LIPs

%onset times of LIPs from datasheet. NOTE: combining Siletzia and NAIP at
%56. Also changed age of CAMP to 201 Ma from 202 Ma to match Scotese
alpha_s0 = 300-[16.8, 31,  56, 66, 90, 93, 117, 122, 130, 132, 144, 183, 201, 231, 252, 260];
alpha_s = alpha_s0-1; %correct the ages to ensure that peak degassing occurs at the LIP age

%contflag = [1,1,1,1,1,0,0,0,1,1,0,1,1,0,1,1];

Lith = [120,120,120,120,120,90,90,90,120,120,90,120,120,90,120,120];

%duration of volcanism in nearest Myr 
VolcDur = [1,2,1.5,1,3,2,7,32,2,2,2,1,1,2,1,1];

%total CO2 degassed by volcanism. Note third entry combines estimate for
%Siletzia with NAIP, in mol
VolcMaxCO2 = [5.96e16,5.79e16,4.3e17+2.01e17,1.23e17,3.31e17,6.62e17,9.06e17,6.32e17,1.65e16,1.68e17,4.96e17,9.43e16,1.99e17,1.65e17,1.15e18,1.23e17]; 

damp_e = zeros(size(Lith));
alpha_e = zeros(size(Lith));
damp_s = 0.15*ones(size(Lith));

Crypt = zeros(size(t));
Crypt_ref = zeros(size(t));
Volc = zeros(size(t));
TotCO2 = zeros(size(t));
TotCO20 = zeros(size(t));

PlumeTail_ref = zeros(size(t));

%% use 1 parameter fit of smooth boxcar to plume melting/degassing simulations
%example uniform amplitudes to use for reference CO2 forcing case
% Amax = 10e11;
% 
% A = Amax*ones(size(Lith));

%    %example test
% A = [6.173404371347491e+11
% 8.178065162297784e+10
% 2.963870965485704e+12
% 4.816926916474611e+12
% 3.178848150851904e+11
% 3.700929042743004e+12
% 2.080624973904448e+11
% 3.897851242008221e+12
% 3.384449471316084e+10
% 2.110218480085673e+11
% 2.231690447776728e+11
% 3.781749210648842e+12
% 4.298102577389823e+12
% 1.646434403968523e+11
% 5.823478039447739e+11
% 1.282356185461036e+13];

%Plume fits for 90 km lithosphere
for i = 1:length(alpha_s) %set the decay rates of crytpic curves based on plume simulations
    %f_alhae(x) = a*exp(b*x)
    f_alhae.a90=37.82;%37.1146;
    f_alhae.b90=-0.1713;%-0.1102;
    f_dampe.p2_90=4.79;%3.1096;
    f_dampe.p1_90=0.3555;%0.4775;
    
    % %f_dampe(x) = p1*x + p2

%Plume fits for 120 km lithsphere 
    f_alhae.a120=28.04;%34.2859;
    f_alhae.b120=-0.105;%-0.1027;
    f_dampe.p2_120=2.227;%3.0662;
    f_dampe.p1_120=0.2061;%0.2033;

    ThreshA = 50e11;

    if Lith(i) == 90
        %make sure we stay within the calibrated range for these parameters
        if A(i)<ThreshA %25e11 is 'max' of plume degassing model suite
            alpha_e(i) = f_alhae.a90*exp(f_alhae.b90*A(i)/1e11);
            damp_e(i) = f_dampe.p1_90*A(i)/1e11 + f_dampe.p2_90;
        else %limit the value 
            alpha_e(i) = f_alhae.a90*exp(f_alhae.b90*A(i)/1e11);
            damp_e(i) = 12.5337;%f_dampe.p1_90*A(i)/1e11 + f_dampe.p2_90;            
        end
    elseif Lith(i) ==120
        if A(i)<ThreshA        
            alpha_e = f_alhae.a120*exp(f_alhae.b120*A(i)/1e11);
            damp_e(i) = f_dampe.p1_120*A(i)/1e11 + f_dampe.p2_120;
        else
            alpha_e = f_alhae.a120*exp(f_alhae.b120*A(i)/1e11);
            damp_e(i) = 12.5337;%f_dampe.p1_120*A(i)/1e11 + f_dampe.p2_120;
        end
    end
end

%% now construct the cryptic degassing parameters for each LIP

alpha_e = alpha_e + alpha_s;

damps0 =damp_s(1);

tc = alpha_s-damps0.*log(1/.2 - 1); %threshold for turning on falling limb of sigmoid


%% the volcanic component
%assume lognormal distribution of degassing through time (models impulsive
%main phase with longer tail)

CDFc = 0.9; %set the duration of volcanism equal to when CDF is at this value

% time where CDF is equal to CDFc
%tcV = exp(erfinv(CDFc*2-1)*sqrt(2)*sigma_volc + mu_volc);
S =0:.02:1;
TcV = exp(erfinv(CDFc*2-1)*sqrt(2).*sqrt(S) + S);
% 
%% now build timeseries 

%set plume "tail" component by scaling known volcanic forcing for each LIP
minrate = VolcMaxCO2./(VolcDur)/1e6;

for i = 1:length(alpha_s)
    %plume "tail" 
    HV = ones(size(t))./(1+exp(-(t-alpha_s(i)-.3)));

    %make sure we cut off the plume tails with the min rate
    PlumeTail = min(A(i)/5,minrate(i)/5).*exp(-(t-alpha_s(i)-.3)/50).*HV;

    %cryptic degassing is a "smooth boxcar" made with two sigmoid
    %functions, four parameter model tuned to plume simulations
    PlumeTail_ref = PlumeTail_ref + PlumeTail;
    %in this case, A(i) can be larger than calibrated, to model sources
    %like the CLM
    %normalize 
    CryptMag = max(((1+exp(-(t-alpha_s(i)-.3)/damps0)).^(-1) - ...
        (t >= tc(i)-1.5).*(1+exp(-(t-alpha_e(i))/damp_e(i))).^(-1)));

    Crypt0 = PlumeTail +  A(i)*((1+exp(-(t-alpha_s(i)-.3)/damps0)).^(-1) - ...
        (t >= tc(i)-1.5).*(1+exp(-(t-alpha_e(i))/damp_e(i))).^(-1))/CryptMag;
    Crypt0(Crypt0<0)=0;

    Crypt_ref = Crypt_ref + Crypt0; %reference cryptic without partitioning to volcanic

    if VolcDur(i)+1>9
        VolcDur(i)=8.5;%durations larger than this break the lognormal parameterization, no need to do that for now
    end

    %compute an equivalent sigma for the volcanic component
    sigma_volc(i) = interp1(TcV,S,VolcDur(i)+1);

    %the max CO2 (for volcanic component this comes from data)  
    Av(i) = minrate(i);%VolcMaxCO2(i)/(VolcDur(i))/1e6;  %units of mol/yr

    mu_volc(i) = sigma_volc(i)^2; %this choice puts mode (maximum) at 1

    startId = int16((alpha_s(i))/dt + 1);
    %endId = length(t)-startId;
    
    fvolc = Av(i)*lognpdf(t, mu_volc(i), sigma_volc(i))/max(lognpdf(t, mu_volc(i), sigma_volc(i)));
    fvolc(fvolc<1e-5)=0;

    Volc(startId:end) = Volc(startId:end) + fvolc(1:end-startId+1);

    Fv = zeros(size(Crypt0));
    Fv(startId:end) = fvolc(1:end-startId+1);

    TotCO20(Crypt0>=Fv) = Crypt0(Crypt0>=Fv);
    TotCO20(Crypt0<Fv)=Fv(Crypt0<Fv);

    Crypt = Crypt + Crypt0 ;
    if sum(A)==0 %if there is no cryptic degassing at all, turn off volcanics
        TotCO2 = 0*TotCO2;%TotCO2 + TotCO20;
    else
        TotCO2 = TotCO2 + TotCO20 +Volc;
    end

end

if plotit
addpath '/Users/leif/gitrepos/SCION'

    figure(2)
    subplot(2,1,1)
    
    plot(300-t,Crypt_ref,'LineWidth',1)
    xline(300-alpha_s0(contflag==1),'m','LineWidth',.4)
    xline(300-alpha_s0(contflag==0),'c','LineWidth',.4)
    ylabel('cryptic degassing rate (mol/yr)')
    
    yyaxis right
    
    plot(300-t,Volc,'LineWidth',1)
    hold on
    plot(300-t,PlumeTail_ref,'LineWidth',1)
    %xline(300-alpha_s0(contflag==1),'m')
    %xline(300-alpha_s0(contflag==0),'c')
    ylabel('volcanic degassing rate (mol/yr)')
    
    subplot(2,1,2)
    plot(300-t,TotCO2,'LineWidth',1)%Crypt+Volc)
    hold on
    xline(300-alpha_s0(contflag==1),'m','LineWidth',.4)
    xline(300-alpha_s0(contflag==0),'c','LineWidth',.4)
    ylabel('total degassing rate (mol/yr)')
    xlabel('Age (Ma)')

    % load('vandermeer_2022_justtmp.mat')
    % 
    % yyaxis right
    % plot(vandermeer_2022_justtmp(:,1),vandermeer_2022_justtmp(:,2),'LineWidth',1)
    % xlim([0 300])
    % ylim([8,35])
    % ylabel('Scotese GAT (C)') 
    %keyboard
end

%reverse time for SCION
time = -(max(t)-t);

%append a point at 1 Gyr which is the starting point for SCION models
time = [-1000 time];
TotCO2 = [0 TotCO2];
%Volc = [0 Volc];
%PlumeTail = [0 PlumeTail_ref];
