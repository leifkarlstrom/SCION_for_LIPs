function PmRg = ParameterRanges

%SCION parameters and ranges varied during MCMC.

%note that this assumes uniform distributions (only specifying end points
%for prior)
%1=continental LIP, 0=oceanic LIP
contflag = [1,1,1,1,1,0,0,0,1,1,0,1,1,0,1,1];

% rate based on data for each LIP:
% total CO2 volcanically degassed * volcanic duration
% This sets min for cryptic degassing 
minrate = [5.96e+10 %CRB
2.90e+10%Afro-Arabia
4.16e+11 %Siletzia + NAIP (2.15E+11 + 2.01E+11)
1.23e+11%Deccan
1.10e+11%Madagascar
3.31e+11%Carribean
1.98e+10%Kerguelen
1.29e+11%Ontong Java
8.27e+09%High Arctic
8.39e+10%Parana-Etendeka
2.48e+11%Shatsky
9.43e+10%Karoo-Ferrar
1.99e+11%CAMP
8.27e+10%Wrangelia
1.15e+12%Siberian
1.23e+11];%Emeishan

minrate = 0.2*minrate; %between 0.1 and 0.5 here %set minrate to a lower value to explore lower bounds

for ii = 1:16 % total number of LIPs considered
    if contflag(ii) == 1
        PmRg(ii,1)=minrate(ii); PmRg(ii,2)=25e12; %LIP amplitude
    elseif contflag(ii)==0
        %if oceanic, limit amplitude to range implide by plume simulations
        %this models the expected lack of CLM source of extra CO2
        PmRg(ii,1)=minrate(ii); PmRg(ii,2)=5e12; 
    end
end

PmRg(17,1)=7*10^20; PmRg(17,2)=10*10^21; %initial carbon reservoir at 1 Ga


