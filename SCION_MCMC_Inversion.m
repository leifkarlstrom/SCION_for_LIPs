%     This script implements a Markov Chain Monte Carlo inversion of the
%     global mean surface temperature record with the SCION model 
%   
%     Uses the MCMC Hammer inversion code written by Kyle Anderson
%     which is a required dependency (Matlab toolbox addon) 
%     https://gitlab.com/kander/mcmc_hammer
%
%     Copyright (C) April 2026  Leif Karlstrom leif@uoregon.edu
% 
%     This program is free software: you can redistribute it and/or modify
%     it under the terms of the GNU General Public License as published by
%     the Free Software Foundation, either version 3 of the License, or
%     (at your option) any later version.
% 
%     This program is distributed in the hope that it will be useful,
%     but WITHOUT ANY WARRANTY; without even the implied warranty of
%     MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
%     GNU General Public License for more details.
%
%     see <http://www.gnu.org/licenses/>.
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
clear 
close all

tic

%add folders containing data and forward models

addpath('data/','forcings/')
%global state
%global tuning

%% Set up the inversion
% Use parallel computing toolbox for inversion? 1=yes, 0=no
%parpool(4) %uncomment if you want to change the number of cores used
runparallel = 0;                


%% load data
%using the version of the Scotese temperature (Vandermeer_2022, which
%includes errors and removes an imposed spike at KPg boundary.
load('vandermeer_2022_justtmp.mat')

%make data vectors, only keep data past the first data for cost function
timethresh =259;
vadermeer2022_time = -vandermeer_2022_justtmp(vandermeer_2022_justtmp(:,1)<timethresh,1); %time in Myr, negative by convention
vandermeer2022_TempC = vandermeer_2022_justtmp(vandermeer_2022_justtmp(:,1)<timethresh,2); %temperature (Global mean, in deg C)
%variance (symmetric, varies through time)
vandermeer2022_std = vandermeer_2022_justtmp(vandermeer_2022_justtmp(:,1)<timethresh,4)-vandermeer_2022_justtmp(vandermeer_2022_justtmp(:,1)<timethresh,2);

params.data.vadermeer2022_time=vadermeer2022_time;
params.data.vandermeer2022_TempC=vandermeer2022_TempC;
%errors, covariance matrix inverse
params.data.covinv = diag(1./vandermeer2022_std.^2);

%% Define parameters 
%parameters fixed during MCMC inversion

% MCMC Hammer parameters
nIts = 1.6e5; %total number of model iterations to be completed in a MCMC chain
nBurn = 2.5e4; %number of iterations to discard (as "Burn In"). Typically ~10% of nIts 
nThin = 1; %only keep every nThin interation, values greater than one represent "thinned" models, helps reduce autocorrelation in chains (sortof)
updateInt = 50; %how often (after how many iterations) to print out status report

Pm.nChains = 1; %number of MCMC chains


%% load data, define MCMC parameters

%get parameter ranges assuming uniform distributions. 
%Note that if you change the variables in here you have to also modify the
%hammer.setparam below
PmRg = ParameterRanges; 

%thermal model parameters
params.Pm=Pm;

%shuffle random numbers
rng('shuffle')

%% Run the inversion

hammer = mcmc_hammer('NumIterations',nIts,'NumBurn',nBurn,'NumThin',nThin,'UpdateInterval',updateInt,'PerturbModelFunc','gaussian','Cascade',1,...
    'RandomStart',1,'RandomStartCheck',1,...
    'StepWidthGlobalDiv',   100,...
    'UserParams',           params,...
    'LikelihoodFunc',       @SCION_likelihood);

%set the parameters and ranges, assuming uniform distribution. Note which
%ones are in logspace and which are not!!!
for ii = 1:16
    name{ii} = ['log10_A' num2str(ii)];
    description = ['LIP CO2 max rate #' num2str(ii) ' (mol/yr)'];
    hammer = hammer.setparam(name{ii},'lims',[log10(PmRg(ii,1)) log10(PmRg(ii,2))],'title',description);
end
hammer = hammer.setparam('log10_Cinit','lims',[log10(PmRg(17,1)) log10(PmRg(17,2))],'title','Initial carbon reservoir (mol)');

%run MCMC hammer
if runparallel
    hammer = hammer.runparallel;
else
    hammer = hammer.run;
end

% %post processing
for ii = 1:16
    name2 = ['A' num2str(ii)];
    hammer = hammer.addpostprocessedvar(name2,10.^hammer.getsamples(name{ii}));
end
hammer = hammer.addpostprocessedvar('Cinit',10.^hammer.getsamples('log10_Cinit'));

savefilename = ['SCION_MCMC_' date '.mat'];

save(savefilename);
toc

