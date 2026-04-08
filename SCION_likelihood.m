function nll = SCION_likelihood(m,~,params)%[nll, dhat]
%For SCION inversions as of April 2026

global state
global tuning

nChains = params.Pm.nChains;

%% update parameters to include the ones that vary between iterations

params.Pm.A = 10.^m(1:16,:); %amplitude of LIPs

params.Pm.Cinit = 10.^m(17,:); %initial carbon reservoir size in mol


%% execute models
%run SCION model 
try
SCION_initialise(-1,params.Pm.A,params.Pm.Cinit) ;

%interpolate SCION output onto Scotese data
SCION_Temp = interp1(state.time_myr,state.tempC,params.data.vadermeer2022_time);


%% calculate residuals

nll = nlpCalc(SCION_Temp,params.data.vandermeer2022_TempC,params.data.covinv,1,nChains);

nll_modern = nlpCalc(SCION_Temp(1),params.data.vandermeer2022_TempC(1),params.data.covinv(1,1),1,nChains);

%nll_CRB = nlpCalc(SCION_Temp(15:17),params.data.vandermeer2022_TempC(15:17),params.data.covinv(15:17,15:17),1,nChains);
%
%nll_NAIP = nlpCalc(SCION_Temp(50:52),params.data.vandermeer2022_TempC(50:52),params.data.covinv(50:52,50:52),1,nChains);

%calculate error for 4 Myr post Siberian LIP, 251-248
nll_Siberia = nlpCalc(SCION_Temp(248:251),params.data.vandermeer2022_TempC(247:250),params.data.covinv(247:250,247:250),1,nChains);
%keyboard

%upweight the modern so that we have equal up-weighting for Siberia and
%modern
nll = nll + 5*nll_modern + nll_Siberia ;%+ nll_CRB;


catch
    disp('SCION forward model didnt run')
    disp(params.Pm.A)
    disp(params.Pm.Cinit)
   nll = 999999; %really penalize if forward model doesnt run
end

%% Helper Functions
%==========================================================================

    function nlp = nlpCalc(dhat,d,cov_inv,gamma,nChains)
        
        d = repmat(d,1,nChains);
        residual = d - dhat;
        chisq = zeros(1,nChains);
        for cc = 1:nChains
            chisq(cc) = residual(:,cc)' * cov_inv * residual(:,cc);
        end
        nlp = length(d)*log(gamma) + 0.5./gamma.^2.*chisq;
    end



end
