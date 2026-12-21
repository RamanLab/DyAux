%% Compile the community results for a single community
%% gives biomass and abundance without using the abundance cutoff
function [result] = compileComFSEOF(Community,pairedModelInfo,options,result)

% mean of solutions across a timeframe
noOfPoints = 5; %time interval across which growth and production rates are averaged

%Compile each community result
biomass = [0;0]; abundance =[0;0]; cs_cons =[];
%Products to be analyzed
[totPrdtMinConc,totPrdtMaxConc, soln_arr] = deal(zeros(length(options.Products),1));
[totPrdtBatchMinConc,totPrdtBatchMaxConc,totPrdtBatchConc] = deal(zeros(length(options.Products),1));

%Analyze data for a set of datapoints at stationary phase
thr = 1e-3;
nRun     = find(result.timearr > 0, 1, 'last');
grew     = any(result.bioAdded(:,1:nRun) >= thr, 1);
lastGrow = find(grew, 1, 'last');

index = [];
if ~isempty(lastGrow) && lastGrow < nRun
    win   = max(lastGrow-noOfPoints+1, 1) : lastGrow;
    index = win(result.solnstat(win)==1);
end

if ~isempty(index)
    %mean biomass and abundance across datapoints
    biomass = mean(result.biomassarr(:,index),2);
    abundance = biomass/sum(biomass,1);
    if min(abundance)>(options.abdCutoff/100) && min(biomass)> (min(options.initBiomass)+(options.abdCutoff/100*min(options.initBiomass))) %more than x percent of maximum values
        csID = find(ismember(options.mediumMets,options.carbonSource));
        cs_cons = mean(options.initMedium(find(ismember(options.mediumMets,options.carbonSource)),1)-result.medium_nutrient(csID,index));
        
        %Product concentration
        totPrdtConc = mean(result.prdtConc(:,index),2);
        totPrdtMinConc = mean(result.totPrdtFVAMinConc(:,index),2);
        totPrdtMaxConc = mean(result.totPrdtFVAMaxConc(:,index),2);
        soln_arr = mean(result.solnarr(:,index),2);
        totPrdtBatchMinConc = sum(result.totPrdtFVAMinConc(:,1:nRun),2);
        totPrdtBatchMaxConc = sum(result.totPrdtFVAMaxConc(:,1:nRun),2);
        totPrdtBatchConc = result.prdtConc(:,nRun);       
    end
end
if min(abundance)>(options.abdCutoff/100) && min(biomass)> (min(options.initBiomass)+(options.abdCutoff/100*min(options.initBiomass))) %more than x percent of maximum values
    result.biomass = biomass;
    result.abundance = abundance;
    result.cs_cons = cs_cons;
    result.soln_arr = soln_arr;
    
    result.totPrdtConc = totPrdtConc;
    result.totPrdtMinConc = totPrdtMinConc;
    result.totPrdtMaxConc = totPrdtMaxConc;
    
    result.totPrdtBatchConc = totPrdtBatchConc;
    result.totPrdtBatchMinConc = totPrdtBatchMinConc;
    result.totPrdtBatchMaxConc = totPrdtBatchMaxConc;
else
    result={};
end
end
