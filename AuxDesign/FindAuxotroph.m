function [sortedAuxotrophScore,sortedAuxotrophResults,runInfo] = FindAuxotroph(Community,pairedModelInfo,options,Donor,Size,rngState)

% rngState (optional): a state saved from an earlier run, to reproduce it exactly

% restore a saved state, or start a fresh unpredictable one
if nargin >= 6 && ~isempty(rngState)
    rng(rngState);
else
    rng('shuffle');
end

runInfo.rngState     = rng;
runInfo.matlabVersion = version;
runInfo.Size         = Size;
runInfo.Donor        = Donor;

%%
options.Products=[]; %to omit running FVA for product
sortedAuxotrophScore =[]; sortedAuxotrophResults=[];
solverToleranceReset = applySolverTolerance(options);
for i=1:length(Community.infoCom.spName)
    Community.lb(nonzeros(Community.indCom.EXsp(:,i)))=-1000;
    Community.ub(nonzeros(Community.indCom.EXsp(:,i)))=1000;
end

WTResults = dFBAComFSEOF(Community, options);
CommunityWT = compileComFSEOF(Community, pairedModelInfo, options, WTResults);

if Donor>0
    if Donor==1
        singleModelInfo{1,1} = pairedModelInfo{1,4};
        Mono = changeRxnBounds(Community,Community.rxns(strmatch(strcat(pairedModelInfo{1,2},'_'),Community.rxns)), 0,'b');
    elseif Donor==2
        singleModelInfo{1,1} = pairedModelInfo{1,2};
        Mono = changeRxnBounds(Community,Community.rxns(strmatch(strcat(pairedModelInfo{1,4},'_'),Community.rxns)), 0,'b');
    end
    
    
    %to find lethal genes in recepient
    
    grRatio = singleRxnDeletion(Mono);
    singleLethals = Mono.rxns(find(grRatio < 0.01 ));
    
    %remove exchange reactions
    % exchange reactions
    excRxns = Mono.rxns(findExcRxns(Mono) == 1);
    
    % transport reactions
    transByMet = Mono.rxns(findTransportRxnsByMets(Mono));
    transRxns  = union(findTransRxns(Mono), transByMet);
    
    % name-pattern backstop (species prefix is stripped only for community models)
    stripped = Mono.rxns;
    if isfield(Mono, 'infoCom') && isfield(Mono.infoCom, 'spAbbr')
        for s = 1:numel(Mono.infoCom.spAbbr)
            stripped = regexprep(stripped, ['^' Mono.infoCom.spAbbr{s} '_'], '');
        end
    end
    byName = Mono.rxns(~cellfun(@isempty, regexp(stripped, '(tex|tpp|tppi|abcpp|ptspp|t\d+r?(pp)?)$', 'once')));
    transRxns = union(transRxns, byName);
    
    % biomass and maintenance reactions are never targets
    biomassAndMaintenance = [Mono.rxns(Mono.c == 1); Mono.rxns(endsWith(Mono.rxns, 'ATPM'))];
    
    singleLethals = setdiff(singleLethals, [excRxns; transRxns; biomassAndMaintenance]);
    
    %to find the genes rescued
    randIndices = randperm(length(singleLethals));
    temp = 0;
    
    for k = 1:length(randIndices)
        i = randIndices(k);
        
        KoRecepient = changeRxnBounds(Community, singleLethals(i),0,'b');
        
        soln= optimizeCbModel(KoRecepient);
        if soln.f>0.001
            allResults = dFBAComFSEOF(KoRecepient, options);
            KoResult = compileComFSEOF(KoRecepient, pairedModelInfo, options, allResults);
            
            if ~isempty(KoResult) && min(KoResult.abundance) > 0.105 && min(KoResult.biomass) > 0.105
                temp = temp + 1;
                AuxotrophScore(temp, 1) = singleLethals(i);
                AuxotrophResults(temp) = KoResult;
                AuxotrophScore{temp, 2} = (1 - abs(diff(KoResult.abundance)));
                AuxotrophScore{temp, 3} = AuxotrophResults(temp).biomass;
                AuxotrophScore{temp, 4} = AuxotrophResults(temp).abundance;
            end
        end
        
        if temp >= Size || k> 0.7*length(randIndices)
            break;
        end
    end
    
    %sort the Auxotrophs acc to score
    if exist('AuxotrophScore','var') && size(AuxotrophScore,1)>0
        for i=1:size(AuxotrophScore,1)
            AuxotrophScore{i,2} = AuxotrophScore{i,2}*(sum(AuxotrophResults(i).biomass)/max(cellfun(@sum,{AuxotrophResults(:).biomass})));
        end
        [~, sortIdx] = sort(cell2mat(AuxotrophScore(:,2)), 'descend');
        sortedAuxotrophScore = AuxotrophScore(sortIdx, :);
        AuxotrophResults = rmfield(AuxotrophResults, {'totPrdtFVAMinConc','totPrdtFVAMaxConc','totPrdtMinConc','totPrdtMaxConc','prdtConc','totPrdtConc'});
        sortedAuxotrophResults = AuxotrophResults(:,sortIdx);
    end
    
elseif Donor==0
    
    singleModelInfoA{1,1} = pairedModelInfo{1,2};
    MonoA = changeRxnBounds(Community,Community.rxns(strmatch(strcat(pairedModelInfo{1,4},'_'),Community.rxns)), 0,'b');
    
    singleModelInfoB{1,1} = pairedModelInfo{1,4};
    MonoB = changeRxnBounds(Community,Community.rxns(strmatch(strcat(pairedModelInfo{1,2},'_'),Community.rxns)), 0,'b');
    
    %to find lethal genes in recepient
    grRatioA = singleRxnDeletion(MonoA);
    singleLethalsA = MonoA.rxns(find(grRatioA < 0.01 ));
    grRatioB = singleRxnDeletion(MonoB);
    singleLethalsB = MonoB.rxns(find(grRatioB < 0.01 ));
    
    %remove exchange reactions
    %% MonoA
    singleLethalsABefore = singleLethalsA;                  % kept only for the check below
    
    excRxnsA = MonoA.rxns(findExcRxns(MonoA) == 1);
    
    transByMetA = MonoA.rxns(findTransportRxnsByMets(MonoA));
    transRxnsA  = union(findTransRxns(MonoA), transByMetA);
    byNameA     = MonoA.rxns(~cellfun(@isempty, regexp(MonoA.rxns, '(tex|tpp|tppi|abcpp|ptspp|t\d+r?(pp)?)$', 'once')));
    transRxnsA  = union(transRxnsA, byNameA);
    
    biomassMaintA = [MonoA.rxns(MonoA.c == 1); MonoA.rxns(endsWith(MonoA.rxns, 'ATPM'))];
    
    singleLethalsA = setdiff(singleLethalsA, [excRxnsA(:); transRxnsA(:); biomassMaintA(:)]);
    
    %% MonoB
    singleLethalsBBefore = singleLethalsB;
    
    excRxnsB = MonoB.rxns(findExcRxns(MonoB) == 1);
    
    transByMetB = MonoB.rxns(findTransportRxnsByMets(MonoB));
    transRxnsB  = union(findTransRxns(MonoB), transByMetB);
    byNameB     = MonoB.rxns(~cellfun(@isempty, regexp(MonoB.rxns, '(tex|tpp|tppi|abcpp|ptspp|t\d+r?(pp)?)$', 'once')));
    transRxnsB  = union(transRxnsB, byNameB);
    
    biomassMaintB = [MonoB.rxns(MonoB.c == 1); MonoB.rxns(endsWith(MonoB.rxns, 'ATPM'))];
    
    singleLethalsB = setdiff(singleLethalsB, [excRxnsB(:); transRxnsB(:); biomassMaintB(:)]);
    
    %to find the genes rescued
    temp=0; AuxotrophScore={};
    % Generate random index combinations
    pairs = combvec(1:length(singleLethalsA), 1:length(singleLethalsB))';
    numPairs = size(pairs,1);
    randOrder = randperm(numPairs);
    
    for k = 1:numPairs
        i = pairs(randOrder(k), 1);
        j = pairs(randOrder(k), 2);
        
        KoRecepient = changeRxnBounds(Community, {singleLethalsA{i}, singleLethalsB{j}},0,'b');
        
        soln= optimizeCbModel(KoRecepient);
        if soln.f>0.001
            allResults = dFBAComFSEOF(KoRecepient, options);
            KoResult = compileComFSEOF(KoRecepient, pairedModelInfo, options, allResults);
            
            if ~isempty(KoResult) && min(KoResult.abundance) > 0.105 && min(KoResult.biomass) > 0.105
                temp = temp + 1;
                AuxotrophScore{temp, 1} = {singleLethalsA{i}, singleLethalsB{j}};
                AuxotrophResults(temp) = KoResult;
                AuxotrophScore{temp, 2} = (1 - abs(diff(KoResult.abundance)));
                AuxotrophScore{temp, 3} = AuxotrophResults(temp).biomass;
                AuxotrophScore{temp, 4} = AuxotrophResults(temp).abundance;
            end
        end
        
        if temp >= Size || k> 0.9*numPairs
            break;
        end
    end
    
    % Sort the Auxotrophs according to score
    if exist('AuxotrophScore','var') && size(AuxotrophScore,1)>0
        for i=1:size(AuxotrophScore,1)
            AuxotrophScore{i,2} = AuxotrophScore{i,2}*(sum(AuxotrophResults(i).biomass)/max(cellfun(@sum,{AuxotrophResults(:).biomass})));
        end
        [~, sortIdx] = sort(cell2mat(AuxotrophScore(:,2)), 'descend');
        sortedAuxotrophScore = AuxotrophScore(sortIdx, :);
        AuxotrophResults = rmfield(AuxotrophResults, {'totPrdtFVAMinConc','totPrdtFVAMaxConc','totPrdtMinConc','totPrdtMaxConc','prdtConc','totPrdtConc'});
        sortedAuxotrophResults = AuxotrophResults(:, sortIdx);
    end
end
runInfo.nCandidatesTried = k;
runInfo.nFound = temp;
end
