function [Result,runInfo]=testresults(model,pairedModelInfo,options,testRxns,invType,rngState)

% rngState (optional): a state saved from an earlier run, to reproduce it exactly

% restore a saved state, or start a fresh unpredictable one
if nargin >= 6 && ~isempty(rngState)
    rng(rngState);
else
    rng('shuffle');
end

runInfo.rngState     = rng;
runInfo.matlabVersion = version;
runInfo.intrvSize = invType;  
runInfo.targets = testRxns;
solverToleranceReset = applySolverTolerance(options);    

% the scoring uses the batch FVA amounts, so the FVA must not be switched off
if isfield(options,'runProductFVA') && ~options.runProductFVA
    error('testresults:needsFVA','options.runProductFVA must be true: the scoring uses the batch FVA amounts.');
end

%wild type FBA solutions
CommunityResultRaw = dFBAComFSEOF(model,options);
CommunityResultWT = compileComFSEOF(model,pairedModelInfo,options,CommunityResultRaw);
% added: a rejected community is returned as {} and cannot be used as the reference
if ~(isstruct(CommunityResultWT) && isfield(CommunityResultWT,'totPrdtBatchMaxConc'))
    error('testresults:wildTypeRejected','The wild type was rejected by compileComFSEOF (no stationary phase, or a species below the cutoff), so the interventions cannot be compared with it.');
end
% added: the wild-type reference for the report, columns are batch min (obligatory), realised amount, batch max (capacity)
runInfo.wildTypeBatch = [CommunityResultWT.totPrdtBatchMinConc, CommunityResultWT.totPrdtBatchConc, CommunityResultWT.totPrdtBatchMaxConc];

[prdtMax, prdtMin, prdtMaxDiff, prdtMinDiff,totPrdtConc] = deal(zeros(length(testRxns),1));
totPrdtBatchConc = zeros(length(testRxns),1);              % added
[biomass1,biomass2,abundance] = deal(cell(1,length(testRxns)));
% changed: scoring now uses the batch amounts (summed over the whole run), not the mean of the last five per-step amounts
MinMetWT = CommunityResultWT.totPrdtBatchMinConc;
MaxMetWT = CommunityResultWT.totPrdtBatchMaxConc;
% added: smallest batch amount (mmol/L) for an intervention to count. 0.01 is the old value, set for per-step amounts: see notes
batchThreshold = 0.01;
minTolerance = 1e-5;

for i=1:length(testRxns)
    
    %for amplification targets set value to maxflux
    if strcmp(invType,'amp')
        index = find(strcmp(model.rxns,testRxns(i)));
        %to change objective of model
        modelMut=model;
        modelMut.c(:) = 0;
        modelMut.infoCom.spBm(:)=[];
        modelMut.indCom.spBm(:)=[];
        modelMut.infoCom.spBm(find(contains(modelMut.infoCom.spAbbr,extractBefore(testRxns(i),'_'))==1))=testRxns(i);
        modelMut.indCom.spBm(find(contains(modelMut.infoCom.spAbbr,extractBefore(testRxns(i),'_'))==1))=find(strcmp(modelMut.rxns,testRxns(i)));
        modelMut.c(modelMut.indCom.spBm(modelMut.indCom.spBm(:,:)~=0))=1;
        MutResult = optimizeCbModel(modelMut,'max','one');
        if MutResult.stat == 1 && MutResult.x(index)>1e-3
            modeltest = changeRxnBounds(model,testRxns(i),0.5*MutResult.x(index)-1e-3,'l');
            modeltest = changeRxnBounds(modeltest,testRxns(i),0.5*MutResult.x(index)+1e-3,'u');
            
            TestResultRaw = dFBAComFSEOF(modeltest,options);
            TestResult = compileComFSEOF(modeltest,pairedModelInfo,options,TestResultRaw);
        else
            TestResultRaw = []; TestResult = [];
        end
        if ~isempty(TestResult)
            prdtMax(i) = TestResult.totPrdtBatchMaxConc;                                   % changed: batch capacity
            prdtMin(i) = TestResult.totPrdtBatchMinConc;                                   % changed: batch obligatory amount
            prdtMaxDiff(i) = TestResult.totPrdtBatchMaxConc - CommunityResultWT.totPrdtBatchMaxConc;
            prdtMinDiff(i) = TestResult.totPrdtBatchMinConc - CommunityResultWT.totPrdtBatchMinConc;
            totPrdtConc(i) = TestResult.totPrdtConc;
            totPrdtBatchConc(i) = TestResult.totPrdtBatchConc;                             % added: realised amount over the batch
            biomass1{i} = TestResult.biomass(1);
            biomass2{i} = TestResult.biomass(2);
            abundance{i} = TestResult.abundance;
        end
        %for knockout targets set value to zero
    elseif strcmp(invType,'ko')
        modeltest = changeRxnBounds(model,testRxns(i),0,'b');
        TestResultRaw = dFBAComFSEOF(modeltest,options);
        TestResult = compileComFSEOF(modeltest,pairedModelInfo,options,TestResultRaw);
        if ~isempty(TestResult)
            prdtMax(i) = TestResult.totPrdtBatchMaxConc;                                   % changed: batch capacity
            prdtMin(i) = TestResult.totPrdtBatchMinConc;                                   % changed: batch obligatory amount
            prdtMaxDiff(i) = TestResult.totPrdtBatchMaxConc - CommunityResultWT.totPrdtBatchMaxConc;
            prdtMinDiff(i) = TestResult.totPrdtBatchMinConc - CommunityResultWT.totPrdtBatchMinConc;
            totPrdtConc(i) = TestResult.totPrdtConc;
            totPrdtBatchConc(i) = TestResult.totPrdtBatchConc;                             % added: realised amount over the batch
            biomass1{i} = TestResult.biomass(1);
            biomass2{i} = TestResult.biomass(2);
            abundance{i} = TestResult.abundance;
        end
    else
       error('invType must be ''amp'' or ''ko''') 
    end
end

%choose targets with non-zero flux improvement
temp=0;
for i=1:length(testRxns)
    condMax = (prdtMax(i) > batchThreshold) && (prdtMax(i) > MaxMetWT + 0.05*abs(MaxMetWT));   % changed: threshold is now a named variable
    condMin = (prdtMin(i) > batchThreshold) && (prdtMin(i) > MinMetWT + 0.05*abs(MinMetWT));
    condAbd = all(abundance{i} > (options.abdCutoff/100));
    condNoConsumption = prdtMin(i) >= -minTolerance;     
    
    if (condMax || condMin) && condAbd && condNoConsumption
        temp=temp+1;
        Result.Intervention{temp} = testRxns(i);
        
        Result.totPrdtConc(temp) = totPrdtConc(i);
        Result.totPrdtBatchConc(temp) = totPrdtBatchConc(i);     % added: realised amount accumulated over the batch
        Result.prdtMax(temp) = prdtMax(i);                       % batch capacity (sum of the per-step FVA maxima)
        Result.prdtMin(temp) = prdtMin(i);                       % batch obligatory amount (sum of the per-step FVA minima)
        
        Result.prdtMaxDiff(temp) = prdtMaxDiff(i);
        Result.prdtMinDiff(temp) = prdtMinDiff(i);
        
        Result.mutantBiomass1(temp) = biomass1{i};
        Result.mutantBiomass2(temp) = biomass2{i};
        Result.mutantAbundance{temp} = abundance{i};
        
        Result.RawAbd(temp) = 1 - abs(diff(abundance{i}));
        Result.RawPrdt(temp) = (options.ConcRangeWeights(1)*prdtMaxDiff(i)) + (options.ConcRangeWeights(2)*prdtMinDiff(i));
        Result.RawBm(temp) = (biomass1{i} + biomass2{i}) / sum(CommunityResultWT.biomass);
    end
    
end

if exist('Result','var')
    if strcmp(invType,'amp')
        Result.invTypeMax = repmat({'A'}, 1, length(Result.Intervention));
    elseif strcmp(invType,'ko')
        Result.invTypeMax = repmat({'K'}, 1, length(Result.Intervention));
    end
else
    Result = struct('Intervention', [], 'prdtMax', [], 'prdtMaxDiff', [],'prdtMin', [],'prdtMinDiff',[],'totPrdtConc', [],'totPrdtBatchConc', [],'mutantBiomass1', [], 'mutantBiomass2', [], 'mutantAbundance', [],'invTypeMax', [],'RawAbd', [],'RawPrdt', [],'RawBm', []);
end

end
