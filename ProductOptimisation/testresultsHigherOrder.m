%Uses fastFVA to test the effect of mixture of amplification/deletion of any target on
%the flux of specific products and biomass

function [Result,runInfo]=testresultsHigherOrder(model,pairedModelInfo,options,AmpTargetsAll,KoTargetsAll,intrvSize,SampleSize,rngState)

%%%% input and output parameters
%model: the GSMM with appropriate medium bounds applied
%ProductRxnsList: list of products for which the analysis is done
%AmpTargets: the potential amp target to be tested
%KOTargets: the potential KO target to be tested
%intrvSize: size of intervention
%Result: array of intervention, min and max mutant flux of products,mutant
%biomass flux, wild-type product fluxes

% rngState (optional): a state saved from an earlier run, to reproduce it exactly

% restore a saved state, or start a fresh unpredictable one
if nargin >= 8 && ~isempty(rngState)
    rng(rngState);
else
    rng('shuffle');
end

runInfo.rngState     = rng;
runInfo.matlabVersion = version;
runInfo.intrvSize = intrvSize;  runInfo.SampleSize = SampleSize;
runInfo.targets = {AmpTargetsAll, KoTargetsAll};
solverToleranceReset = applySolverTolerance(options);     % added: also covers the static solves used for the amplification levels

drawStream = RandStream('mt19937ar');
drawStream.State = runInfo.rngState.State;      % the saved state fixes the sampling, whatever the dynamic runs consume

% added: the scoring uses the batch FVA amounts, so the FVA must not be switched off
if isfield(options,'runProductFVA') && ~options.runProductFVA
    error('testresultsHigherOrder:needsFVA','options.runProductFVA must be true: the scoring uses the batch FVA amounts.');
end

[Intervention,invType]= deal({});
[prdtMin,prdtMax,prdtMaxDiff,prdtMinDiff,totPrdtConc,totPrdtBatchConc,biomass1,biomass2,abundance] = deal([]);   % changed: totPrdtBatchConc added
MaxSize = 100; %Maximum target combinations to be assessed

%wild type FBA solutions
CommunityResultRaw = dFBAComFSEOF(model,options);
CommunityResultWT = compileComFSEOF(model,pairedModelInfo,options,CommunityResultRaw);
% added: a rejected community is returned as {} and cannot be used as the reference
if ~(isstruct(CommunityResultWT) && isfield(CommunityResultWT,'totPrdtBatchMaxConc'))
    error('testresultsHigherOrder:wildTypeRejected','The wild type was rejected by compileComFSEOF (no stationary phase, or a species below the cutoff), so the interventions cannot be compared with it.');
end
% added: wild-type reference for the report; columns are batch min (obligatory), realised amount, batch max (capacity)
runInfo.wildTypeBatch = [CommunityResultWT.totPrdtBatchMinConc, CommunityResultWT.totPrdtBatchConc, CommunityResultWT.totPrdtBatchMaxConc];

% changed: scoring uses the batch amounts (summed over the whole run), not the mean of the last five per-step amounts
MinMetWT = CommunityResultWT.totPrdtBatchMinConc;
MaxMetWT = CommunityResultWT.totPrdtBatchMaxConc;
% added: smallest batch amount (mmol/L) for an intervention to count. 0.01 is the old value, set for per-step amounts
batchThreshold = 0.01;
minTolerance = 1e-5;

%% Amp + KO
if intrvSize == 2
    inv=0; temp=0; stopLoop = false;
    %choose random targets
    randomIndices = randperm(drawStream, size(AmpTargetsAll, 1));
    AmpTargets = AmpTargetsAll(randomIndices, :);
    
    randomIndices = randperm(drawStream, size(KoTargetsAll, 1));
    KoTargets = KoTargetsAll(randomIndices, :);
    
    for i=1:length(AmpTargets)
        modeltest = model;
        modelMut = model; count=1;
        modelMut.c(:) = 0;
        modelMut.infoCom.spBm(:)=[];
        modelMut.indCom.spBm(:)=[];
        spIdx = find(contains(modelMut.infoCom.spAbbr, extractBefore( AmpTargets(i), '_')) == 1);
        modelMut.infoCom.spBm(spIdx) = AmpTargets(i);
        modelMut.indCom.spBm(spIdx) = find(strcmp(modelMut.rxns, AmpTargets(i)));
        modelMut.c(find(strcmp(modelMut.rxns, AmpTargets(i)))) = 1;
        
        MutResult = optimizeCbModel(modelMut, 'max', 'one');
        if MutResult.stat == 1 && MutResult.x(modelMut.indCom.spBm(spIdx))>1e-3
            modelAmp = changeRxnBounds(modeltest, AmpTargets(i), 0.5 * MutResult.x(modelMut.indCom.spBm(spIdx)) - 1e-3, 'l');
            modelAmp = changeRxnBounds(modelAmp, AmpTargets(i), 0.5 * MutResult.x(modelMut.indCom.spBm(spIdx)) + 1e-3, 'u');
        else
            count = 0;
            continue; %because one of the rxns can't be amplified
        end
        for j= 1:length(KoTargets)
            
            if count>0
                modeltest = modelAmp;
                modeltest = changeRxnBounds(modeltest, KoTargets(j), 0, 'b');
                
                TestResultRaw = dFBAComFSEOF(modeltest,options);
                TestResult = compileComFSEOF(modeltest,pairedModelInfo,options,TestResultRaw);
            else
                TestResultRaw = []; TestResult = [];
            end
            
            if ~isempty(TestResult) && count > 0
                inv=inv+1;
                biomass1(inv) = TestResult.biomass(1);
                biomass2(inv) = TestResult.biomass(2);
                abundance{inv} = TestResult.abundance;
                prdtMin(inv) = TestResult.totPrdtBatchMinConc;                       % changed: batch obligatory amount
                prdtMax(inv) = TestResult.totPrdtBatchMaxConc;                       % changed: batch capacity
                totPrdtConc(inv) = TestResult.totPrdtConc;
                totPrdtBatchConc(inv) = TestResult.totPrdtBatchConc;                 % added: realised amount over the batch
                prdtMaxDiff(inv) = TestResult.totPrdtBatchMaxConc - MaxMetWT;        % changed
                prdtMinDiff(inv) = TestResult.totPrdtBatchMinConc - MinMetWT;        % changed
                Intervention{inv} = [AmpTargets(i),KoTargets(j)];
                invType(inv) = {'AK'};
                
                
                condMax = (prdtMax(inv) > batchThreshold) && (prdtMax(inv) > MaxMetWT + 0.05*abs(MaxMetWT));   % changed: threshold is now a named variable
                condMin = (prdtMin(inv) > batchThreshold) && (prdtMin(inv) > MinMetWT + 0.05*abs(MinMetWT));
                condAbd = all(abundance{inv} > (options.abdCutoff/100));
                condNoConsumption = prdtMin(inv) >= -minTolerance;     
                
                if (condMax || condMin) && condAbd && condNoConsumption
                    temp=temp+1;
                    Result.Intervention(temp) = Intervention(inv);
                    
                    Result.prdtMin(temp)=prdtMin(inv);                 % batch obligatory amount (sum of the per-step FVA minima)
                    Result.prdtMax(temp)=prdtMax(inv);                 % batch capacity (sum of the per-step FVA maxima)
                    
                    Result.prdtMaxDiff(temp) = prdtMaxDiff(inv);
                    Result.prdtMinDiff(temp) = prdtMinDiff(inv);
                    Result.totPrdtConc(temp) = totPrdtConc(inv);
                    Result.totPrdtBatchConc(temp) = totPrdtBatchConc(inv);   % added: realised amount accumulated over the batch
                    
                    Result.mutantBiomass1(temp) = biomass1(inv);
                    Result.mutantBiomass2(temp) = biomass2(inv);
                    
                    Result.mutantAbundance(temp) = abundance(inv);
                    Result.invTypeMax(temp) = invType(inv);
                    
                    Result.RawAbd(temp) = 1 - abs(diff(abundance{inv}));
                    Result.RawPrdt(temp) = (options.ConcRangeWeights(1)*prdtMaxDiff(inv)) + (options.ConcRangeWeights(2)*prdtMinDiff(inv));
                    Result.RawBm(temp) = (biomass1(inv) + biomass2(inv)) / sum(CommunityResultWT.biomass);
                    clearAllMemoizedCaches
                end
            end
            if temp >= SampleSize
                stopLoop = true;
                break;
            elseif inv >= MaxSize
                stopLoop = true;
                break;
            end
        end
        if stopLoop
            break;
        end
    end
    
    if exist('Result','var')
    else
        Result = struct('Intervention', [], 'prdtMax', [], 'prdtMaxDiff', [],'prdtMin', [],'prdtMinDiff', [],'totPrdtConc',[],'totPrdtBatchConc',[],'mutantBiomass1', [], 'mutantBiomass2', [], 'mutantAbundance', [],'invTypeMax', [],'RawAbd', [],'RawPrdt', [],'RawBm', []);   % changed: totPrdtConc and totPrdtBatchConc added
    end
    
elseif intrvSize == 3
    %% AMP + KO + KO
    inv=0; stopLoop = false; temp=0; nSize=0;
    randomIndices = randperm(drawStream, size(AmpTargetsAll, 1));
    AmpTargets = AmpTargetsAll(randomIndices, :);
    
    randomIndices = randperm(drawStream, size(KoTargetsAll, 1));
    KoTargets = KoTargetsAll(randomIndices, :);
    
    for i=1:length(AmpTargets)
        modeltest=model;
        modelMut = model; count=1;
        modelMut.c(:) = 0;
        modelMut.infoCom.spBm(:)=[];
        modelMut.indCom.spBm(:)=[];
        spIdx = find(contains(modelMut.infoCom.spAbbr, extractBefore(AmpTargets(i), '_')) == 1);
        modelMut.infoCom.spBm(spIdx) = AmpTargets(i);
        modelMut.indCom.spBm(spIdx) = find(strcmp(modelMut.rxns, AmpTargets(i)));
        modelMut.c(find(strcmp(modelMut.rxns, AmpTargets(i)))) = 1;
        
        MutResult = optimizeCbModel(modelMut, 'max', 'one');
        if MutResult.stat == 1 && MutResult.x(modelMut.indCom.spBm(spIdx))>1e-3
            modelAmp = changeRxnBounds(modeltest, AmpTargets(i), 0.5 * MutResult.x(modelMut.indCom.spBm(spIdx)) - 1e-3, 'l');
            modelAmp = changeRxnBounds(modelAmp, AmpTargets(i), 0.5 * MutResult.x(modelMut.indCom.spBm(spIdx)) + 1e-3, 'u');
        else
            count =0;
            continue; %because one of the rxns can't be amplified
        end
        
        for j= 1:length(KoTargets)-1
            
            if count>0
                modeltest = modelAmp;
                modeltest = changeRxnBounds(modeltest,KoTargets(j:j+1),0,'b');
                
                TestResultRaw = dFBAComFSEOF(modeltest,options);
                TestResult = compileComFSEOF(modeltest,pairedModelInfo,options,TestResultRaw);
            else
                TestResultRaw = []; TestResult = [];
            end
            if ~isempty(TestResult)
                inv=inv+1;
                biomass1(inv) = TestResult.biomass(1);
                biomass2(inv) = TestResult.biomass(2);
                abundance{inv} = TestResult.abundance;
                prdtMin(inv) = TestResult.totPrdtBatchMinConc;                       % changed: batch obligatory amount
                prdtMax(inv) = TestResult.totPrdtBatchMaxConc;                       % changed: batch capacity
                totPrdtConc(inv) = TestResult.totPrdtConc;
                totPrdtBatchConc(inv) = TestResult.totPrdtBatchConc;                 % added: realised amount over the batch
                prdtMaxDiff(inv) = TestResult.totPrdtBatchMaxConc - MaxMetWT;        % changed
                prdtMinDiff(inv) = TestResult.totPrdtBatchMinConc - MinMetWT;        % changed
                Intervention{inv} = [AmpTargets(i),KoTargets(j),KoTargets(j+1)];
                invType(inv) = {'AKK'};
                
                condMax = (prdtMax(inv) > batchThreshold) && (prdtMax(inv) > MaxMetWT + 0.05*abs(MaxMetWT));   % changed: threshold is now a named variable
                condMin = (prdtMin(inv) > batchThreshold) && (prdtMin(inv) > MinMetWT + 0.05*abs(MinMetWT));
                condAbd = all(abundance{inv} > (options.abdCutoff/100));
                condNoConsumption = prdtMin(inv) >= -minTolerance;  
                
                if (condMax || condMin) && condAbd && condNoConsumption
                    temp=temp+1; nSize=nSize+1;
                    Result.Intervention(temp) = Intervention(inv);
                    Result.prdtMin(temp)=prdtMin(inv);
                    Result.prdtMax(temp)=prdtMax(inv);
                    Result.prdtMaxDiff(temp) = prdtMaxDiff(inv);
                    Result.prdtMinDiff(temp) = prdtMinDiff(inv);
                    Result.totPrdtConc(temp) = totPrdtConc(inv);
                    Result.totPrdtBatchConc(temp) = totPrdtBatchConc(inv);   % added
                    Result.mutantBiomass1(temp) = biomass1(inv);
                    Result.mutantBiomass2(temp) = biomass2(inv);
                    Result.mutantAbundance(temp) = abundance(inv);
                    Result.invTypeMax(temp) = invType(inv);
                    Result.RawAbd(temp) = 1 - abs(diff(abundance{inv}));
                    Result.RawPrdt(temp) = (options.ConcRangeWeights(1)*prdtMaxDiff(inv)) + (options.ConcRangeWeights(2)*prdtMinDiff(inv));
                    Result.RawBm(temp) = (biomass1(inv) + biomass2(inv)) / sum(CommunityResultWT.biomass);
                end
                clearAllMemoizedCaches
            end
            if nSize >= SampleSize
                stopLoop = true;
                break;
            elseif inv >= MaxSize
                stopLoop = true;
                break;
            end
        end
        if stopLoop
            break;
        end
    end
    
    %% AMP + AMP + KO
    stopLoop = false; nSize = 0; inv = 0;
    for i=1:length(AmpTargets)-1
        modeltest=model; count =1;
        
        %First amplification
        modelMut = model;
        modelMut.c(:) = 0;
        modelMut.infoCom.spBm(:)=[];
        modelMut.indCom.spBm(:)=[];
        spIdx = find(contains(modelMut.infoCom.spAbbr, extractBefore( AmpTargets(i), '_')) == 1);
        modelMut.infoCom.spBm(spIdx) = AmpTargets(i);
        modelMut.indCom.spBm(spIdx) = find(strcmp(modelMut.rxns, AmpTargets(i)));
        modelMut.c(find(strcmp(modelMut.rxns, AmpTargets(i)))) = 1;
        
        MutResult = optimizeCbModel(modelMut, 'max', 'one');
        if MutResult.stat == 1 && MutResult.x(modelMut.indCom.spBm(spIdx))>1e-3
            modelAmp = changeRxnBounds(modeltest, AmpTargets(i), 0.5 * MutResult.x(modelMut.indCom.spBm(spIdx)) - 1e-3, 'l');
            modelAmp = changeRxnBounds(modelAmp, AmpTargets(i), 0.5 * MutResult.x(modelMut.indCom.spBm(spIdx)) + 1e-3, 'u');
        else
            count=0;
            continue; %because one of the rxns can't be amplified
        end
        %second amplification
        modelMut = model;
        modelMut.c(:) = 0;
        modelMut.infoCom.spBm(:)=[];
        modelMut.indCom.spBm(:)=[];
        spIdx = find(contains(modelMut.infoCom.spAbbr, extractBefore( AmpTargets(i+1), '_')) == 1);
        modelMut.infoCom.spBm(spIdx) = AmpTargets(i+1);
        modelMut.indCom.spBm(spIdx) = find(strcmp(modelMut.rxns, AmpTargets(i+1)));
        modelMut.c(find(strcmp(modelMut.rxns, AmpTargets(i+1)))) = 1;
        
        MutResult = optimizeCbModel(modelMut, 'max', 'one');
        if MutResult.stat == 1 && MutResult.x(modelMut.indCom.spBm(spIdx))>1e-3 && count>0
            modelAmp = changeRxnBounds(modelAmp, AmpTargets(i+1), 0.5 * MutResult.x(modelMut.indCom.spBm(spIdx)) - 1e-3, 'l');
            modelAmp = changeRxnBounds(modelAmp, AmpTargets(i+1), 0.5 * MutResult.x(modelMut.indCom.spBm(spIdx)) + 1e-3, 'u');
        else
            count = 0;
            continue; %because one of the rxns can't be amplified
        end
        
        for j= 1:length(KoTargets)
            
            if count>0
                modeltest = modelAmp;
                modeltest = changeRxnBounds(modeltest,KoTargets(j),0,'b');
                
                TestResultRaw = dFBAComFSEOF(modeltest,options);
                TestResult = compileComFSEOF(modeltest,pairedModelInfo,options,TestResultRaw);
            else
                TestResult = [];
            end
            
            if ~isempty(TestResult) && count > 0
                inv=inv+1;
                biomass1(inv) = TestResult.biomass(1);
                biomass2(inv) = TestResult.biomass(2);
                abundance{inv} = TestResult.abundance;
                prdtMin(inv) = TestResult.totPrdtBatchMinConc;                       % changed: batch obligatory amount
                prdtMax(inv) = TestResult.totPrdtBatchMaxConc;                       % changed: batch capacity
                prdtMaxDiff(inv) = TestResult.totPrdtBatchMaxConc - MaxMetWT;        % changed
                prdtMinDiff(inv) = TestResult.totPrdtBatchMinConc - MinMetWT;        % changed
                totPrdtConc(inv) = TestResult.totPrdtConc;
                totPrdtBatchConc(inv) = TestResult.totPrdtBatchConc;                 % added: realised amount over the batch
                
                Intervention{inv} = [AmpTargets(i),AmpTargets(i+1),KoTargets(j)];
                invType(inv) = {'AAK'};
                
                condMax = (prdtMax(inv) > batchThreshold) && (prdtMax(inv) > MaxMetWT + 0.05*abs(MaxMetWT));   % changed: threshold is now a named variable
                condMin = (prdtMin(inv) > batchThreshold) && (prdtMin(inv) > MinMetWT + 0.05*abs(MinMetWT));
                condAbd = all(abundance{inv} > (options.abdCutoff/100));
                condNoConsumption = prdtMin(inv) >= -minTolerance;  
                
                if (condMax || condMin) && condAbd && condNoConsumption
                    temp=temp+1; nSize=nSize+1;
                    Result.Intervention(temp) = Intervention(inv);
                    Result.prdtMin(temp)=prdtMin(inv);
                    Result.prdtMax(temp)=prdtMax(inv);
                    Result.prdtMaxDiff(temp) = prdtMaxDiff(inv);
                    Result.prdtMinDiff(temp) = prdtMinDiff(inv);
                    Result.totPrdtConc(temp) = totPrdtConc(inv);
                    Result.totPrdtBatchConc(temp) = totPrdtBatchConc(inv);   % added
                    Result.mutantBiomass1(temp) = biomass1(inv);
                    Result.mutantBiomass2(temp) = biomass2(inv);
                    Result.mutantAbundance(temp) = abundance(inv);
                    Result.invTypeMax(temp) = invType(inv);
                    Result.RawAbd(temp) = 1 - abs(diff(abundance{inv}));
                    Result.RawPrdt(temp) = (options.ConcRangeWeights(1)*prdtMaxDiff(inv)) + (options.ConcRangeWeights(2)*prdtMinDiff(inv));
                    Result.RawBm(temp) = (biomass1(inv) + biomass2(inv)) / sum(CommunityResultWT.biomass);
                end
                clearAllMemoizedCaches
            end
            if nSize >= (SampleSize)
                stopLoop = true;
                break;
            elseif inv >= MaxSize
                stopLoop = true;
                break;
            end
        end
        if stopLoop
            break;
        end
    end
    
    if exist('Result','var')
    else
        Result = struct('Intervention', [], 'prdtMax', [], 'prdtMaxDiff', [],'prdtMin', [],'prdtMinDiff', [],'totPrdtConc',[],'totPrdtBatchConc',[],'mutantBiomass1', [], 'mutantBiomass2', [], 'mutantAbundance', [],'invTypeMax', [],'RawAbd', [],'RawPrdt', [],'RawBm', []);   % changed: totPrdtBatchConc added
    end
    
else
  error('intrvSize must be 2 or 3');  
end
end
