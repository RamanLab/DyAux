function [Result,runInfo] = testresultsSimilarTargets(model, pairedModelInfo, options, TargetRxns, invType,SampleSize,rngState)

%%%% Input and Output Parameters
% model: the GSMM with appropriate medium bounds applied
% ProductRxnsList: list of products for which the analysis is done
% TargetRxns: the potential amp/ko target to be tested
% invType: nature of intervention - amp/ko
% Result: array of intervention, min and max mutant flux of products, mutant
% biomass flux, wild-type product fluxes

% rngState (optional): a state saved from an earlier run, to reproduce it exactly

% restore a saved state, or start a fresh unpredictable one
if nargin >= 7 && ~isempty(rngState)
    rng(rngState);
else
    rng('shuffle');
end

runInfo.rngState     = rng;
runInfo.matlabVersion = version;

runInfo.SampleSize = SampleSize;  runInfo.invType = invType;
runInfo.targets = TargetRxns;     runInfo.solver = options.solver;
solverToleranceReset = applySolverTolerance(options);     % added: also covers the static solves used for the amplification levels

% added: the scoring uses the batch FVA amounts, so the FVA must not be switched off
if isfield(options,'runProductFVA') && ~options.runProductFVA
    error('testresultsSimilarTargets:needsFVA','options.runProductFVA must be true: the scoring uses the batch FVA amounts.');
end

drawStream = RandStream('mt19937ar');
drawStream.State = runInfo.rngState.State;      % the saved state fixes the sampling, whatever the dynamic runs consume

%Prdt conc for secreted metabolites in wild type
CommunityResultRaw = dFBAComFSEOF(model,options);
CommunityResultWT = compileComFSEOF(model,pairedModelInfo,options,CommunityResultRaw);
% added: a rejected community is returned as {} and cannot be used as the reference
if ~(isstruct(CommunityResultWT) && isfield(CommunityResultWT,'totPrdtBatchMaxConc'))
    error('testresultsSimilarTargets:wildTypeRejected','The wild type was rejected by compileComFSEOF (no stationary phase, or a species below the cutoff), so the interventions cannot be compared with it.');
end
% added: wild-type reference for the report; columns are batch min (obligatory), realised amount, batch max (capacity)
runInfo.wildTypeBatch = [CommunityResultWT.totPrdtBatchMinConc, CommunityResultWT.totPrdtBatchConc, CommunityResultWT.totPrdtBatchMaxConc];

% changed: scoring uses the batch amounts (summed over the whole run), not the mean of the last five per-step amounts
MinMetWT = CommunityResultWT.totPrdtBatchMinConc;
MaxMetWT = CommunityResultWT.totPrdtBatchMaxConc;
% added: smallest batch amount (mmol/L) for an intervention to count. 0.01 is the old value, set for per-step amounts
batchThreshold = 0.01;
minTolerance = 1e-5;

MaxSize=100; %Maximum target combinations to be assessed
temp=0;
runInfo.log = {};          % added: one row per tested combination

%% Amplification of target reactions
if strcmp(invType, 'amp')
    for intrvSize = 2:3
        count=1; nSize = 0;
        %generate random sample
        n = numel(TargetRxns);
        numTargets = min(MaxSize, nchoosek(n, intrvSize));
        combos = zeros(0, intrvSize);
        while size(combos,1) < numTargets
            c = sort(randperm(drawStream, n, intrvSize));
            if ~ismember(c, combos, 'rows')                  % skip duplicates
                combos(end+1,:) = c;
            end
        end
        AmpTargetsAll = TargetRxns(combos);                  % numTargets x intrvSize
        randOrder = 1:numTargets;
        runInfo.combos{intrvSize} = combos;      % added: the sampled positions
        
        % Preallocate arrays
        [biomass1, biomass2, prdtMin, prdtMax, prdtMinDiff, prdtMaxDiff,totPrdtConc,totPrdtBatchConc] = deal(zeros(1, numTargets));   % changed: totPrdtBatchConc added
        [abundance, Intervention, invTypeMax] = deal(cell(1, numTargets));
        
        % Loop for amplifications
        for i = 1:double(numTargets)
            modeltest = model; idx = randOrder(i);
            count=1; TestResultRaw = []; TestResult = [];
            skipOuter = false; %temp variable
            % Create mutant model for amplification
            for j=1: size(AmpTargetsAll,2)
                modelMut = model;
                modelMut.c(:) = 0;
                modelMut.infoCom.spBm(:)=[];
                modelMut.indCom.spBm(:)=[];
                spIdx = find(contains(modelMut.infoCom.spAbbr, extractBefore(AmpTargetsAll(idx,j), '_')) == 1);
                modelMut.infoCom.spBm(spIdx) = AmpTargetsAll(idx,j);
                modelMut.indCom.spBm(spIdx) = find(strcmp(modelMut.rxns, AmpTargetsAll(idx,j)));
                modelMut.c(find(strcmp(modelMut.rxns, AmpTargetsAll(idx,j)))) = 1;
                
                MutResult = optimizeCbModel(modelMut, 'max', 'one');
                if MutResult.stat == 1 && MutResult.x(modelMut.indCom.spBm(spIdx))>1e-3
                    modeltest = changeRxnBounds(modeltest, AmpTargetsAll(idx,j), 0.5 * MutResult.x(modelMut.indCom.spBm(spIdx)) - 1e-3, 'l');
                    modeltest = changeRxnBounds(modeltest, AmpTargetsAll(idx,j), 0.5 * MutResult.x(modelMut.indCom.spBm(spIdx)) + 1e-3, 'u');
                else
                    count = 0;
                    skipOuter = true; %because one of the rxns can't be amplified
                    break;
                end
            end
            if skipOuter
                runInfo.log(end+1,:) = {intrvSize, i, strjoin(AmpTargetsAll(idx,:),' + '), NaN, NaN, NaN, NaN, false, false, false};   % added: combination skipped, one target could not be amplified
                continue;
            end
            if count>0
                TestResultRaw = dFBAComFSEOF(modeltest, options);
                TestResult = compileComFSEOF(modeltest, pairedModelInfo, options, TestResultRaw);
            else
                TestResultRaw = []; TestResult = [];
            end
            if ~isempty(TestResult) && count>0
                biomass1(i) = TestResult.biomass(1);
                biomass2(i) = TestResult.biomass(2);
                prdtMin(i) = TestResult.totPrdtBatchMinConc;                       % changed: batch obligatory amount
                prdtMax(i) = TestResult.totPrdtBatchMaxConc;                       % changed: batch capacity
                prdtMaxDiff(i) = TestResult.totPrdtBatchMaxConc - MaxMetWT;        % changed
                prdtMinDiff(i) = TestResult.totPrdtBatchMinConc - MinMetWT;        % changed
                totPrdtConc(i) = TestResult.totPrdtConc;
                totPrdtBatchConc(i) = TestResult.totPrdtBatchConc;                 % added: realised amount over the batch
                abundance{i} = TestResult.abundance;
                Intervention{i} = AmpTargetsAll(idx,:);
                invTypeMax{i} = 'A';
            end
            
            condMax = (prdtMax(i) > batchThreshold) && (prdtMax(i) > MaxMetWT + 0.05*abs(MaxMetWT));   % changed: threshold is now a named variable
            condMin = (prdtMin(i) > batchThreshold) && (prdtMin(i) > MinMetWT + 0.05*abs(MinMetWT));
            condAbd = all(abundance{i} > (options.abdCutoff/100));
            condNoConsumption = prdtMin(i) >= -minTolerance;
            
            logAbd = abundance{i}; if numel(logAbd) < 2, logAbd = [NaN NaN]; end     % added: a rejected community has no abundance
            runInfo.log(end+1,:) = {intrvSize, i, strjoin(AmpTargetsAll(idx,:),' + '), prdtMin(i), prdtMax(i), logAbd(1), logAbd(2), condMax, condMin, condAbd};
            
            if (condMax || condMin) && condAbd && condNoConsumption
                temp = temp + 1; nSize = nSize + 1;
                Result.Intervention{temp} = Intervention{1,i};
                
                Result.prdtMax(temp) = prdtMax(i);                       % batch capacity (sum of the per-step FVA maxima)
                Result.prdtMin(temp) = prdtMin(i);                       % batch obligatory amount (sum of the per-step FVA minima)
                
                Result.prdtMaxDiff(temp) = prdtMaxDiff(i);
                Result.prdtMinDiff(temp) = prdtMinDiff(i);
                Result.totPrdtConc(temp) = totPrdtConc(i);
                Result.totPrdtBatchConc(temp) = totPrdtBatchConc(i);     % added: realised amount accumulated over the batch
                
                Result.mutantBiomass1(temp) = biomass1(i);
                Result.mutantBiomass2(temp) = biomass2(i);
                
                Result.mutantAbundance(temp) = abundance(i);
                Result.invTypeMax(temp) = invTypeMax(i);
                
                Result.RawAbd(temp) = 1 - abs(diff(abundance{i}));
                Result.RawPrdt(temp) = (options.ConcRangeWeights(1)*prdtMaxDiff(i)) + (options.ConcRangeWeights(2)*prdtMinDiff(i));
                Result.RawBm(temp) = (biomass1(i) + biomass2(i)) / sum(CommunityResultWT.biomass);
            end
            if nSize >= SampleSize
                break;
            end
        end
        
    end
    
    %% Deletion of target reactions
elseif strcmp(invType, 'ko')
    for intrvSize = 2:3
        TestResult=[];nSize = 0;
        %generate random sample
        n = numel(TargetRxns);
        numTargets = min(MaxSize, nchoosek(n, intrvSize));
        combos = zeros(0, intrvSize);
        while size(combos,1) < numTargets
            c = sort(randperm(drawStream, n, intrvSize));
            if ~ismember(c, combos, 'rows')                  % skip duplicates
                combos(end+1,:) = c;
            end
        end
        KoTargetsAll = TargetRxns(combos);                  % numTargets x intrvSize
        randOrder = 1:numTargets;
        
        % Preallocate arrays
        [biomass1, biomass2, prdtMin, prdtMax, prdtMinDiff, prdtMaxDiff,totPrdtConc,totPrdtBatchConc] = deal(zeros(1, numTargets));   % changed: totPrdtBatchConc added
        [abundance, Intervention, invTypeMax] = deal(cell(1, numTargets));
        
        for i = 1:numTargets
            idx = randOrder(i);
            
            % Create mutant model for knockout
            modeltest = changeRxnBounds(model, KoTargetsAll(idx,:), 0, 'b');
            TestResultRaw = dFBAComFSEOF(modeltest, options);
            TestResult = compileComFSEOF(modeltest, pairedModelInfo, options, TestResultRaw);
            
            if ~isempty(TestResult)
                biomass1(i) = TestResult.biomass(1);
                biomass2(i) = TestResult.biomass(2);
                prdtMin(i) = TestResult.totPrdtBatchMinConc;                       % changed: batch obligatory amount
                prdtMax(i) = TestResult.totPrdtBatchMaxConc;                       % changed: batch capacity
                prdtMaxDiff(i) = TestResult.totPrdtBatchMaxConc - MaxMetWT;        % changed
                prdtMinDiff(i) = TestResult.totPrdtBatchMinConc - MinMetWT;        % changed
                totPrdtConc(i) = TestResult.totPrdtConc;
                totPrdtBatchConc(i) = TestResult.totPrdtBatchConc;                 % added: realised amount over the batch
                abundance{i} = TestResult.abundance;
                Intervention{i} = KoTargetsAll(idx,:);
                invTypeMax{i} = 'K';
            end
            condMax = (prdtMax(i) > batchThreshold) && (prdtMax(i) > MaxMetWT + 0.05*abs(MaxMetWT));   % changed: threshold is now a named variable
            condMin = (prdtMin(i) > batchThreshold) && (prdtMin(i) > MinMetWT + 0.05*abs(MinMetWT));
            condAbd = all(abundance{i} > (options.abdCutoff/100));
            condNoConsumption = prdtMin(i) >= -minTolerance;
            
            if (condMax || condMin) && condAbd && condNoConsumption
                temp = temp + 1; nSize = nSize + 1;
                Result.Intervention{temp} = Intervention{1,i};
                
                Result.prdtMax(temp) = prdtMax(i);                       % batch capacity (sum of the per-step FVA maxima)
                Result.prdtMin(temp) = prdtMin(i);                       % batch obligatory amount (sum of the per-step FVA minima)
                
                Result.prdtMaxDiff(temp) = prdtMaxDiff(i);
                Result.prdtMinDiff(temp) = prdtMinDiff(i);
                Result.totPrdtConc(temp) = totPrdtConc(i);
                Result.totPrdtBatchConc(temp) = totPrdtBatchConc(i);     % added: realised amount accumulated over the batch
                
                Result.mutantBiomass1(temp) = biomass1(i);
                Result.mutantBiomass2(temp) = biomass2(i);
                
                Result.mutantAbundance(temp) = abundance(i);
                Result.invTypeMax(temp) = invTypeMax(i);
                
                Result.RawAbd(temp) = 1 - abs(diff(abundance{i}));
                Result.RawPrdt(temp) = (options.ConcRangeWeights(1)*prdtMaxDiff(i)) + (options.ConcRangeWeights(2)*prdtMinDiff(i));
                Result.RawBm(temp) = (biomass1(i) + biomass2(i)) / sum(CommunityResultWT.biomass);
            end
            if nSize >= SampleSize
                break;
            end
        end
        
    end
end

%% compile results
if exist('Result','var')
else
    Result = struct('Intervention', [], 'prdtMax', [], 'prdtMaxDiff', [],'prdtMin', [],'prdtMinDiff', [],'totPrdtConc',[],'totPrdtBatchConc',[], 'mutantBiomass1', [], 'mutantBiomass2', [], 'mutantAbundance', [],'invTypeMax', [],'RawAbd', [],'RawPrdt', [],'RawBm', []);   % changed: totPrdtBatchConc added
end
runInfo.nFound = temp;
runInfo.combosTried = numTargets;
clearAllMemoizedCaches;
end
