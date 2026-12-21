%% runs dynamic flux balance analysis for a community
%this gives the raw concentrations and are compiled based on abundance
%cutoff by the compileCom function
%% uses fastFVA function - use fluxVariability for other solvers
function [result] = dFBAComFSEOF(model,options)

% medium_nutrient: change in medium at each time step
% biomassarr: change in biomass at each time step
% mu_est:growth rate at each time step
% solnstat: array of solution stat (returns 1 if feasible and 0 otherwise)
% solnarr: array of all fluxes
% bioAdded: biomass added due to growth at each time step
% timearr: array of timeSteps
% prdtID: Product reaction numbers
% prdtRxns: Product reaction names
% modelName: Community model name

% crossFedPoolArr: concentration of each non-medium metabolite in the shared pool at each time step
% crossFedPoolNames: names of those metabolites
% exchangeAmountArr: amount exchanged by each species (mmol/L), metabolites x species x time steps
% massBalanceError: largest gap between species-level and community-level exchange in a step
% lowestConcentration: lowest concentration in a step, before anything is reset to zero
% thresholdRemoved: medium removed by the minConc threshold in a step

% CrossMets: cross-feeding of each product in each time step, positive when organism 1 supplies organism 2
% prdtFBAConc1, prdtFBAConc2: amount of each product exchanged by organism 1 and 2 in each time step (positive = secreted)
% totPrdtFBAConc: sum of the two
% sameStepCrossArr, delayedCrossArr: amount (mmol/L) each species took up from the other species, metabolites x species x time steps
%                      (same step = secreted and taken up within the step; delayed = taken from the pool, secreted earlier by the other species)
% selfReuseArr:        amount each species took up again from its own earlier secretion (not counted as cross-feeding)
% crossFedPoolOriginArr: the pool of each non-medium metabolite split by the species that secreted it
% crossFeed1to2Arr, crossFeed2to1Arr: cross-feeding of each product in each step, by direction
% crossFeedSummary:    totals over the run and whether cross-feeding occurred substantially
% parsimoniousFallbackCount: number of steps in which the flux-minimisation (L1) step failed or raised a solver error and the plain solution was used   
% lastParsimonyError:  message of the last solver error raised by the L1 step (empty if none was raised)                                               


% options (all optional):
%   runProductFVA:       false skips the FVA of the products (default true, needed for FSEOF)
%   parsimoniousFBA:     false uses a single plain FBA per time step (default true)
%   crossFedVmax, crossFedKm: uptake kinetics of the non-medium metabolites
%                        (default: the mean of options.Vmax and options.Km)
%   crossFeedMinAmount:  total amount (mmol/L) over the run above which cross-feeding is called substantial (default 1e-3)
%   blockUptakeRxns:     reactions whose uptake is blocked (lb = 0)
%   knockRxns:           reactions with no flux at all (lb = ub = 0)
%   blockSecretionRxns:  reactions that can still take up but cannot secrete (ub = 0)
%% to initiate necessary arrays
result = struct;
minConc = 0.0001; %the minimal detectable concentration in medium
temp = 0; %iteration number through timeSteps
solverToleranceReset = applySolverTolerance(options);

%% optional settings (the defaults keep the behaviour of the FSEOF runs)
runProductFVA = ~isfield(options,'runProductFVA') || options.runProductFVA;
parsimoniousFBA = ~isfield(options,'parsimoniousFBA') || options.parsimoniousFBA;
crossFedVmax = mean(options.Vmax(:));   % same kinetics as the medium unless given
crossFedKm = mean(options.Km(:));
if isfield(options,'crossFedVmax') && ~isempty(options.crossFedVmax), crossFedVmax = options.crossFedVmax; end
if isfield(options,'crossFedKm') && ~isempty(options.crossFedKm), crossFedKm = options.crossFedKm; end
crossMetsThreshold = 1e-7;   % smallest exchanged amount (mmol/L) counted in CrossMets, as in dFBAComCross
crossFeedMinAmount = 1e-3;   % mmol/L over the whole run
if isfield(options,'crossFeedMinAmount') && ~isempty(options.crossFeedMinAmount), crossFeedMinAmount = options.crossFeedMinAmount; end

%to monitor how the medium changes over time
%array of nutrient concentrations across timeSteps
medium_nutrient = zeros(length(options.initMedium),round(options.maxTime/options.delt,0));
medium = options.initMedium; %to set initial state of medium
medium_nutrient(:,1) = medium;

%array of biomass, added biomass and growth rate across timeSteps
biomass = zeros(length(model.infoCom.spName),1);
[biomassarr,biomass_added,mu_est] = deal(zeros(length(options.initBiomass),round(options.maxTime/options.delt,0)));
biomassarr(:,1) = biomass;  

% community-level FVA of products (EXcom), amount per time step
[totPrdtFVAMinConc, totPrdtFVAMaxConc] = deal(zeros(length(options.Products), round(options.maxTime/options.delt,0)));

%time and solution.stat arrays
[timearr,statarr] = deal(zeros(1,round(options.maxTime/options.delt,0)));
infeasibleCount=0; %to keep track of infeasible solutions
parsimoniousFallbackCount = 0;   % steps in which the flux-minimisation step failed and the plain solution was used
lastParsimonyError = '';    

%initiate biomass
biomass(:) = options.initBiomass;

for i=1:length(model.infoCom.spName)
    model.lb(nonzeros(model.indCom.EXsp(:,i)))=-1000;
    model.ub(nonzeros(model.indCom.EXsp(:,i)))=1000;
end

nSteps = round(options.maxTime/options.delt,0);
solnarr = zeros(size(model.S,2), nSteps);      
nSp = length(model.infoCom.spName);  nP = length(options.Products);
pool = zeros(nP,1);  prdtConc = zeros(nP,nSteps);
prdtCom = zeros(nP,1);
ec = nonzeros(model.indCom.EXcom(:));

for k = 1:nP
    q = find(contains(model.rxns(ec), options.Products(k)),1);
    if ~isempty(q), prdtCom(k) = ec(q); end
end
medExc = intersect(nonzeros(model.indCom.EXsp(:)), find(ismember(model.rxns,findRxnsFromMets(model,options.mediumMets))));
exc = unique(nonzeros(model.indCom.EXcom(:)));  loopTol = 1e-5;

%% for mass conservation: bookkeeping for every exchanged metabolite
% rows of model.indCom.EXcom and model.indCom.EXsp follow the order of the community metabolites
communityMets = model.mets(model.indCom.Mcom);
nCommunityMets = length(communityMets);
[~,mediumPosition] = ismember(options.mediumMets, communityMets);        % row of each medium metabolite
[~,productPosition] = ismember(prdtCom(prdtCom>0), model.indCom.EXcom);  % row of each product
mediumFound = mediumPosition(mediumPosition>0);
% products are tracked in the pool like the other non-medium metabolites, so an organism
% can take a product up again whenever its network can use it (flux balance decides that)
crossFedPosition = setdiff(1:nCommunityMets, mediumFound(:));
crossFedPool = zeros(length(crossFedPosition),1);                        % mmol/L, every pool starts empty
crossFedPoolArr = zeros(length(crossFedPosition),nSteps);
exchangeAmountArr = zeros(nCommunityMets,nSp,nSteps);                    % mmol/L exchanged by each species in each step
[massBalanceError,lowestConcentration] = deal(nan(1,nSteps));
thresholdRemoved = zeros(1,nSteps);

%% product amounts of each organism, and cross-feeding
productRow = zeros(nP,1);                        % row of each product among the community metabolites, 0 if not found
productRow(prdtCom>0) = productPosition;
prdtID = zeros(nP,nSp);  prdtRxns = cell(nP,nSp);
[prdtFBAConc1,prdtFBAConc2,CrossMets] = deal(zeros(nP,nSteps));
for k = 1:nP
    for speciesIndex = 1:nSp
        if productRow(k) > 0 && model.indCom.EXsp(productRow(k),speciesIndex) > 0
            prdtID(k,speciesIndex) = productRow(k);
            prdtRxns(k,speciesIndex) = model.infoCom.EXsp(productRow(k),speciesIndex);
        end
    end
end
crossFedPoolOrigin = zeros(length(crossFedPosition),nSp);        % mmol/L in the pool, kept by the species that secreted it
crossFedPoolOriginArr = zeros(length(crossFedPosition),nSp,nSteps);
[sameStepCrossArr,delayedCrossArr,selfReuseArr] = deal(zeros(length(crossFedPosition),nSp,nSteps));   % indexed by the species that takes up
[crossFeed1to2Arr,crossFeed2to1Arr] = deal(zeros(nP,nSteps));

% the uptake rate of an organism from a non-medium metabolite is limited by Vmax (mmol/gDW/h)
for crossFedIndex = 1:length(crossFedPosition)
    for speciesIndex = 1:nSp
        speciesRxn = model.indCom.EXsp(crossFedPosition(crossFedIndex),speciesIndex);
        if speciesRxn > 0
            model.lb(speciesRxn) = -crossFedVmax;
        end
    end
end

communityLbInput = model.lb(model.indCom.EXcom);

%% lookups that do not change between time steps are done here
nMediumMets = length(options.mediumMets);
mediumRxnIndices = find(ismember(model.rxns,findRxnsFromMets(model,options.mediumMets)));   % all medium reactions
mediumExcRxns = cell(1,nSp);                         % per species, its exchange reactions of the medium metabolites
for i = 1:nSp
    mediumExcRxns{i} = intersect(model.indCom.EXsp(:,i),mediumRxnIndices);
end
mediumExchangeRxns = cell(nMediumMets,nSp);          % per medium metabolite and species
mediumCommunityRxns = cell(nMediumMets,1);           % per medium metabolite, its community exchange
for m = 1:nMediumMets
    rxnsOfMetabolite = find(ismember(model.rxns,findRxnsFromMets(model,options.mediumMets(m))));
    mediumCommunityRxns{m} = intersect(model.indCom.EXcom,rxnsOfMetabolite);
    for i = 1:nSp
        mediumExchangeRxns{m,i} = intersect(model.indCom.EXsp(:,i),rxnsOfMetabolite);
    end
end
crossFedExcRxns = cell(length(crossFedPosition),nSp);   % per cross-fed metabolite and species
for crossFedIndex = 1:length(crossFedPosition)
    for i = 1:nSp
        crossFedExcRxns{crossFedIndex,i} = nonzeros(model.indCom.EXsp(crossFedPosition(crossFedIndex),i));
    end
end
weightIndexOfSpecies = cell(1,nSp);                  % position of each species' exchange entries in S
for k = 1:nSp
    has = model.indCom.EXsp(:,k) > 0;
    weightIndexOfSpecies{k} = sub2ind(size(model.S),model.indCom.Mcom(has),model.indCom.EXsp(has,k));
end

%% dynamic FBA
for timeStep = 1:nSteps
    tcurr = timeStep*options.delt;
    temp = temp+1; %iteration number
    timearr(temp) = tcurr;
    %estimating medium consumption
    for i = 1:length(options.mediumMets)
        uptake = computeUptake(options.mediumMets(i), medium_nutrient(i), mediumExcRxns(1,:), model, biomass, options.Vmax(i), options.Km(i), options.delt);
        if temp>1
            uptake = computeUptake(options.mediumMets(i), medium_nutrient(i,temp-1), mediumExcRxns(1,:), model, biomass, options.Vmax(i), options.Km(i), options.delt);
        end
        for j = 1:length(biomass)
            mediumExchange = mediumExchangeRxns{i,j};
            %update model bounds with computed uptake
            if ~isempty(mediumExchange)
                if medium(i) <= 0
                    model.lb(mediumExchange) = 0;
                elseif ~isempty(uptake) && length(uptake)==length(biomass) && biomass(j) > 0
                    model.lb(mediumExchange) = -uptake(j)/(biomass(j)*options.delt);
                end
            end
        end
    end

    Bt = sum(biomass);
    %check for zero biomass
    if Bt <= 0
        statarr(temp) = 0;
        mu_est(:,temp) = NaN;
        solnarr(:,temp) = NaN;
        biomassarr(:,temp) = biomass;
        medium_nutrient(:,temp) = medium;
        crossFedPoolArr(:,temp) = crossFedPool;
        crossFedPoolOriginArr(:,:,temp) = crossFedPoolOrigin;
        prdtConc(:,temp) = pool;
        continue
    end
    
    % the community lower bound of each medium metabolite follows the concentration present.
    % mmol/L divided by (gDW/L x h) gives mmol/gDW/h, per gDW of total biomass, like the community flux.
    for mediumIndex = 1:length(options.mediumMets)
        mediumCommunityRxn = mediumCommunityRxns{mediumIndex};
        if ~isempty(mediumCommunityRxn)
            model.lb(mediumCommunityRxn) = -medium(mediumIndex)/(Bt*options.delt);
        end
    end
    for k = 1:nSp
        model.S(weightIndexOfSpecies{k}) = biomass(k)/Bt;
    end
    
    % a species with no biomass is taken out of the optimisation, because its weight in the [u] balance
    % is 0 and it could otherwise take up nutrients without limit
    for absentSpecies = find(biomass(:)' <= 0)
        model.lb(model.indCom.rxnSps == absentSpecies) = 0;
        model.ub(model.indCom.rxnSps == absentSpecies) = 0;
    end

    % For mass conservation
    for crossFedIndex = 1:length(crossFedPosition)
        metaboliteRow = crossFedPosition(crossFedIndex);
        if communityLbInput(metaboliteRow) ~= 0
            continue   % this bound was set by the caller (FSEOF enforces the product flux), keep it
        end
        excRxnsOfMetabolite = crossFedExcRxns(crossFedIndex,:);
        poolUptake = computeUptake(communityMets(metaboliteRow), crossFedPool(crossFedIndex), excRxnsOfMetabolite, model, biomass, crossFedVmax, crossFedKm, options.delt);
        model.lb(model.indCom.EXcom(metaboliteRow)) = -sum(poolUptake)/(Bt*options.delt);
    end
    % optional block of uptake (lb = 0) and/or all flux (lb = ub = 0) of chosen exchanges
    if isfield(options,'blockUptakeRxns') && ~isempty(options.blockUptakeRxns)
        model.lb(options.blockUptakeRxns) = 0;      % species can still secrete, not take up
    end
    if isfield(options,'knockRxns') && ~isempty(options.knockRxns)
        model.lb(options.knockRxns) = 0;            % species can neither take up
        model.ub(options.knockRxns) = 0;            % nor secrete
    end
    if isfield(options,'blockSecretionRxns') && ~isempty(options.blockSecretionRxns)
        model.ub(options.blockSecretionRxns) = 0;   % species can still take up, not secrete
    end
    %standard FBA of model with L1 normalisation
    s0 = optimizeCbModel(model,'max');

    if s0.stat==1 && parsimoniousFBA          % changed: the L1 step can be switched off
        m2 = model;  idx = find(model.c);
        m2.lb(idx) = 0.999*s0.x(idx);          % small slack avoids infeasibility
        try
            solution = optimizeCbModel(m2,'max','one');
        catch errorInfo
            % when the solver's residual check raised an error (not just a bad status), use the plain solution
            solution = s0;
            parsimoniousFallbackCount = parsimoniousFallbackCount + 1;
            lastParsimonyError = errorInfo.message;
        end
        if solution.stat~=1                    % fall back to plain FBA
            solution = s0;
            parsimoniousFallbackCount = parsimoniousFallbackCount + 1;   
        end
    else
        solution = s0;
    end

    if solution.stat==1 && all(solution.x(model.indCom.spBm) < 1e-3)
        mz = model;  mz.lb(medExc) = 0;           % no medium uptake without growth
        solution = optimizeCbModel(mz,'max');     % infeasible if ATPM can't be met -> counted as infeasible
    end
    if solution.stat==1 && any(abs(solution.x)>loopTol) && sum(abs(solution.x(exc)))<loopTol
        solution.stat = 0;
    end
    if solution.stat ~= 1, infeasibleCount = infeasibleCount + 1; end
    grow = (solution.stat==1 && infeasibleCount<8);

    % added for mass conservation: amount (mmol/L) each species exchanges in this step =
    % flux (mmol/gDW/h) x biomass at the start of the step (gDW/L) x time step (h)
    speciesAmount = zeros(nCommunityMets,nSp);
    if grow
        for speciesIndex = 1:nSp
            hasExchange = model.indCom.EXsp(:,speciesIndex) > 0;
            speciesAmount(hasExchange,speciesIndex) = solution.x(model.indCom.EXsp(hasExchange,speciesIndex))*biomass(speciesIndex)*options.delt;
        end
        exchangeAmountArr(:,:,temp) = speciesAmount;
        % the community exchange flux (per gDW of total biomass) must agree with the sum over species
        massBalanceError(temp) = max(abs(sum(speciesAmount,2) - solution.x(model.indCom.EXcom)*Bt*options.delt));

        % For every non-medium metabolite. The amount a species takes up in this step is
        %   - what another species secreted in this same step (same step)
        %   - what it takes from the pool, secreted earlier by the other species (delayed)
        %   - what it takes from the pool, secreted earlier by itself (self-reuse, not cross-feeding)
        % The pool is assumed to be well mixed: a draw takes from each species' share in proportion to its size.
        for crossFedIndex = 1:length(crossFedPosition)
            amountOfSpecies = speciesAmount(crossFedPosition(crossFedIndex),:);   % + secreted, - taken up
            secretedAmount = max(amountOfSpecies,0);
            takenAmount = max(-amountOfSpecies,0);
            totalSecreted = sum(secretedAmount);
            totalTaken = sum(takenAmount);
            if totalTaken > 0
                passedOn = min(totalSecreted,totalTaken);       % secreted and taken up within the step
                sameStepCrossArr(crossFedIndex,:,temp) = passedOn*takenAmount/totalTaken;
                fromPool = takenAmount*max(totalTaken-totalSecreted,0)/totalTaken;   % what each species still needs
                poolOrigin = crossFedPoolOrigin(crossFedIndex,:);
                poolTotal = sum(poolOrigin);
                if poolTotal > 0 && any(fromPool > 0)
                    delayedCrossArr(crossFedIndex,:,temp) = fromPool.*(poolTotal-poolOrigin)/poolTotal;
                    selfReuseArr(crossFedIndex,:,temp) = fromPool.*poolOrigin/poolTotal;
                    crossFedPoolOrigin(crossFedIndex,:) = max(poolOrigin - sum(fromPool)*poolOrigin/poolTotal,0);
                end
            end
            if totalSecreted > totalTaken      % surplus goes into the pool, under the species that secreted it
                crossFedPoolOrigin(crossFedIndex,:) = crossFedPoolOrigin(crossFedIndex,:) + secretedAmount*(totalSecreted-totalTaken)/totalSecreted;
            end
        end

        % cross-feeding of each product, counting only transfer between the two species
        if nSp == 2
            for k = 1:nP
                if productRow(k) > 0
                    poolRowIndex = find(crossFedPosition == productRow(k));
                    amountOfSpecies = speciesAmount(productRow(k),:);
                    takenAmount = max(-amountOfSpecies,0);
                    receivedFromOther = zeros(1,2);
                    if sum(takenAmount) > 0
                        receivedFromOther = min(sum(max(amountOfSpecies,0)),sum(takenAmount))*takenAmount/sum(takenAmount);   % same step
                    end
                    if ~isempty(poolRowIndex)
                        receivedFromOther = receivedFromOther + reshape(delayedCrossArr(poolRowIndex,:,temp),1,2);   % delayed, through the pool
                    end
                    prdtFBAConc1(k,temp) = amountOfSpecies(1);
                    prdtFBAConc2(k,temp) = amountOfSpecies(2);
                    crossFeed1to2Arr(k,temp) = receivedFromOther(2);
                    crossFeed2to1Arr(k,temp) = receivedFromOther(1);
                    if crossFeed1to2Arr(k,temp) >= crossMetsThreshold && crossFeed1to2Arr(k,temp) >= crossFeed2to1Arr(k,temp)
                        CrossMets(k,temp) = crossFeed1to2Arr(k,temp);      % species 1 supplies species 2
                    elseif crossFeed2to1Arr(k,temp) >= crossMetsThreshold
                        CrossMets(k,temp) = -crossFeed2to1Arr(k,temp);     % species 2 supplies species 1
                    end
                end
            end
        end
    end

    %% FVA of products on the community exchange (EXcom), once per time step
    if runProductFVA && grow && Bt > 0          % changed: the FVA can be switched off
        for k = 1:nP
            if prdtCom(k) > 0
                comRxn = model.rxns(prdtCom(k));
                if strcmp(options.solver, 'ibm_cplex')
                    [minFlux, maxFlux] = fastFVA(model, 90, 'max', 'ibm_cplex', comRxn);
                else
                    [minFlux, maxFlux] = fluxVariability(model, 90, 'max', comRxn);
                end
                % EXcom flux is per gDW of total community biomass, so scale by Bt
                if ~isempty(minFlux) && ~isnan(minFlux(1))
                    totPrdtFVAMinConc(k,temp) = minFlux(1)*Bt*options.delt;
                end
                if ~isempty(maxFlux) && ~isnan(maxFlux(1))
                    totPrdtFVAMaxConc(k,temp) = maxFlux(1)*Bt*options.delt;
                end
            end
        end
    end

    %% to update the concentration of all media components
    for m = 1:length(options.mediumMets)
        if grow
            for i = 1:nSp
                rx = mediumExchangeRxns{m,i};
                if ~isempty(rx) && biomass(i) > 0
                    medium(m) = medium(m) + solution.x(rx) * biomass(i) * options.delt;
                end
            end
        end
    end
    % added for mass conservation: surplus secretion goes into the pool of the metabolite, a net uptake leaves it
    if grow
        crossFedPool = crossFedPool + sum(speciesAmount(crossFedPosition,:),2);
    end
    lowestConcentration(temp) = min([medium(:); crossFedPool(:)]);   % before anything is reset to zero
    crossFedPool = max(crossFedPool,0);   % only removes solver noise; the pool bound set before the solve prevents a real overdraw
    crossFedPoolArr(:,temp) = crossFedPool;

    % keep the origin of the pool consistent with the pool after clipping
    originSum = sum(crossFedPoolOrigin,2);
    originScale = ones(size(originSum));
    originScale(originSum > 0) = crossFedPool(originSum > 0)./originSum(originSum > 0);
    crossFedPoolOrigin = crossFedPoolOrigin.*originScale;
    crossFedPoolOriginArr(:,:,temp) = crossFedPoolOrigin;
    
    %% set all medium components that have fallen below a threshold value to zero, to avoid solver problems with very small values
    for m = 1: length(options.mediumMets)
        if medium(m) <= minConc
            thresholdRemoved(temp) = thresholdRemoved(temp) + max(medium(m),0);   
            medium(m)=0;
        end
    end
    % change in media components and biomass with time
    medium_nutrient(:,temp) = medium;
    if grow && sum(biomass) > 0
        for k = 1:nP
            if prdtCom(k) > 0
                pool(k) = max(pool(k) + solution.x(prdtCom(k))*Bt*options.delt, 0);
            end
        end
    end
    prdtConc(:,temp) = pool;

    %% update biomass and growth rates
    for i=1:length(biomass)
        statarr(temp) = solution.stat;

        if biomass(i)==0 && solution.stat==1
            biomass_added(i,temp) = 0;
        else
            if grow
                biomass_added(i,temp) = solution.x(model.indCom.spBm(i))*biomass(i)*options.delt;
                mu_est(i,temp) = biomass_added(i,temp)/(biomass(i)*options.delt);
                solnarr(:,temp) = solution.x;
            else
                biomass_added(i,temp)=0;
                mu_est(i,temp) = NaN;
                solnarr(:,temp)= NaN;
            end
        end

        biomass(i) = biomass(i) + biomass_added(i,temp);
        biomassarr(i,temp) = biomass(i);

    end

end

%% summary of the cross-species feeding of the non-medium metabolites over the whole run
% received by species j = taken up by j from another species, in the same step or later through the pool
sameStepReceived = reshape(sum(sameStepCrossArr,3),length(crossFedPosition),nSp);
delayedReceived = reshape(sum(delayedCrossArr,3),length(crossFedPosition),nSp);
selfReuseReceived = reshape(sum(selfReuseArr,3),length(crossFedPosition),nSp);
crossFeedSummary.metabolites = communityMets(crossFedPosition);
crossFeedSummary.sameStepReceived = sameStepReceived;        
crossFeedSummary.delayedReceived = delayedReceived;
crossFeedSummary.selfReuse = selfReuseReceived;              % not counted as cross-feeding
crossFeedSummary.sameStepOccurs = any(sameStepReceived >= crossFeedMinAmount,2);
crossFeedSummary.delayedOccurs = any(delayedReceived >= crossFeedMinAmount,2);
crossFeedSummary.crossFeedOccurs = crossFeedSummary.sameStepOccurs | crossFeedSummary.delayedOccurs;

%% update results
result.medium_nutrient = medium_nutrient;
result.biomassarr = biomassarr;
result.mu_est = mu_est;  result.solnstat = statarr;
result.bioAdded = biomass_added;
result.timearr = timearr; result.solnarr = solnarr;
result.totPrdtFVAMinConc = totPrdtFVAMinConc;
result.totPrdtFVAMaxConc = totPrdtFVAMaxConc;
result.modelName = model.description;
result.prdtConc = prdtConc;
result.crossFedPoolArr = crossFedPoolArr;  result.crossFedPoolNames = communityMets(crossFedPosition);
result.exchangeAmountArr = exchangeAmountArr;
result.massBalanceError = massBalanceError;  result.lowestConcentration = lowestConcentration;
result.thresholdRemoved = thresholdRemoved;
result.CrossMets = CrossMets;
result.prdtFBAConc1 = prdtFBAConc1; result.prdtFBAConc2 = prdtFBAConc2;
result.totPrdtFBAConc = prdtFBAConc1 + prdtFBAConc2;
result.prdtID = prdtID; result.prdtRxns = prdtRxns;
result.sameStepCrossArr = sameStepCrossArr;  result.delayedCrossArr = delayedCrossArr;  result.selfReuseArr = selfReuseArr;
result.crossFedPoolOriginArr = crossFedPoolOriginArr;
result.crossFeed1to2Arr = crossFeed1to2Arr;  result.crossFeed2to1Arr = crossFeed2to1Arr;
result.crossFeedSummary = crossFeedSummary;
result.parsimoniousFallbackCount = parsimoniousFallbackCount;   
result.lastParsimonyError = lastParsimonyError;      
end
