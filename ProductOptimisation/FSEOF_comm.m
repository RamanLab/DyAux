%FSEOF
function [FluxMatrix, IncFlux, DecFlux] = FSEOF_comm (model,pairedModelInfo,TargetRxn,eliListInc,eliListDec,options)
solverToleranceReset = applySolverTolerance(options);

options.runProductFVA = false;      % FSEOF uses only the fluxes
options.Products = TargetRxn;       % track only the product under study

allResults = dFBAComFSEOF(model,options); 
CommunityResults = compileComFSEOF(model,pairedModelInfo,options,allResults);

%to change objective of model
modelPrdt=model;

% as dFBAComFSEOF does at every step, so the static maximum is on the same basis
initialBiomassTotal = sum(options.initBiomass);
for speciesIndex = 1:length(options.initBiomass)
    hasExchange = modelPrdt.indCom.EXsp(:,speciesIndex) > 0;
    exchangeRows = modelPrdt.indCom.Mcom(hasExchange);
    exchangeCols = modelPrdt.indCom.EXsp(hasExchange,speciesIndex);
    modelPrdt.S(sub2ind(size(modelPrdt.S),exchangeRows,exchangeCols)) = options.initBiomass(speciesIndex)/initialBiomassTotal;
end

TargetRxn1 = strcat(pairedModelInfo{1,2},'_',TargetRxn);
TargetRxn2 = strcat(pairedModelInfo{1,4},'_',TargetRxn);
modelPrdt.infoCom.spBm(:,:) = [TargetRxn1,TargetRxn2];
modelPrdt.indCom.spBm(:,:) = [find(strcmp(model.rxns,TargetRxn1)),find(strcmp(model.rxns,TargetRxn2))];
modelPrdt.c(:)=0;
modelPrdt.c(modelPrdt.indCom.spBm(:,:))=1;
FBAsolnPrdt = optimizeCbModel(modelPrdt,'max','one');

TargetRxnComm = modelPrdt.infoCom.EXcom(find(contains(modelPrdt.infoCom.EXcom,TargetRxn)==1));
TargetRxnCommID = modelPrdt.indCom.EXcom(find(contains(modelPrdt.infoCom.EXcom,TargetRxn)==1));
if FBAsolnPrdt.stat == 1
    if FBAsolnPrdt.x(TargetRxnCommID)>1e-4
        Vmaxprdt = FBAsolnPrdt.x(TargetRxnCommID);
    else
        Vmaxprdt = 0;
        fprintf('metabolite cannot be produced, only gets consumed in');
        disp(TargetRxn);
    end
else
    disp('Infeasible solution')
    Vmaxprdt = 0;
end


%% Setup of flux matrix
steps = randperm(10);
FluxMatrix = zeros(length(model.rxns),length(steps)+1);
IncFlux = [];
DecFlux = [];
if isstruct(CommunityResults) && isfield(CommunityResults,'soln_arr') && size(CommunityResults.soln_arr,1) == size(FluxMatrix,1)
    FluxMatrix(:,1) = CommunityResults.soln_arr;
else
    FluxMatrix(:,1) = NaN;
    fprintf('baseline community rejected by compileComFSEOF: no targets for %s\n', char(TargetRxn));
    return          % without a baseline no target can be selected, so the 10 enforced runs would be wasted
end

%% Enforcing flux
if Vmaxprdt>=1e-4
    for j =1:length(steps)
        Venfprdt = (steps(j)/10)*Vmaxprdt;
        model_mut = changeRxnBounds(model, TargetRxnComm, Venfprdt-1e-3, 'l');
        model_mut = changeRxnBounds(model_mut, TargetRxnComm, Venfprdt+1e-3, 'u');
        MutResultRaw = dFBAComFSEOF(model_mut,options);
        MutResults = compileComFSEOF(model_mut,pairedModelInfo,options,MutResultRaw);
        if ~isempty(MutResults) && size(MutResults.soln_arr,1) == size(FluxMatrix,1)
            FluxMatrix(:,steps(j)+1) = MutResults.soln_arr;
        else
            FluxMatrix(:,steps(j)+1) = NaN;
            fprintf('%02d: infeasible solution at Venfprdt = %f \n\n',steps(j),Venfprdt);
        end
    end    
    
    %% identification of amplification and knockout targets
    for RxnIndex = 1:length(model.rxns)
       if FluxMatrix (RxnIndex, 1) < FluxMatrix (RxnIndex, 3) && FluxMatrix (RxnIndex, 4) <= FluxMatrix (RxnIndex, 6) && ~ismember(model.rxns(RxnIndex),eliListInc)
            NewRowI = FluxMatrix(RxnIndex,:);
            NewRowI = [NewRowI , RxnIndex, model.rxns(RxnIndex)];
            IncFlux = [IncFlux; NewRowI];
       elseif FluxMatrix (RxnIndex, 1) > FluxMatrix (RxnIndex, 3) && FluxMatrix (RxnIndex, 4) >= FluxMatrix (RxnIndex, 6) && ~ismember(model.rxns(RxnIndex),eliListDec)
            NewRowII = FluxMatrix(RxnIndex,:);
            NewRowII = [NewRowII , RxnIndex, model.rxns(RxnIndex)];
            DecFlux = [DecFlux ; NewRowII];         
       end
    end
    
    
    %Flux ranging across steps 0(biomass obj) to 10(product obj) in column 1
    %RxnNo in column 2 and RxnName in column 3
end
end
