%% assigns the medium bound according to the input medium
function newModel = setMediumCom(model,options)

mediumMets = options.mediumMets;
initMedium = options.initMedium;
Vmax = options.Vmax;
Km = options.Km;

model_old = model;
mediumRxns = intersect(model.indCom.EXcom,find(ismember(model.rxns,findRxnsFromMets(model,mediumMets))));
[~,mediumRxnPosition,index] = intersect(erase(model.rxns(mediumRxns),'EX_'),mediumMets);

%Set UB for all mets
model.ub(model.indCom.EXcom) = 1000; % Unconstrain upper bounds on all exchange reactions except noSecreteMets
noSecreteMets = {'fe2_e[u]','fe3_e[u]','fe_e[u]','n2_e[u]'};
model.ub(intersect(model.indCom.EXcom,find(ismember(model.rxns,findRxnsFromMets(model,noSecreteMets))))) = 0;

%Set LB for all mets
model.lb(model.indCom.EXcom) = 0;
initConcentration = initMedium(index);

uptakeRatePerOrganism = Vmax(index,:).*initConcentration./(Km(index,:) + initConcentration);
maxUptakeRate = max(uptakeRatePerOrganism,[],2);   % mmol/gDW/h

for i = 1:length(index)
    model.lb(mediumRxns(mediumRxnPosition(i))) = -maxUptakeRate(i);
end

newModel = model;
end
