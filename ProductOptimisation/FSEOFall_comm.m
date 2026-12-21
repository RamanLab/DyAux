function[FseofAll]= FSEOFall_comm(model,pairedModelInfo,options)

solverToleranceReset = applySolverTolerance(options);
%% set up elimination lists
%finding exchange and transport rxns
excRxns = model.rxns(findExcRxns(model)==1);
transByMet = model.rxns(findTransportRxnsByMets(model));
transRxns = union(union(excRxns, findTransRxns(model)), transByMet);

speciesTags = model.infoCom.spAbbr;                  
stripped = model.rxns;
for s = 1:numel(speciesTags)
    stripped = regexprep(stripped, ['^' speciesTags{s} '_'], '');
end
byName = model.rxns(~cellfun(@isempty, regexp(stripped, '(tex|tpp|tppi|abc|abcpp|pts|ptspp|t\d+r?(pp)?)$', 'once')));
transRxns = union(transRxns, byName);

%elimination list for amplification targets
eliListInc = union(transRxns,model.rxns(endsWith(model.rxns, 'ATPM')));
eliListInc = union(eliListInc, model.rxns(model.c==1));

%elimination list for knockout targets
[grRatio, grRateKO, grRateWT, hasEffect, delRxn, fluxSolution] = singleRxnDeletion(model);
if any(isnan(grRateKO)) || isnan(grRateWT)
    fprintf('warning: %d NaN knockout growth rates, so the lethal list may be incomplete\n', sum(isnan(grRateKO)));
end
SL = delRxn(grRateKO < 1e-5);
eliListDec = union(eliListInc,SL);

IncAll = cell(length(options.Products), 1);
DecAll = cell(length(options.Products), 1);

%% running FSEOF for all exchange metabolites
for i = 1:length(options.Products)
    [FluxMatrix, IncFlux, DecFlux] = FSEOF_comm (model,pairedModelInfo,options.Products(i),eliListInc,eliListDec,options);
    if ~isempty(IncFlux)
        IncAll{i,1} = IncFlux(:,3);
    else
        IncAll{i,1} = [];
    end
    if ~isempty(DecFlux)
        DecAll{i,1} = DecFlux(:,3);
    else
        DecAll{i,1} = [];
    end
end
Fseof_temp = horzcat(options.Products,IncAll,DecAll);

%removing empty entries
FseofAll = cell(0, 3);
temp=0;
for j=1:length(options.Products)
    if ~isempty(Fseof_temp{j,2}) || ~isempty(Fseof_temp{j,3})
        temp=temp+1;
        FseofAll(temp,:) = Fseof_temp(j,:);
    end
end


end
