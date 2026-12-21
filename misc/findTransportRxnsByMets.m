function isTransport = findTransportRxnsByMets(model)
% strip species prefix (community models) and compartment tag
baseMet = model.mets;
if isfield(model, 'infoCom') && isfield(model.infoCom, 'spAbbr')
    for s = 1:numel(model.infoCom.spAbbr)
        baseMet = regexprep(baseMet, ['^' model.infoCom.spAbbr{s} '_'], '');
    end
end
baseMet = regexprep(baseMet, '\[[^\]]*\]$', '');
baseMet = regexprep(baseMet, '_[a-z]{1,2}$', '');
ignore = ismember(baseMet, {'h', 'h2o'});
isTransport = false(numel(model.rxns), 1);

for r = 1:numel(model.rxns)
    involved = find(model.S(:, r) ~= 0);
    if isempty(involved), continue; end
    
    % only protons/water involved: a proton or water transport reaction
    if all(ignore(involved))
        isTransport(r) = true;
        continue
    end
    
    kept  = involved(~ignore(involved));
    coeff = full(model.S(kept, r));
    [names, ~, group] = unique(baseMet(kept));
    for g = 1:numel(names)
        members = coeff(group == g);
        if any(members < 0) && any(members > 0)      % a real metabolite is moved
            isTransport(r) = true;
            break
        end
    end
end
end
