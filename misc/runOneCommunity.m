%% runs one community simulation for the Morris analysis
% factorValue: [Vmax, Km, fraction of species A, initial carbon source concentration, time step]
% output:      [total biomass, abundance of species A, accepted (0/1), failed (0/1), steps simulated]   % changed
% A rejected run (no stationary phase, or a species below the abundance cutoff) gives [0, NaN, 0, 0, steps];
% a run that errors gives [0, NaN, 0, 1, NaN] and a warning.   % changed
% steps simulated is a diagnostic only (non-NaN columns of mu_est); it stays NaN if that field is not there.   % added
function output = runOneCommunity(community, options, factorValue, totalInitialBiomass, pairedModelInfo)

output = [0, NaN, 0, 0, NaN];                                  
try
    runOptions = options;
    numMedium = numel(runOptions.mediumMets);
    runOptions.Vmax = factorValue(1)*ones(numMedium,1);        % applied to all medium components, as in the main analysis
    runOptions.Km = factorValue(2)*ones(numMedium,1);
    runOptions.initBiomass = totalInitialBiomass*[factorValue(3), 1-factorValue(3)];
    carbonRow = find(strcmp(runOptions.mediumMets, runOptions.carbonSource));
    runOptions.initMedium(carbonRow) = factorValue(4);
    runOptions.delt = factorValue(5);

    runCommunity = setMediumCom(community, runOptions);        % the static bounds follow the sampled kinetics and glucose
    allResults = dFBAComFSEOF(runCommunity, runOptions);
    try, output(5) = sum(~isnan(allResults.mu_est(1,:))); catch, end   
    compiled = compileComFSEOF(runCommunity, pairedModelInfo, runOptions, allResults);

    if isstruct(compiled) && isfield(compiled,'abundance')    
        output = [sum(compiled.biomass), compiled.abundance(1), 1, 0, output(5)];   % changed
    end
catch errorInfo
    warning('runOneCommunity:failed', '%s', errorInfo.message);
    output = [0, NaN, 0, 1, NaN];                              
end
end
