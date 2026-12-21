%% Global sensitivity (Morris elementary effects) for community dFBA
%  Five factors varied together:
%    1 Vmax (log)   2 Km (log)   (applied to all medium components and to the other exchanged metabolites)
%    3 initial fraction of species A (total initial biomass fixed)
%    4 initial carbon source concentration   5 time step (delt)
%  Outputs: total biomass, abundance of species A, accepted (0/1),
%           and total biomass using accepted runs only
%  Cases: E. coli aerobic, S. oneidensis-K. pneumoniae anaerobic
%  Needs COBRA Toolbox + CPLEX. The files in requiredFiles must be in the same folder.
%  Writes morris_sensitivity.mat, morris_summary.txt and morris_*.png / morris_*.pdf   % added

initCobraToolbox(false);
rng(1);                                            % seed for the design and bootstrap

%% 0. Settings
solverTolerance = 1e-7;                            % LP feasibility and optimality tolerance, applied inside dFBAComFSEOF
outputFile = ['morris_sensitivity.mat'];
summaryFile = 'morris_summary.txt';                % added
figurePrefix = 'morris_';                          % added
requiredFiles = {'runOneCommunity','dFBAComFSEOF','compileComFSEOF','setMediumCom', ...
                 'computeUptake','applySolverTolerance'};
for fileIndex = 1:numel(requiredFiles)
    assert(exist(requiredFiles{fileIndex},'file') == 2, 'Missing file: %s.m', requiredFiles{fileIndex});
end

%% 1. Factor ranges
factorNames = {'Vmax','Km','BiomassFracA','InitGlucose','Timestep'};
lowValues   = [log10(2),   log10(0.01), 0.1, 2,  0.05];
highValues  = [log10(100), log10(1),    0.9, 20, 0.2 ];
isLogFactor = [true true false false false];
numFactors  = numel(factorNames);
totalInitialBiomass = 0.2;                         % fixed, only the ratio varies

%% 2. Morris design
numTrajectories = 20;                              % runs per case = 20 * (5 + 1) = 120
levels = 4;  stepSize = levels / (2 * (levels - 1));
unitDesign      = zeros(numTrajectories * (numFactors + 1), numFactors);
changedFactor   = zeros(numTrajectories, numFactors);
changeDirection = zeros(numTrajectories, numFactors);
for t = 1:numTrajectories
    startPoint = randi(levels/2 + 1, 1, numFactors) - 1;
    x = startPoint / (levels - 1);
    firstRow = (t - 1) * (numFactors + 1) + 1;
    unitDesign(firstRow, :) = x;
    order = randperm(numFactors);
    for j = 1:numFactors
        f = order(j);
        if x(f) + stepSize <= 1 + 1e-9, direction = 1; else, direction = -1; end
        x(f) = x(f) + direction * stepSize;
        unitDesign(firstRow + j, :) = x;
        changedFactor(t, j)   = f;
        changeDirection(t, j) = direction;
    end
end
numRuns = size(unitDesign, 1);

factorValues = lowValues + unitDesign .* (highValues - lowValues);
factorValues(:, isLogFactor) = 10 .^ factorValues(:, isLogFactor);

%% 3. Models and options
Ecoli       = readCbModel('iML1515.mat');
Soneidensis = readCbModel('iSO783_shewan.mat');
Kpneumoniae = readCbModel('iYL1228_klebsi.mat');
[EcoliCommunities, pairedEcoli] = createPairwiseCommunity({Ecoli, Ecoli}, ...
    {'BIOMASS_Ec_iML1515_core_75p37M','BIOMASS_Ec_iML1515_core_75p37M'}, {'EcoliA','EcoliB'});
[ShewanKlebCommunities, pairedShewanKleb] = createPairwiseCommunity({Soneidensis, Kpneumoniae}, ...
    {'Biomass','Biomass'}, {'Soneidensis','Kpneumoniae'});
pairedModelInfo = vertcat(pairedEcoli, pairedShewanKleb);

aerobicOptions.mediumMets = {'glc__D_e[u]';'ca2_e[u]';'cbl1_e[u]';'cl_e[u]';'cobalt2_e[u]';'cu2_e[u]';'fe2_e[u]';'fe3_e[u]';'h2o_e[u]';'k_e[u]';'mg2_e[u]';'mn2_e[u]';'mobd_e[u]';'na1_e[u]';'nh4_e[u]';'ni2_e[u]';'no3_e[u]';'o2_e[u]';'pi_e[u]';'so4_e[u]';'zn2_e[u]';'sel_e[u]';'ser__L_e[u]';'so3_e[u]'};
aerobicOptions.carbonSource = 'glc__D_e[u]';
aerobicOptions.initMedium = 10 * ones(numel(aerobicOptions.mediumMets), 1);
aerobicOptions.Products = [];
aerobicOptions.orgCount = 3;
aerobicOptions.maxTime = 12;
aerobicOptions.solver = 'ibm_cplex';
aerobicOptions.abdCutoff = 10;
aerobicOptions.ConcRangeWeights = [0.5 0.5];
aerobicOptions.solverTolerance = solverTolerance;  
aerobicOptions.runProductFVA = false;              
aerobicOptions.tieBreak = false;                   % added: the tie-break is not used in this analysis

anaerobicOptions = aerobicOptions;
noOxygen = ~strcmp(aerobicOptions.mediumMets, 'o2_e[u]');
anaerobicOptions.mediumMets = aerobicOptions.mediumMets(noOxygen);
anaerobicOptions.initMedium = aerobicOptions.initMedium(noOxygen);

conditionNames  = {'E. coli aerobic', 'S. oneidensis-K. pneumoniae anaerobic'};
baseCommunities = {EcoliCommunities{1,1}, ShewanKlebCommunities{1,1}};
baseOptions     = {aerobicOptions, anaerobicOptions};
numConditions   = numel(conditionNames);

%% 3b. Smoke test: one run per case on the client, to catch path and signature problems before the long run
changeCobraSolver(aerobicOptions.solver, 'all', 0);
try
    getCobraSolverParams('LP','feasTol');  getCobraSolverParams('LP','optTol');
catch errorInfo
    error('applySolverTolerance cannot read the solver parameters: %s', errorInfo.message);
end
defaultValues = [20, 0.05, 0.5, 10, 0.1];          % Vmax, Km, fraction of species A, carbon source, time step
smokeTimes = zeros(1, numConditions);
for k = 1:numConditions
    tic;
    smokeOutput = runOneCommunity(baseCommunities{k}, baseOptions{k}, defaultValues, totalInitialBiomass, pairedModelInfo);
    smokeTimes(k) = toc;
    fprintf('smoke test, %s: total biomass %.3f, abundance A %.3f, accepted %d, failed %d, steps %g (%.0f s)\n', ...
        conditionNames{k}, smokeOutput(1), smokeOutput(2), smokeOutput(3), smokeOutput(4), smokeOutput(5), smokeTimes(k));   % changed
    if smokeOutput(4) == 1
        error('The smoke test failed for %s (see the warning above).', conditionNames{k});
    end
end

%% 4. Run
numWorkers = 1;
try
    if isempty(gcp('nocreate')), parpool; end
    parfevalOnAll(@initCobraToolbox, 0, false);
    poolObject = gcp;
    addAttachedFiles(poolObject, strcat(requiredFiles, '.m'));
    numWorkers = poolObject.NumWorkers;
catch errorInfo
    fprintf('No parallel pool (or setup failed): %s\nRunning serially.\n', errorInfo.message);
end
fprintf('rough estimate of the run time: %.0f min (%d workers)\n', sum(smokeTimes) * numRuns / numWorkers / 60, numWorkers);

outputs = zeros(numRuns, 5, numConditions);        % [total biomass, abundance A, accepted, failed, steps simulated]   % changed
for k = 1:numConditions
    community = baseCommunities{k};  opts = baseOptions{k};
    runOutputs = zeros(numRuns, 5);                % changed
    parfor r = 1:numRuns
        changeCobraSolver(opts.solver, 'all', 0);
        runOutputs(r, :) = runOneCommunity(community, opts, factorValues(r, :), totalInitialBiomass, pairedModelInfo);
    end
    outputs(:, :, k) = runOutputs;
    numFailed = sum(runOutputs(:, 4));
    fprintf('%s: %.0f%% of runs accepted, %d runs failed\n', conditionNames{k}, 100 * mean(runOutputs(:, 3)), numFailed);
    if numFailed > 0.5 * numRuns
        error('More than half of the runs failed for %s: check that the files are attached to the workers.', conditionNames{k});
    end
end

%% 5. Elementary effects, mu*, mu, sigma, bootstrap interval on mu*
outputLabels = {'TotalBiomass', 'AbundanceA', 'Accepted', 'BiomassAcceptedOnly'};
numOutputs = numel(outputLabels);
numBootstraps = 1000;
results = struct();

for k = 1:numConditions
    biomass  = outputs(:, 1, k);
    accepted = outputs(:, 3, k) == 1;
    failed   = outputs(:, 4, k) == 1;
    biomassAcceptedOnly = biomass;  biomassAcceptedOnly(~accepted) = NaN;   % NaN breaks pairs with a rejected run
    allOutputs = [outputs(:, 1:3, k), biomassAcceptedOnly];
    allOutputs(failed, :) = NaN;                   % failed runs are left out, not counted as rejected

    effects = nan(numTrajectories, numFactors, numOutputs);
    for t = 1:numTrajectories
        firstRow = (t - 1) * (numFactors + 1) + 1;
        for j = 1:numFactors
            f = changedFactor(t, j);
            before = allOutputs(firstRow + j - 1, :);
            after  = allOutputs(firstRow + j,     :);
            effects(t, f, :) = (after - before) / (changeDirection(t, j) * stepSize);
        end
    end

    muStar = squeeze(mean(abs(effects), 1, 'omitnan'));        % factors x outputs
    mu     = squeeze(mean(effects, 1, 'omitnan'));
    sigma  = squeeze(std(effects, 0, 1, 'omitnan'));

    % bootstrap over trajectories
    bootMuStar = zeros(numBootstraps, numFactors, numOutputs);
    for b = 1:numBootstraps
        pick = randi(numTrajectories, numTrajectories, 1);
        bootMuStar(b, :, :) = reshape(mean(abs(effects(pick, :, :)), 1, 'omitnan'), 1, numFactors, numOutputs);
    end
    muStarLow  = squeeze(prctile(bootMuStar, 2.5, 1));
    muStarHigh = squeeze(prctile(bootMuStar, 97.5, 1));

    results(k).muStar = muStar;  results(k).mu = mu;  results(k).sigma = sigma;
    results(k).muStarLow = muStarLow;  results(k).muStarHigh = muStarHigh;
    results(k).effects = effects;                                  % added
    results(k).numPairs = squeeze(sum(~isnan(effects), 1));        % added: valid trajectory pairs per factor and output
    results(k).acceptUp   = sum(effects(:, :, 3) > 0, 1)';         % added: trajectories where a higher factor value gave acceptance
    results(k).acceptDown = sum(effects(:, :, 3) < 0, 1)';         % added: trajectories where a higher factor value gave rejection

    fprintf('\n=== %s (accepted: %.0f%%, failed: %d) ===\n', conditionNames{k}, 100 * mean(accepted), sum(failed));
    for o = [1 4 2]                                            % biomass, biomass (accepted only), abundance
        T = table(factorNames(:), muStar(:, o), muStarLow(:, o), muStarHigh(:, o), mu(:, o), sigma(:, o), ...
            'VariableNames', {'Factor', 'MuStar', 'CI_low', 'CI_high', 'Mu', 'Sigma'});
        fprintf('Output: %s (sorted by mu*)\n', outputLabels{o});
        disp(sortrows(T, 'MuStar', 'descend'));
    end
end

%% 6. Save
runRecord.matlab = version;  runRecord.solver = aerobicOptions.solver;  runRecord.date = datestr(now);
runRecord.seed = 1;  runRecord.options = aerobicOptions;  runRecord.stepSize = stepSize;
runRecord.anaerobicOptions = anaerobicOptions;                 % added
runRecord.solverTolerance = solverTolerance;  
try, runRecord.cobra = COBRAToolboxVersion(); catch, runRecord.cobra = 'unknown'; end
save(outputFile, 'factorNames', 'lowValues', 'highValues', 'factorValues', 'outputs', ...
     'results', 'conditionNames', 'numTrajectories', 'outputLabels', 'runRecord', ...
     'unitDesign', 'changedFactor', 'changeDirection', 'stepSize', 'levels', 'totalInitialBiomass');   % changed
fprintf('\nsaved to %s\n', outputFile);

%% 7. Summary text file with what the write-up needs   % added
actualLow  = lowValues;   actualLow(isLogFactor)  = 10 .^ lowValues(isLogFactor);
actualHigh = highValues;  actualHigh(isLogFactor) = 10 .^ highValues(isLogFactor);
logLabel = {'', ' (log scale)'};
fid = fopen(summaryFile, 'w');
fprintf(fid, 'MATLAB %s, solver %s, %s\n', version, aerobicOptions.solver, datestr(now));
fprintf(fid, 'tieBreak %d, solverTolerance %g, maxTime %g h, abdCutoff %g, total initial biomass %g\n', ...
    aerobicOptions.tieBreak, solverTolerance, aerobicOptions.maxTime, aerobicOptions.abdCutoff, totalInitialBiomass);
fprintf(fid, 'Morris design: %d trajectories, %d levels, step size %.4f, %d runs per case, %d bootstrap resamples\n', ...
    numTrajectories, levels, stepSize, numRuns, numBootstraps);
fprintf(fid, 'factor ranges:\n');
for f = 1:numFactors
    fprintf(fid, '  %-12s %g to %g%s\n', factorNames{f}, actualLow(f), actualHigh(f), logLabel{isLogFactor(f) + 1});
end
for k = 1:numConditions
    accepted = outputs(:, 3, k) == 1;   failed = outputs(:, 4, k) == 1;
    ok = accepted & ~failed;
    fprintf(fid, '\n==== %s ====\n', conditionNames{k});
    fprintf(fid, 'accepted %d, rejected %d, failed %d, of %d runs\n', sum(ok), sum(~accepted & ~failed), sum(failed), numRuns);
    fprintf(fid, 'accepted runs: total biomass min %.3f, median %.3f, max %.3f\n', ...
        min(outputs(ok, 1, k)), median(outputs(ok, 1, k)), max(outputs(ok, 1, k)));
    fprintf(fid, 'accepted runs: abundance A min %.3f, median %.3f, max %.3f\n', ...
        min(outputs(ok, 2, k)), median(outputs(ok, 2, k)), max(outputs(ok, 2, k)));
    finalTime = outputs(:, 5, k) .* factorValues(:, 5);
    valid = ~failed & ~isnan(finalTime);
    fprintf(fid, 'steps simulated (non-failed runs): min %g, median %g, max %g; end of simulation (h): min %.2f, median %.2f, max %.2f\n', ...
        min(outputs(valid, 5, k)), median(outputs(valid, 5, k)), max(outputs(valid, 5, k)), ...
        min(finalTime(valid)), median(finalTime(valid)), max(finalTime(valid)));
    for o = 1:numOutputs
        fprintf(fid, '\nOutput: %s\n%-12s %8s %8s %8s %8s %8s %4s\n', outputLabels{o}, 'factor', 'mu*', 'CI_low', 'CI_high', 'mu', 'sigma', 'n');
        for f = 1:numFactors
            fprintf(fid, '%-12s %8.4f %8.4f %8.4f %8.4f %8.4f %4d\n', factorNames{f}, results(k).muStar(f, o), ...
                results(k).muStarLow(f, o), results(k).muStarHigh(f, o), results(k).mu(f, o), results(k).sigma(f, o), results(k).numPairs(f, o));
        end
    end
    fprintf(fid, '\nTrajectories in which acceptance changed when the factor went up (of %d)\n%-12s %10s %10s\n', numTrajectories, 'factor', 'rose', 'fell');
    for f = 1:numFactors
        fprintf(fid, '%-12s %10d %10d\n', factorNames{f}, results(k).acceptUp(f), results(k).acceptDown(f));
    end
end
fclose(fid);
fprintf('summary written to %s\n', summaryFile);
