function tests = testRegression
tests = functiontests(localfunctions);
end

%% ---------------------------------------------------------------- setup
function setupOnce(tc)
fx = load(fullfile('tests','fixtures','toyCommunity.mat'));      % model, options, pairedModelInfo, targets, env
g  = load(fullfile('tests','fixtures','golden.mat'));            % reference output
tc.TestData.fx   = fx;
tc.TestData.gold = g;
% Must equal noOfPoints in compileComFSEOF AND compileComCross (single documented constant).
tc.TestData.nPts = 5;
% changed: a missing solver only filters the solver tests; the compile-rule tests still run
solverOK = false;
try, solverOK = changeCobraSolver(fx.options.solver, 'LP', 0); catch, end
tc.TestData.solverOK = logical(solverOK);
tc.TestData.res = [];  tc.TestData.wt = [];
if tc.TestData.solverOK
    tc.TestData.res = dFBAComFSEOF(fx.model, fx.options);        % added: one run shared by the solver tests
    tc.TestData.wt  = compileComFSEOF(fx.model, fx.pairedModelInfo, fx.options, tc.TestData.res);
end
end

%% ------------------------------------------- A. compile rule (no solver)
% Rule: average the last nPts steps up to lastGrow (the last step with growth >= thr),
% keeping only feasible steps. Expected values are derived from the rule, not hardcoded.
function testCompileWindow(tc)
nPts = tc.TestData.nPts;
for lastGrow = [15 27 33]                                        % several stop points
    r = makeRaw(40, lastGrow);
    c = compileComFSEOF([],[],defaultOpts(), r);
    verifyTrue(tc, isstruct(c), sprintf('compile rejected (lastGrow=%d)', lastGrow));
    win = max(lastGrow-nPts+1,1):lastGrow;
    verifyEqual(tc, c.biomass, mean(r.biomassarr(:,win),2), 'AbsTol',1e-12);
    verifyEqual(tc, c.abundance, c.biomass/sum(c.biomass), 'AbsTol',1e-12);
end
end

function testCompileSkipsInfeasibleSteps(tc)
nPts = tc.TestData.nPts;
r = makeRaw(40, 27);
bad = 25;  r.solnstat(bad) = 0;                                  % one infeasible step inside the window
c = compileComFSEOF([],[],defaultOpts(), r);
win = max(27-nPts+1,1):27;  win = win(win ~= bad);
verifyEqual(tc, c.biomass, mean(r.biomassarr(:,win),2), 'AbsTol',1e-12);
end

function testCompileRejectsStillGrowing(tc)
r = makeRaw(40, 40);                                             % growth never stops
c = compileComFSEOF([],[],defaultOpts(), r);
verifyTrue(tc, iscell(c) && isempty(c), 'still-growing culture must be rejected');
end

function testCompileRejectsLowAbundance(tc)
r = makeRaw(40, 27);
r.biomassarr(2,:) = 1e-6;                                        % one species vanishes
c = compileComFSEOF([],[],defaultOpts(), r);
verifyTrue(tc, iscell(c) && isempty(c), 'low-abundance community must be rejected');
end

%% --------------------------------- B. fixture precondition
function testWildTypeCompiles(tc)
requireSolver(tc);                                               % changed: uses the shared run
fx = tc.TestData.fx;  c = tc.TestData.wt;
verifyTrue(tc, isstruct(c) && isfield(c,'biomass') && isfield(c,'abundance'), ...   % changed: fields that the other tests rely on
    'Fixture invalid: wild type fails growth/abundance criteria');
if isstruct(c) && isfield(c,'abundance')
    verifyGreaterThan(tc, min(c.abundance), fx.options.abdCutoff/100);
end
end

%% ------------------------------------------------ C. dFBA vs stored reference
% The community is two identical models, so the optimum can be tied and the split between the species
% depends on the solver. The per-species comparison only runs where solver and version match the fixtures.
function testDfbaGolden(tc)
requireSolver(tc);
assumeSameEnvironment(tc);                                       % added: filtered, not failed
g = tc.TestData.gold;  res = tc.TestData.res;
for f = {'biomassarr','medium_nutrient','prdtConc'}
    verifyEqual(tc, res.(f{1}), g.res.(f{1}), 'AbsTol',1e-6, ['field ' f{1}]);
end
verifyEqual(tc, res.solnstat, g.res.solnstat);
end

function testDfbaTotals(tc)                                      % added: does not use the per-species split
requireSolver(tc);
g = tc.TestData.gold;  res = tc.TestData.res;
verifyEqual(tc, sum(res.biomassarr,1), sum(g.res.biomassarr,1), 'AbsTol',1e-4, 'total biomass differs from the reference');
verifyEqual(tc, res.medium_nutrient, g.res.medium_nutrient, 'AbsTol',1e-4, 'medium differs from the reference');
end

%% ------------------------------------ D. invariants (hold for any input)
function testInvariants(tc)
requireSolver(tc);
fx = tc.TestData.fx;  res = tc.TestData.res;
verifyGreaterThanOrEqual(tc, res.biomassarr(:), 0);
verifyGreaterThanOrEqual(tc, res.medium_nutrient(:), 0);
verifyGreaterThanOrEqual(tc, res.prdtConc(:), 0);
verifyTrue(tc, all(all(diff(res.biomassarr,1,2) >= -1e-9)), 'biomass must not decrease');
% changed: the carbon source can only be consumed (other medium components, e.g. water, can be produced)
carbonRow = find(strcmp(fx.options.mediumMets, fx.options.carbonSource));
carbonTrace = [fx.options.initMedium(carbonRow), res.medium_nutrient(carbonRow,:)];
verifyTrue(tc, all(diff(carbonTrace) <= 1e-9), 'the carbon source must not increase');
% the change in biomass in a step is the biomass added in that step
d = [zeros(size(res.biomassarr,1),1), diff(res.biomassarr,1,2)];
verifyEqual(tc, d(:,2:end), res.bioAdded(:,2:end), 'AbsTol',1e-9);   % added
% no growth => no change in biomass on that step
noGrow = all(res.bioAdded < 1e-12, 1);
if any(noGrow)                                                   % changed: empty case guarded
    verifyLessThan(tc, max(max(abs(d(:,noGrow)))), 1e-9);
end
end

function testMassBalance(tc)                                     % added
requireSolver(tc);
res = tc.TestData.res;
solved = ~isnan(res.massBalanceError);
verifyTrue(tc, any(solved), 'no time step was solved');
verifyLessThanOrEqual(tc, max(res.massBalanceError(solved)), 1e-5, 'species and community exchange disagree');
verifyGreaterThanOrEqual(tc, min(res.lowestConcentration), -1e-5, 'a concentration went negative before it was reset');
end

%% ---------------------------------- E. seeded sampling reproduces exactly
function testSeedReproducible(tc)
requireSolver(tc);
fx = tc.TestData.fx;
assumeTrue(tc, isstruct(tc.TestData.wt), 'Wild type invalid: fixture precondition not met');   % filtered, not failed
for t = {'ko','amp'}
    rng(1);
    [R1,i1] = testresultsSimilarTargets(fx.model,fx.pairedModelInfo,fx.options,fx.targets,t{1},2,[]);
    rng(2);                                                      % added: the result must not depend on the global generator
    [R2,i2] = testresultsSimilarTargets(fx.model,fx.pairedModelInfo,fx.options,fx.targets,t{1},2,i1.rngState);   % changed: keeps i2
    if isfield(i1,'combos')                                      % added: sampling alone, independent of the dynamics
        verifyEqual(tc, i2.combos, i1.combos, ['sampled combinations differ for ' t{1}]);
    end
    verifyTrue(tc, isequaln(R1.Intervention, R2.Intervention), ['interventions differ for ' t{1}]);
    verifyEqual(tc, R2.prdtMax, R1.prdtMax, 'AbsTol',1e-6);
    verifyEqual(tc, R2.prdtMin, R1.prdtMin, 'AbsTol',1e-6);
    minimaOfHits = R1.prdtMin(~isnan(R1.prdtMin));                              % added
    if ~isempty(minimaOfHits)                                                   % added
        verifyGreaterThanOrEqual(tc, minimaOfHits, -1e-5, ['negative minimum returned for ' t{1}]);   % added
    end
end
end

function testHigherOrderSeedReproducible(tc)                     % added: the case that failed before (Amp_HO)
requireSolver(tc);
fx = tc.TestData.fx;
assumeTrue(tc, isstruct(tc.TestData.wt), 'Wild type invalid: fixture precondition not met');
ignoreFields = {};                                               % names of result fields that legitimately differ (timestamps, timers)
rng(1);
[R1,i1] = runHigherOrder(fx, []);
rng(2);                                                          % different global generator, same saved state
[R2,i2] = runHigherOrder(fx, i1.rngState);
if isfield(i1,'combos')
    verifyEqual(tc, i2.combos, i1.combos, 'sampled combinations differ');
end
if isstruct(R1) && isstruct(R2)
    for f = ignoreFields
        if isfield(R1,f{1}), R1 = rmfield(R1,f{1}); end
        if isfield(R2,f{1}), R2 = rmfield(R2,f{1}); end
    end
end
if isstruct(R1) && isfield(R1,'prdtMin')                                        % added
    minimaOfHits = R1.prdtMin(~isnan(R1.prdtMin));
    if ~isempty(minimaOfHits)
        verifyGreaterThanOrEqual(tc, minimaOfHits, -1e-5, 'negative minimum returned');
    end
end
compareResults(tc, R2, R1, 'higher order');
end

%% ------------------------------------------------- F. environment recorded
function testVersions(tc)
info = getEnvInfo();  env = tc.TestData.fx.env;                  % changed: compared with the fixtures
verifyNotEmpty(tc, info.matlab);
verifyNotEmpty(tc, info.solver);
differs = ~strcmp(info.matlab, env.matlab) || ~isequal(info.cobra, env.cobra) || ~strcmp(info.solver, env.solver);
if isfield(env,'solverVersion'), differs = differs || ~strcmp(info.solverVersion, env.solverVersion); end
if differs
    warning('testVersions:differs','Environment differs from the one that made the fixtures (see fx.env).');
end
end

%% ------------------------------------------------------------- helpers
function requireSolver(tc)                                       % added
assumeTrue(tc, tc.TestData.solverOK, 'solver not available: test filtered');
end

function assumeSameEnvironment(tc)                               % added
info = getEnvInfo();  env = tc.TestData.fx.env;
assumeEqual(tc, info.solver, env.solver, 'reference was made with another solver');
if isfield(env,'solverVersion')
    assumeEqual(tc, info.solverVersion, env.solverVersion, 'reference was made with another solver version');
end
end

function [R, info] = runHigherOrder(fx, rngState)
% Calls testresultsHigherOrder with the full argument list.
    ampTargets = fx.targets(1:2);        % amplification targets
    koTargets  = fx.targets(3:4);        % knockout targets (kept separate from the amp targets)
    intrvSize  = 3;                      % higher-order designs (AKK and AAK)
    sampleSize = 1;                      % one design per section is enough for a reproducibility check
    [R, info] = testresultsHigherOrder(fx.model, fx.pairedModelInfo, fx.options, ...
                    ampTargets, koTargets, intrvSize, sampleSize, rngState);
end

function compareResults(tc, A, B, label)                         % added: generic comparison of a result
if isstruct(A) && isstruct(B) && isscalar(A) && isscalar(B)
    names = fieldnames(A);
    verifyEqual(tc, sort(fieldnames(B)), sort(names), [label ': fields differ']);
    for n = 1:numel(names)
        if isfield(B, names{n})
            compareResults(tc, A.(names{n}), B.(names{n}), [label '.' names{n}]);
        end
    end
elseif isnumeric(A) && isnumeric(B)
    verifyEqual(tc, size(B), size(A), [label ': size differs']);
    if isequal(size(A), size(B))
        verifyEqual(tc, isnan(B(:)), isnan(A(:)), [label ': NaN pattern differs']);
        valid = ~isnan(A(:)) & ~isnan(B(:));
        if any(valid)
            verifyLessThanOrEqual(tc, max(abs(A(valid) - B(valid))), 1e-6, [label ': values differ']);
        end
    end
else
    verifyTrue(tc, isequaln(A,B), [label ' differs']);
end
end

function r = makeRaw(n, lastGrow)
% synthetic dFBA output: growth until lastGrow, then stationary
r.timearr = 1:n;
r.bioAdded = [ones(2,lastGrow)*0.1, zeros(2,n-lastGrow)];
r.solnstat = ones(1,n);
r.biomassarr = [0.1*(1:n); 0.05*(1:n)];
r.biomassarr(:,lastGrow+1:end) = repmat(r.biomassarr(:,lastGrow),1,n-lastGrow);
r.medium_nutrient = ones(1,n);   r.prdtConc = ones(1,n);
r.totPrdtFVAMinConc = 2*ones(1,n); r.totPrdtFVAMaxConc = 2*ones(1,n);
r.solnarr = ones(3,n);
end

function testRawMatchesDfbaOutput(tc)                            % added
requireSolver(tc);
missing = setdiff(fieldnames(makeRaw(40,27)), fieldnames(tc.TestData.res));
verifyEmpty(tc, missing, ['synthetic input has fields the real output lacks: ' strjoin(missing', ', ')]);
end

function o = defaultOpts()
o.abdCutoff = 1;  o.initBiomass = [0.01 0.01];  o.Products = {'p'};
o.mediumMets = {'glc'};  o.carbonSource = {'glc'};  o.initMedium = 10;
end

function info = getEnvInfo()
info.matlab = version;
try, info.cobra = COBRAToolboxVersion(); catch, info.cobra = 'unknown'; end
global CBT_LP_SOLVER
info.solver = CBT_LP_SOLVER;
info.solverVersion = 'unknown';                                  % added
if strcmp(info.solver, 'ibm_cplex')
    try, cplexObject = Cplex(); info.solverVersion = cplexObject.getVersion(); catch, end
end
end
