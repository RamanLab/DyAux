% makeFixtures.m  -- builds tests/fixtures/toyCommunity.mat and golden.mat
% Run from the repository root. Does NOT run any tests.
initCobraToolbox(false);
rng(1);
if ~exist(fullfile('tests','fixtures'),'dir'), mkdir(fullfile('tests','fixtures')); end

%% Model and community
Ecoli = readCbModel('iML1515.mat');
speciesList = {Ecoli,Ecoli};
biomassList = {'BIOMASS_Ec_iML1515_core_75p37M','BIOMASS_Ec_iML1515_core_75p37M'};
spNameList  = {'EcoliA','EcoliB'};
[Communities,pairedModelInfo] = createPairwiseCommunity(speciesList,biomassList,spNameList);
Community = Communities{1,1};

%% Options
options.mediumMets = {'glc__D_e[u]';'ca2_e[u]';'cbl1_e[u]';'cl_e[u]';'cobalt2_e[u]';'cu2_e[u]';'fe2_e[u]';'fe3_e[u]';'h2o_e[u]';'k_e[u]';'mg2_e[u]';'mn2_e[u]';'mobd_e[u]';'na1_e[u]';'nh4_e[u]';'ni2_e[u]';'no3_e[u]';'o2_e[u]';'pi_e[u]';'so4_e[u]';'zn2_e[u]';'sel_e[u]';'ser__L_e[u]';'so3_e[u]'};
nM = numel(options.mediumMets);
options.Vmax = 20*ones(nM,1);
options.Km   = 0.05*ones(nM,1);
options.initBiomass = [0.1,0.1];
options.delt    = 0.1;                 % 80 steps: growth must stop well before the end
options.maxTime = 8;
options.solver  = 'ibm_cplex';         % use 'glpk' if CPLEX is unavailable (then fastFVA is not used)
options.carbonSource = 'glc__D_e[u]';
options.abdCutoff = 10;
options.ConcRangeWeights = [0.5 0.5];
options.Products = {'EX_spmd_e'};
options.solverTolerance = 1e-7;
changeCobraSolver(options.solver,'LP');

targets = {'EcoliA_KARA1','EcoliA_ORPT','EcoliA_MOAT','EcoliA_USHD'};

%% Choose a glucose level that gives a valid (stationary-phase) wild type
glcCandidates = [10 5 3 2 1];
carbonRow = find(strcmp(options.mediumMets, options.carbonSource));  
found = false;
for g = glcCandidates
    options.initMedium = 10*ones(nM,1);
    options.initMedium(carbonRow) = g;                                
    model = setMediumCom(Community, options);
    res = dFBAComFSEOF(model, options);
    nRun = find(res.timearr>0,1,'last');
    lg = find(any(res.bioAdded(:,1:nRun)>=1e-3,1),1,'last');
    c = compileComFSEOF(model, pairedModelInfo, options, res);
    fprintf('glucose %g: lastGrow = %s of %d, valid = %d\n', g, mat2str(lg), nRun, isstruct(c));
    if isstruct(c) && ~isempty(lg) && lg <= nRun-7
        found = true;  break;
    end
end
if ~found
    error('No glucose level gave a valid wild type. Adjust Vmax, initBiomass, maxTime or delt.');
end

%% Check the targets exist
missing = targets(~ismember(targets, model.rxns));
if ~isempty(missing)
    error('Targets not in model: %s', strjoin(missing,', '));
end

%% Save fixtures
env.matlab = version;
try, env.cobra = COBRAToolboxVersion(); catch, env.cobra = 'unknown'; end
env.solver = options.solver;
env.solverVersion = 'unknown';                                                             
try, cplexObject = Cplex(); env.solverVersion = cplexObject.getVersion(); catch, end      
env.glucose = g;                                                                         
env.date   = datestr(now);
save(fullfile('tests','fixtures','toyCommunity.mat'),'model','options','pairedModelInfo','targets','env');
save(fullfile('tests','fixtures','golden.mat'),'res');
fprintf('Fixtures saved. Glucose = %g, final biomass = [%.4f %.4f]\n', g, res.biomassarr(1,end), res.biomassarr(2,end));
