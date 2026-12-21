tic
Ecoli = readCbModel('iML1515.mat'); Soneidensis=readCbModel('iSO783_shewan.mat');
Kpneumoniae = readCbModel('iYL1228_klebsi.mat');

% define medium
options.mediumMets = {'glc__D_e[u]';'ca2_e[u]';'cbl1_e[u]';'cl_e[u]';'cobalt2_e[u]';'cu2_e[u]';'fe2_e[u]';'fe3_e[u]';'h2o_e[u]';'k_e[u]';'mg2_e[u]';'mn2_e[u]';'mobd_e[u]';'na1_e[u]';'nh4_e[u]';'ni2_e[u]';'no3_e[u]';'o2_e[u]';'pi_e[u]';'so4_e[u]';'zn2_e[u]';'sel_e[u]';'ser__L_e[u]';'so3_e[u]'};

% %define medium concentration
options.initMedium(1:length(options.mediumMets),1) = 10;

speciesList = {Ecoli,Ecoli};
biomassList = {'BIOMASS_Ec_iML1515_core_75p37M','BIOMASS_Ec_iML1515_core_75p37M'};
spNameList = {'EcoliA','EcoliB'};


orgCount = length(speciesList);
[Communities,pairedModelInfo] = createPairwiseCommunity(speciesList,biomassList,spNameList);

% to set Vmax and Km and initial biomass
[options.Vmax,options.Km] = deal(zeros(length(options.mediumMets),1));
options.Vmax(:) = 20;
options.Km(:) = 0.05;
options.initBiomass = [0.1,0.1];
options.delt = 0.1;
options.maxTime = 10;
options.solver = 'ibm_cplex';
options.carbonSource = 'glc__D_e[u]';
options.ConcRangeWeights = [0.5, 0.5];
options.ScoreWeights = [1/3, 1/3, 1/3];
options.solverTolerance = 1e-7;
options.abdCutoff = 10;
options.Products={'EX_xan_e'};
Community = Communities{1,1};

dels = {'EcoliA_ADSL1r','EcoliB_PPNDH'};

% %to create auxotrophic pair
[Community] = changeRxnBounds(Community,dels,0,'b');

%to set medium
Community = setMediumCom(Community, options);


%Dynamic FBA for all communities

allResults = {};
allResults = dFBAComFSEOF(Community,options);
CommunityResultsWT = compileComFSEOF(Community,pairedModelInfo,options,allResults);


% perform FSEOF
[FseofAll] = FSEOFall_comm(Community,pairedModelInfo(1,:),options);


[Amp, KO, Amp_HO, KO_HO, AmpKO_2, AmpKO_3] = deal(struct('Intervention', [], 'prdtMax', [], 'prdtMaxDiff', [],'prdtMin', [],'prdtMinDiff', [],'totPrdtConc',[],'totPrdtBatchConc',[], 'mutantBiomass1', [], 'mutantBiomass2', [], 'mutantAbundance', [],'invTypeMax', [],'RawAbd', [],'RawPrdt', [],'RawBm', []));  


if ~isempty(FseofAll{1,2})
    [Amp,RunInfo.Amp] = testresults(Community,{pairedModelInfo(1,:)},options,FseofAll{1,2},'amp',runInfo.rngState);
    [Amp_HO,RunInfo.AmpHO] = testresultsSimilarTargets(Community,{pairedModelInfo(1,:)},options,FseofAll{1,2},{'amp'},3,runInfo.rngState); %multiple amps (A)
end 

if ~isempty(FseofAll{1,3})
    [KO,RunInfo.KO] = testresults(Community,{pairedModelInfo(1,:)},options,FseofAll{1,3},'ko',runInfo.rngState);
    [KO_HO,RunInfo.KO_HO] = testresultsSimilarTargets(Community,{pairedModelInfo(1,:)},options,FseofAll{1,3},{'ko'},3,runInfo.rngState); %multiple KOs (K)
end

if ~isempty(FseofAll{1,2}) && ~isempty(FseofAll{1,3})
    [AmpKO_2,RunInfo.AmpKO_2] = testresultsHigherOrder(Community,{pairedModelInfo(1,:)},options,FseofAll{1,2},FseofAll{1,3},2,3,runInfo.rngState); %Amp+KO (AK)
    [AmpKO_3,RunInfo.AmpKO_3] = testresultsHigherOrder(Community,{pairedModelInfo(1,:)},options,FseofAll{1,2},FseofAll{1,3},3,3,runInfo.rngState); %Amp+Amp+KO, Amp+KO+KO (AAK,AKK)
end

allSets = {Amp.Intervention, KO.Intervention, Amp_HO.Intervention, ...
    KO_HO.Intervention, AmpKO_2.Intervention,  AmpKO_3.Intervention};

Targets = horzcat(allSets{~cellfun(@isempty, allSets)});

structs = [Amp KO Amp_HO KO_HO AmpKO_2 AmpKO_3 ];
fields = fieldnames(Amp);

for i = 1:numel(fields)
    TargetsAll.(fields{i}) = horzcat(structs.(fields{i}));
end

if ~isempty(TargetsAll.Intervention)
    for i= 1:length(TargetsAll.Intervention)
        % to get length of the Intervetion
        if iscell(TargetsAll.Intervention{i})
            TargetLength(i) = numel(TargetsAll.Intervention{i});     % Length of nested cell array
        else
            TargetLength(i) = 1;                  % Treat non-cell content as single unit
        end
        
        if TargetLength(i) == 1
            TargetsScoreTable{i,1} = TargetsAll.Intervention{1,i};
            TargetsScoreTable{i,2} = {};
            TargetsScoreTable{i,3} = {};
            
        elseif TargetLength(i) == 2
            TargetsScoreTable{i,1} = TargetsAll.Intervention{1,i}{1,1};
            TargetsScoreTable{i,2} = TargetsAll.Intervention{1,i}{1,2};
            TargetsScoreTable{i,3} = {};
            
        elseif TargetLength(i) == 3
            TargetsScoreTable{i,1} = TargetsAll.Intervention{1,i}{1,1};
            TargetsScoreTable{i,2} = TargetsAll.Intervention{1,i}{1,2};
            TargetsScoreTable{i,3} = TargetsAll.Intervention{1,i}{1,3};
        end
        
        % Score the interventions (RawPrdt is built from the batch min and max amounts in the test functions)
        TargetsAll.Score(1,i) = options.ScoreWeights(1)*TargetsAll.RawAbd(i) + options.ScoreWeights(2)*TargetsAll.RawPrdt(i) + options.ScoreWeights(3)*TargetsAll.RawBm(i);
        TargetsScoreTable{i,4} = TargetsAll.Score(1,i);
        TargetsScoreTable{i,5} = TargetsAll.invTypeMax(1,i);
        TargetsScoreTable{i,6} = TargetsAll.mutantBiomass1(1,i);
        TargetsScoreTable{i,7} = TargetsAll.mutantBiomass2(1,i);
        TargetsScoreTable{i,8} = TargetsAll.mutantAbundance{1,i}(1);      % changed: abundance of organism A in its own column
        TargetsScoreTable{i,9} = TargetsAll.mutantAbundance{1,i}(2);      % added: abundance of organism B
        TargetsScoreTable{i,10} = TargetsAll.prdtMin(1,i);                % batch minimum (obligatory amount, summed over the run)
        TargetsScoreTable{i,11} = TargetsAll.prdtMax(1,i);                % batch maximum (capacity, summed over the run)
        % changed: the realised batch product is no longer in the table
    end
    % sort by score, best first
    TargetsScoreTable = sortrows(TargetsScoreTable, 4, 'descend');
    
    % rank with tolerance: scores within rankTol of a group's top score share a rank
    rankTol     = 1e-3;
    sortedScore = cell2mat(TargetsScoreTable(:,4));    % already descending
    rankVec     = zeros(length(TargetsAll.Intervention), 1);
    groupTop    = sortedScore(1);                      % top score of the current rank group
    currRank    = 1;
    for i = 1:length(TargetsAll.Intervention)
        if groupTop - sortedScore(i) > rankTol         % outside the tolerance band
            currRank = currRank + 1;                   % start a new rank group
            groupTop = sortedScore(i);
        end
        rankVec(i) = currRank;
    end
    TargetsScoreTable(:,12) = num2cell(rankVec);       
    
    header = {'Intervention1','Intervention2','Intervention3','Score','Type of intervention', ...
        'Mutant biomass flux Org1','Mutant biomass flux Org2','Mutant abundance A','Mutant abundance B', ...
        'Batch minimum product (mmol/L)','Batch maximum product (mmol/L)','Rank'};   
    TargetsScoreTable = [header; TargetsScoreTable];
    
     %% write the table to a CSV file, one file per product
    filePrefix = 'EcEc_production';
    productName = char(FseofAll{1,1});                                   % the product these targets belong to, e.g. 'EX_lac__D_e'
    productLabel = regexprep(productName, '\[u\]$', '');                 % community suffix, if present
    productLabel = regexprep(productLabel, '^EX_', '');                  % leading EX_
    productLabel = regexprep(productLabel, '_e$', '');                   % trailing _e
    productLabel = regexprep(productLabel, '[^A-Za-z0-9]', '');          % no underscores or other characters in a file name
    if isempty(productLabel), productLabel = 'product'; end
    
    outputTable = TargetsScoreTable;
    for k = 1:numel(outputTable)                                         % nested cells become text, empty ones become blank
        if iscell(outputTable{k})
            if isempty(outputTable{k})
                outputTable{k} = '';
            else
                outputTable{k} = char(strjoin(string(outputTable{k}), ', '));
            end
        end
    end
    
    % output folder: the current folder if it can be written to, otherwise the home folder
    outputFolder = pwd;
    testFile = fullfile(outputFolder,'writetest.tmp');
    fid = fopen(testFile,'w');
    if fid == -1
        outputFolder = char(java.lang.System.getProperty('user.home'));
        fprintf('current folder is not writable, writing to %s\n', outputFolder);
    else
        fclose(fid);  delete(testFile);
    end
    
    csvPath = fullfile(outputFolder, [filePrefix '_' productLabel '.csv']);
    fid = fopen(csvPath,'w');
    if fid == -1
        warning('Could not open %s for writing', csvPath);
    else
        for r = 1:size(outputTable,1)
            fields = cell(1,size(outputTable,2));
            for c = 1:size(outputTable,2)
                value = outputTable{r,c};
                if isnumeric(value) || islogical(value)
                    if isempty(value), fields{c} = ''; else, fields{c} = sprintf('%.10g', value(1)); end
                else
                    fields{c} = ['"' strrep(char(value),'"','""') '"'];  % text in quotes, quotes inside the text doubled
                end
            end
            fprintf(fid,'%s\n', strjoin(fields, ','));
        end
        fclose(fid);
        fprintf('table written to %s\n', csvPath);
    end
else
    disp('No targets found');
    TargetsScoreTable = [];
end
