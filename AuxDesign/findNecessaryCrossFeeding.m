%% finds which metabolite, or group of interchangeable metabolites, a species must obtain from the other species
% A group is necessary when blocking the receiver's uptake of every member stops its growth while everything else
% stays open, and leaving any one member open lets it grow again. Members of a group are alternatives (at least one
% is required); a group with one member is necessary alone.
%
% communityWT, communityMut : community models of the wild type and of the mutant (as for dFBAComFSEOF)
% options                   : as for dFBAComFSEOF
% receiver                  : species (1 or 2) that carries the deletion and depends on the other species
% necessaryLoss (optional)  : share of the net growth (fold - 1) that must be lost to count as "growth stops" (default 0.9)
% chunkSize (optional)      : number of metabolites re-opened together when narrowing a group down (default 8)
%
% T has one row per necessary group:
%   group, type, metabolites  which metabolites, and whether necessary alone or "any one of"
%   lostUptakeBlocked         share of the net growth lost when the receiver cannot take the group up (1 = growth stops)
%   lostSecretionBlocked      the same when the other species cannot secrete the group (confirms the dependency is on the partner)
%   lostWildType              the same block in the wild type (about 0 = specific to the deletion, about 1 = a general requirement)
%   receivedAtBaseline        amount of the group the receiver took from the partner in the unblocked run, mmol/L (0 = only a substitute)
function T = findNecessaryCrossFeeding(communityWT, communityMut, options, receiver, necessaryLoss, chunkSize)

if nargin < 5, necessaryLoss = 0.9; end
if nargin < 6, chunkSize = 8; end
maxGroups = 5;                                        % safety limit on the number of groups searched for
skipMets = {'h_e[u]','co2_e[u]','h2o_e[u]'};          % charge-balance and solvent terms, not nutrients
donor = 3 - receiver;

runOptions = options;
runOptions.runProductFVA = false;                     % the FVA does not change the trajectory

% unblocked runs
resultMut = dFBAComFSEOF(communityMut, runOptions);
resultWT  = dFBAComFSEOF(communityWT,  runOptions);
baselineMut = resultMut.biomassarr(receiver,end)/options.initBiomass(receiver);
baselineWT  = resultWT.biomassarr(receiver,end)/options.initBiomass(receiver);
if baselineMut < 1.05
    error('findNecessaryCrossFeeding:noGrowth','Species %d does not grow in the unblocked mutant run (fold %.3f), so there is nothing to test.', receiver, baselineMut);
end

% candidates: every non-medium metabolite the receiver can take up (substitutes included, not only the cross-fed ones)
names = resultMut.crossFedPoolNames(:);
[~,poolRows] = ismember(names, communityMut.mets(communityMut.indCom.Mcom));    % row of each metabolite in EXsp
canTakeUp = communityMut.indCom.EXsp(poolRows,receiver) > 0 & ~ismember(names, skipMets);
universe = find(canTakeUp);                                                     % positions in names
universeRxns = communityMut.indCom.EXsp(poolRows(universe), receiver);          % the receiver's exchange reactions
receivedAtBaseline = sum(resultMut.sameStepCrossArr(universe,receiver,:) + resultMut.delayedCrossArr(universe,receiver,:), 3);
fprintf('species %d: baseline fold %.3f; %d candidate metabolites\n', receiver, baselineMut, numel(universe));

setup = struct('model',communityMut,'options',runOptions,'receiver',receiver,'baselineFold',baselineMut,'necessaryLoss',necessaryLoss);

% search for necessary groups
remaining = true(numel(universe),1);                  % candidates not yet in a group (earlier groups stay open)
groups = {};  groupFold = [];
while any(remaining) && numel(groups) < maxGroups
    [stops, currentFold] = blockTest(setup, universeRxns(remaining));
    if ~stops
        if isempty(groups)
            fprintf('species %d keeps %.0f%% of its net growth when it cannot take up any non-medium metabolite: no dependency on cross-feeding in this model\n', ...
                receiver, 100*(1 - lostShare(currentFold, baselineMut)));
        else
            fprintf('blocking all remaining candidates does not stop growth: no further necessary group\n');
        end
        break
    end
    blocked = remaining;                              % growth stops with all of these blocked; narrow the set down
    candidatesNow = find(remaining);
    [~,byAmount] = sort(receivedAtBaseline(remaining), 'descend');   % metabolites received at baseline first, so group members cluster
    order = candidatesNow(byAmount)';
    for chunkStart = 1:chunkSize:numel(order)
        chunk = order(chunkStart:min(chunkStart+chunkSize-1, numel(order)));
        tryBlocked = blocked;  tryBlocked(chunk) = false;
        stopsWithout = false;
        if any(tryBlocked)
            [stopsWithout, foldWithout] = blockTest(setup, universeRxns(tryBlocked));
        end
        if stopsWithout
            blocked = tryBlocked;  currentFold = foldWithout;       % none of this chunk is needed
        elseif numel(chunk) > 1
            for member = chunk                                      % some member is needed: test them one at a time
                tryBlocked = blocked;  tryBlocked(member) = false;
                if any(tryBlocked)
                    [stopsWithout, foldWithout] = blockTest(setup, universeRxns(tryBlocked));
                    if stopsWithout
                        blocked = tryBlocked;  currentFold = foldWithout;
                    end
                end
            end
        end
    end
    groups{end+1} = find(blocked);                    %#ok<AGROW>
    groupFold(end+1) = currentFold;                   %#ok<AGROW>
    remaining(blocked) = false;
end
if isempty(groups)
    T = table();  return
end

% describe each group, confirm it is a dependency on the partner, and compare with the wild type
nGroups = numel(groups);
type = cell(nGroups,1);  metaboliteText = cell(nGroups,1);
[lostUptake, lostSecretion, lostWildType, receivedGroup] = deal(nan(nGroups,1));
wtSetup = setup;  wtSetup.model = communityWT;  wtSetup.baselineFold = baselineWT;
for groupIndex = 1:nGroups
    members = groups{groupIndex};
    memberNames = names(universe(members));
    if numel(members) == 1
        type{groupIndex} = 'necessary alone';
        metaboliteText{groupIndex} = memberNames{1};
    else
        type{groupIndex} = 'any one of';
        metaboliteText{groupIndex} = strjoin(memberNames', ' | ');
    end
    lostUptake(groupIndex) = lostShare(groupFold(groupIndex), baselineMut);
    donorRxns = nonzeros(communityMut.indCom.EXsp(poolRows(universe(members)), donor));
    if ~isempty(donorRxns)
        secretionOptions = runOptions;  secretionOptions.blockSecretionRxns = donorRxns;
        secretionResult = dFBAComFSEOF(communityMut, secretionOptions);
        lostSecretion(groupIndex) = lostShare(secretionResult.biomassarr(receiver,end)/options.initBiomass(receiver), baselineMut);
    end
    [~, foldWildType] = blockTest(wtSetup, universeRxns(members));
    lostWildType(groupIndex) = lostShare(foldWildType, baselineWT);
    receivedGroup(groupIndex) = sum(receivedAtBaseline(members));
    fprintf('group %d (%s): %s\n', groupIndex, type{groupIndex}, metaboliteText{groupIndex});
    if lostWildType(groupIndex) >= necessaryLoss
        fprintf('  the wild type also stops without it: a general requirement of this species, not an effect of the deletion\n');
    end
    if isnan(lostSecretion(groupIndex))
        fprintf('  the other species has no exchange for these metabolites, so the secretion block could not be run\n');
    end
end

T = table((1:nGroups)', type, metaboliteText, round(lostUptake,3), round(lostSecretion,3), round(lostWildType,3), receivedGroup, ...
    'VariableNames',{'group','type','metabolites','lostUptakeBlocked','lostSecretionBlocked','lostWildType','receivedAtBaseline'});
end

function [stops, foldValue] = blockTest(setup, blockedRxns)
% receiver fold when it cannot take up the given exchanges, and whether that counts as growth stopping
blockedOptions = setup.options;
blockedOptions.blockUptakeRxns = blockedRxns;
blockedResult = dFBAComFSEOF(setup.model, blockedOptions);
foldValue = blockedResult.biomassarr(setup.receiver,end)/setup.options.initBiomass(setup.receiver);
stops = lostShare(foldValue, setup.baselineFold) >= setup.necessaryLoss;
end

function share = lostShare(foldValue, baselineFold)
% share of the net growth (fold - 1) that is lost: 0 = unaffected, 1 = growth stops
share = 1 - (foldValue - 1)/max(baselineFold - 1, eps);
end
