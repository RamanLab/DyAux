function auxotrophTables = exportAuxotrophTables(single1, single2, mutual, outputName)
% Converts the sorted auxotroph score cell arrays into tables and writes ONE Excel workbook
% with one sheet per table. No CSV files are written.
%
%   single1 : deletion in organism A only   (sortedAuxotrophScoreSingle1)
%   single2 : deletion in organism B only   (sortedAuxotrophScoreSingle2)
%   mutual  : deletions in A and B          (sortedAuxotrophScoreMutual)
%   outputName : workbook name, default 'auxotroph_scores' (.xlsx is added)
%
% An input that is empty, missing or cannot be converted is skipped.
% Expected layout (one row per design):
%   column 1: deletion name(s)   column 2: score
%   column 3: [biomassA; biomassB]   column 4: [abundanceA; abundanceB]

    if nargin < 1, single1 = []; end
    if nargin < 2, single2 = []; end
    if nargin < 3, mutual  = []; end
    if nargin < 4 || isempty(outputName), outputName = 'auxotroph_scores'; end

    [folder, baseName] = fileparts(outputName);
    excelFile = fullfile(folder, [baseName '.xlsx']);

    % data, table name, sheet name, kind, organism that carries the deletion
    inputs = { single1, 'Single1', 'Single1_OrgA', 'single', 1;
               single2, 'Single2', 'Single2_OrgB', 'single', 2;
               mutual,  'Mutual',  'Mutual',       'mutual', 0 };

    auxotrophTables = struct();
    sheetNames = {};

    for k = 1:size(inputs, 1)
        data = inputs{k, 1};
        if isempty(data) || ~iscell(data)
            fprintf('Skipping %s: empty or not provided.\n', inputs{k, 2});
            continue
        end
        try
            auxotrophTables.(inputs{k, 2}) = buildTable(data, inputs{k, 4}, inputs{k, 5});
            sheetNames{end+1} = inputs{k, 3}; %#ok<AGROW>
        catch err
            warning('Skipping %s: %s', inputs{k, 2}, err.message);
        end
    end

    tableNames = fieldnames(auxotrophTables);
    if isempty(tableNames)
        warning('No tables were built, so no file was written.');
        return
    end

    % start from a clean workbook so no old sheets remain
    if exist(excelFile, 'file'), delete(excelFile); end

    warning('off', 'MATLAB:xlswrite:AddSheet');
    for k = 1:numel(tableNames)
        T = auxotrophTables.(tableNames{k});
        try
            writetable(T, excelFile, 'Sheet', sheetNames{k});
        catch
            % fallback in the same style as xlswrite with a header row
            cells = table2cell(T);
            for r = 1:numel(cells)
                if isnumeric(cells{r}) && isnan(cells{r}), cells{r} = ''; end
            end
            xlswrite(excelFile, [T.Properties.VariableNames; cells], sheetNames{k});
        end
        fprintf('%s: %d rows -> sheet "%s"\n', tableNames{k}, height(T), sheetNames{k});
    end
    warning('on', 'MATLAB:xlswrite:AddSheet');
    fprintf('Workbook written to %s\n', fullfile(pwd, excelFile));
end

%% ---------------------------------------------------------------- helpers
function T = buildTable(data, kind, deletedOrganism)
    if size(data, 2) < 4
        error('expected 4 columns (deletion, score, biomass, abundance), found %d', size(data, 2));
    end
    if ischar(data{1, 2}) || isstring(data{1, 2})      % header row: skip it
        data(1, :) = [];
    end
    emptyRow = all(cellfun(@isempty, data(:, 1:4)), 2);
    data = data(~emptyRow, :);
    if isempty(data)
        error('no data rows');
    end

    n = size(data, 1);
    deletionInOrgA = repmat({'NA'}, n, 1);
    deletionInOrgB = repmat({'NA'}, n, 1);
    scoreAux  = nan(n, 1);
    biomass   = nan(n, 2);
    abundance = nan(n, 2);

    for i = 1:n
        entry = data{i, 1};
        if strcmp(kind, 'mutual')
            if iscell(entry) && numel(entry) >= 2
                deletionInOrgA{i} = nameText(entry{1});
                deletionInOrgB{i} = nameText(entry{2});
            else
                deletionInOrgA{i} = nameText(entry);
            end
        elseif deletedOrganism == 1
            deletionInOrgA{i} = nameText(entry);
        else
            deletionInOrgB{i} = nameText(entry);
        end

        if isnumeric(data{i, 2}) && ~isempty(data{i, 2})
            scoreAux(i) = double(data{i, 2}(1));
        end
        biomass(i, :)   = pairOf(data{i, 3});
        abundance(i, :) = pairOf(data{i, 4});
    end

    T = table(deletionInOrgA, deletionInOrgB, scoreAux, ...
              biomass(:, 1), biomass(:, 2), abundance(:, 1), abundance(:, 2), ...
        'VariableNames', {'Deletion_in_OrgA', 'Deletion_in_OrgB', 'ScoreAux', ...
                          'BiomassA', 'BiomassB', 'AbundanceA', 'AbundanceB'});
end

function text = nameText(x)
% Turns a name, or a (nested) cell of names, into one string; empty becomes 'NA'.
    if iscell(x)
        parts = cellfun(@nameText, x(:)', 'UniformOutput', false);
        parts(strcmp(parts, 'NA')) = [];
        text = strjoin(parts, '; ');
    elseif ischar(x) || isstring(x)
        text = char(x);
    else
        text = '';
    end
    if isempty(text), text = 'NA'; end
end

function values = pairOf(x)
% Returns [A B] from a vector like [A; B]; missing values become NaN.
    values = nan(1, 2);
    if isnumeric(x) && ~isempty(x)
        x = double(x(:)');
        count = min(2, numel(x));
        values(1:count) = x(1:count);
    end
end
