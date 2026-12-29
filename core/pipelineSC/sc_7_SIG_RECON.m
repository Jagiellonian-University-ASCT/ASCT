function sc_7_SIG_RECON(rc, design, loc, con, begId, endId)
% Reconstruct and save ROI signals one recording at a time.
reconstructUncorrected = isfield(con, 'unc') && con.unc;
reconstructCorrected = con.lc == 1;

sourceFolder = fullfile(rc.analysisFolder, '7_SOURCEACT');
if isfield(rc, 'iclocName')
    inputFolder = fullfile(rc.expFolder, rc.iclocName);
else
    inputFolder = rc.analysisFolder;
end
icaFolder = fullfile(inputFolder, '6_ICA2');
iclocFolder = fullfile(inputFolder, '7_SOURCEACT', 'icloc');
if ~isfolder(icaFolder) || ~isfolder(iclocFolder)
    error('ASCT:MissingReconstructionInputFolder', ...
        'Stage 9 requires both input folders: %s and %s.', icaFolder, iclocFolder);
end

icaFiles = sc_reading(icaFolder, '*_ica2.mat');
if begId > 0 && endId > 0
    icaFiles = icaFiles(begId:endId);
end
numDatasets = numel(icaFiles);
datasetNames = cell(numDatasets, 1);
sourceFiles = cell(numDatasets, 1);
for ds = 1:numDatasets
    [~, name] = fileparts(icaFiles{ds});
    datasetNames{ds} = regexprep(name, '_ica2$', '');
    sourceFiles{ds} = fullfile(iclocFolder, [datasetNames{ds} '_icloc.mat']);
    if ~isfile(sourceFiles{ds})
        error('ASCT:MissingSourceLocalization', ...
            'No matching ICLOC file for %s. Expected %s.', icaFiles{ds}, sourceFiles{ds});
    end
end

conditions = prepareConditions(design, datasetNames, sourceFolder, ...
    reconstructUncorrected, reconstructCorrected);
% Sessions that can write the same MRI segmentation cache run on one worker.
groups = num2cell((1:numDatasets).');
if rc.useParallel > 0 && ~isempty(rc.mriRawFolder) && ~isfield(loc, 'indiv_coords')
    if strcmp(rc.dataFormat, 'itab-sim')
        groups = {(1:numDatasets).'};
    else
        idPositions = design.idPosStart:design.idPosEnd;
        mriNames = cellfun(@(name) name(idPositions), datasetNames, 'UniformOutput', false);
        [~, ~, mriGroup] = unique(mriNames, 'stable');
        groups = accumarray(mriGroup, (1:numDatasets).', [], @(rows) {sort(rows)});
    end
end

results = cell(numel(groups), 1);
numCompleted = 0;
if rc.useParallel > 0
    pool = gcp('nocreate');
    if ~isempty(pool) && pool.NumWorkers ~= rc.useParallel
        delete(pool);
        pool = [];
    end
    if isempty(pool)
        parpool(rc.useParallel);
    end

    progressQueue = parallel.pool.DataQueue;
    listener = afterEach(progressQueue, @reportCompleted);
    progressCleanup = onCleanup(@() delete(listener));
    numWorkers = rc.useParallel;
    parfor (group = 1:numel(groups), numWorkers)
        results{group} = reconstructGroup(groups{group}, datasetNames, icaFiles, ...
            sourceFiles, conditions, rc, design, loc, con, reconstructUncorrected, ...
            reconstructCorrected, @(name) send(progressQueue, name));
    end
    % All workers have sent their messages. Let the client finish reporting them.
    while numCompleted < numDatasets
        pause(0.01);
    end
else
    for group = 1:numel(groups)
        results{group} = reconstructGroup(groups{group}, datasetNames, icaFiles, ...
            sourceFiles, conditions, rc, design, loc, con, reconstructUncorrected, ...
            reconstructCorrected, @reportCompleted);
    end
end

trialCounts = zeros(numDatasets, numel(conditions));
removed = cell(size(trialCounts));
missingTriggers = cell(size(trialCounts));
for group = 1:numel(groups)
    trialCounts(groups{group}, :) = results{group}.trialCounts;
    removed(groups{group}, :) = results{group}.removed;
    missingTriggers(groups{group}, :) = results{group}.missingTriggers;
end

variableNames = [{'ds', 'id'}, arrayfun(@(dc) sprintf('DC%d', dc), ...
    1:numel(conditions), 'UniformOutput', false)];
trialCount = array2table([num2cell((1:numDatasets).'), datasetNames, num2cell(trialCounts)], ...
    'VariableNames', variableNames);
writetable(trialCount, fullfile(sourceFolder, 'trial_count.xls'), ...
    'WriteRowNames', true, 'WriteMode', 'overwrite');
writeReconstructionLog(fullfile(sourceFolder, 'removed_log.txt'), 'a', removed);
writeReconstructionLog(fullfile(sourceFolder, 'Trigger_log.txt'), 'wt', missingTriggers);

    function reportCompleted(name)
        numCompleted = numCompleted + 1;
        fprintf(' [%d%%] Finished signal reconstruction for DS: %s\n', ...
            floor(100 * numCompleted / numDatasets), name);
    end
end

function conditions = prepareConditions(design, datasetNames, sourceFolder, useUncorrected, useCorrected)
conditions = repmat(struct('name', '', 'triggers', {{}}, 'folder', '', ...
    'wrongGroup', [], 'wrongSession', []), 1, numel(design.DC));
for dc = 1:numel(design.DC)
    condition = design.DC(dc);
    accepted = condition.COND;
    if isempty(accepted)
        accepted = design.COND.name;
    end
    names = cell(1, numel(accepted));
    triggers = {};
    for index = 1:numel(accepted)
        match = find(strcmp(design.COND.name, string(accepted(index))));
        if ~isscalar(match)
            error('ASCT:UnknownReconstructionCondition', ...
                'DC%d condition %s must match one entry in design.COND.name.', dc, string(accepted(index)));
        end
        names{index} = design.COND.name{match};
        triggers = [triggers, reshape(design.COND.trig{match}, 1, [])]; %#ok<AGROW>
    end
    conditions(dc).name = strrep(strjoin(names, '__'), '-', '_');
    conditions(dc).triggers = triggers;

    wrongGroup = false(size(datasetNames));
    if isfield(design, 'grpPosStart') && isfield(design, 'grpPosEnd') && ...
            isfield(condition, 'GRP') && ~isempty(condition.GRP)
        positions = design.grpPosStart:design.grpPosEnd;
        wrongGroup = ~cellfun(@(name) any(strcmp(condition.GRP, name(positions))), datasetNames);
    end
    wrongSession = false(size(datasetNames));
    if isfield(design, 'sesPosStart') && isfield(design, 'sesPosEnd') && ...
            isfield(condition, 'SES') && ~isempty(condition.SES)
        positions = design.sesPosStart:design.sesPosEnd;
        wrongSession = ~cellfun(@(name) any(strcmp(condition.SES, name(positions))), datasetNames);
    end
    conditions(dc).wrongGroup = wrongGroup;
    conditions(dc).wrongSession = wrongSession;

    folder = fullfile(sourceFolder, sprintf('DC%d', dc));
    conditions(dc).folder = folder;
    if ~isfolder(folder)
        mkdir(folder);
    end
    if useUncorrected && ~isfolder(fullfile(folder, 'unc'))
        mkdir(folder, 'unc');
    end
    if useCorrected && ~isfolder(fullfile(folder, 'lc'))
        mkdir(folder, 'lc');
    end
end
end

function result = reconstructGroup(rows, datasetNames, icaFiles, sourceFiles, conditions, ...
    rc, design, loc, con, useUncorrected, useCorrected, reportCompleted)
numConditions = numel(conditions);
result.trialCounts = zeros(numel(rows), numConditions);
result.removed = cell(numel(rows), numConditions);
result.missingTriggers = cell(numel(rows), numConditions);
for i = 1:numel(rows)
    ds = rows(i);
    name = datasetNames{ds};
    [counts, removed, missingTriggers] = reconstructDataset(ds, name, icaFiles{ds}, ...
        sourceFiles{ds}, conditions, rc, design, loc, con, useUncorrected, useCorrected);
    result.trialCounts(i, :) = counts;
    result.removed(i, :) = removed;
    result.missingTriggers(i, :) = missingTriggers;
    reportCompleted(name);
end
end

function [counts, removed, missingTriggers] = reconstructDataset(ds, name, icaFile, ...
    sourceFile, conditions, rc, design, loc, con, useUncorrected, useCorrected)
numConditions = numel(conditions);
counts = zeros(1, numConditions);
removed = cell(1, numConditions);
missingTriggers = cell(1, numConditions);
if ~useUncorrected && ~useCorrected
    return
end

wrongGroup = arrayfun(@(condition) condition.wrongGroup(ds), conditions);
wrongSession = arrayfun(@(condition) condition.wrongSession(ds), conditions);
eligible = ~wrongGroup & ~wrongSession;
for dc = find(~eligible)
    reasons = {};
    if wrongGroup(dc)
        reasons{end+1} = 'Cannot find ds Groups in DC groups'; %#ok<AGROW>
    end
    if wrongSession(dc)
        reasons{end+1} = 'Cannot find ds Sessions in DC groups'; %#ok<AGROW>
    end
    removed{dc} = sprintf('(DC%d) DS%d NOT RECONSTRUCTED! - %s - %s', ...
        dc, ds, name, strjoin(reasons, ', '));
end
if ~any(eligible)
    return
end

icaFileData = load(icaFile, 'data_ica2');
data = icaFileData.data_ica2;
ica = data.ICA.iter(data.ICA.best_iter.index);
if ica.brain_ic_number < numel(loc.ROI)
    for dc = find(eligible)
        removed{dc} = sprintf('(DC%d) DS%d NOT RECONSTRUCTED! - %s - Too few brain components: %d', ...
            dc, ds, name, ica.brain_ic_number);
    end
    return
end

trialIndices = cell(1, numConditions);
for dc = find(eligible)
    triggers = conditions(dc).triggers;
    matches = cell(size(triggers));
    for k = 1:numel(triggers)
        matches{k} = find(data.trialinfo(:,1) == triggers{k});
    end
    trialIndices{dc} = vertcat(matches{:});
    if isempty(trialIndices{dc})
        missingTriggers{dc} = sprintf('(DC%d) No appropriate triggers found for %s.', dc, name);
    end
end
hasTrials = ~cellfun(@isempty, trialIndices);
if ~any(hasTrials)
    return
end

trialLength = size(data.trial{1}, 2);
sampleRate = data.fsample;
clear data icaFileData
sourceFileData = load(sourceFile, 'data_icloc');
mriName = name(design.idPosStart:design.idPosEnd);
signals = projectRoiSignals(ica, sourceFileData.data_icloc, mriName, rc, loc);
clear ica sourceFileData

% Leakage correction uses the full time course, before selecting trials for a DC.
if useCorrected
    corrected = ROInets.closest_orthogonal_matrix(signals')';
end
if ~useUncorrected
    clear signals
end
for dc = find(hasTrials)
    condition = conditions(dc);
    selected = trialIndices{dc};

    if isfield(loc, 'simROI')
        temp_loc_ROI = loc.ROI;
        save(fullfile(condition.folder, [name '_temp_loc_ROI.mat']), 'temp_loc_ROI', '-v6');
    end
    if useUncorrected
        data_sigroi_unc = struct();
        data_sigroi_unc.(condition.name) = selectRoiTrials(signals, selected, trialLength, sampleRate, con.decimate);
        save(fullfile(condition.folder, 'unc', [name '_sigroi_unc.mat']), 'data_sigroi_unc', '-v6');
        clear data_sigroi_unc
    end
    if useCorrected
        data_sigroi = struct();
        data_sigroi.(condition.name) = selectRoiTrials(corrected, selected, trialLength, sampleRate, con.decimate);
        save(fullfile(condition.folder, 'lc', [name '_sigroi_lc.mat']), 'data_sigroi', '-v6');
        clear data_sigroi
    end
    counts(dc) = numel(selected);
end
end

function signals = projectRoiSignals(ica, sources, mriName, rc, loc)
[sourcePositions, roiPositions] = reconstructionPositions(sources, mriName, rc, loc);
numSamples = size(ica.IC_sig, 2);
signals = zeros(numel(loc.ROI), numSamples);
brainComponents = ica.brain_ic;
numComponentRows = max(brainComponents);
scale = 0.01 * max(abs(ica.mixing(:, brainComponents)), [], 1);
[found, sourceIndex] = ismember(brainComponents, [sources.time]);
if ~all(found)
    error('ASCT:MissingComponentSource', 'ICLOC data for %s lack source data for selected brain components.', mriName);
end

for roi = 1:numel(loc.ROI)
    distance = sqrt(sum((sourcePositions - roiPositions(roi,:)).^2, 2));
    [~, closest] = min(distance);
    xyz = sourcePositions(closest,:);
    position = find(all(sources(1).pos == xyz, 2));
    if ~isscalar(position) || isempty(sources(1).avg.mom{position})
        error('ASCT:InvalidRoiSourcePosition', 'ROI %s has no unique dipole inside the brain for %s.', ...
            loc.ROI(roi).name, mriName);
    end

    % Retain the component row order used when summing each dipole direction.
    x = zeros(numComponentRows, numSamples);
    y = x;
    z = x;
    for component = 1:numel(brainComponents)
        j = brainComponents(component);
        moments = sources(sourceIndex(component)).avg.mom{position};
        primary = scale(component) * ica.IC_sig(j,:);
        x(j,:) = moments(1) * primary;
        y(j,:) = moments(2) * primary;
        z(j,:) = moments(3) * primary;
    end
    [~, scores] = pca([sum(x,1)', sum(y,1)', sum(z,1)']);
    signals(roi,:) = scores(:,1)';
end
end

function [positions, roiPositions] = reconstructionPositions(sources, mriName, rc, loc)
roiRows = arrayfun(@(roi) reshape(roi.pos, 1, 3), loc.ROI, 'UniformOutput', false);
roiPositions = vertcat(roiRows{:});
if isempty(rc.mriRawFolder)
    positions = sources(1).pos;
    return
end

mriFolder = fullfile(rc.expFolder, rc.mriRawFolder, mriName, 'SC');
if strcmp(rc.dataFormat, 'itab-sim')
    mriFolder = '/mnt/devv/Exp/SIM/ITAB-sim-scan/0_mri/mrtlne88_0101/SC';
end
model = load(fullfile(mriFolder, 'sourcemodel_indiv_acpc.mat'), 'sourcemodel_indiv_acpc');
model = model.sourcemodel_indiv_acpc;
positions = model.pos;
positions(~model.inside,:) = positions(~model.inside,:) .* 1000;

if ~isfield(loc, 'indiv_coords')
    template = load('template_grid_MNI_5mm.mat', 'template_grid_MNI');
    template = ft_convert_units(template.template_grid_MNI, 'mm');
    segmentationFile = fullfile(mriFolder, 'mri_acpc_seg.mat');
    if isfile(segmentationFile)
        mriSegmented = ft_read_mri(segmentationFile);
    else
        mri = ft_read_mri(fullfile(mriFolder, 'mri_acpc.mat'));
        mri_acpc_seg = ft_volumesegment(struct('output', 'brain'), mri);
        mri_acpc_seg.anatomy = mri.anatomy;
        save(segmentationFile, 'mri_acpc_seg');
        mriSegmented = mri_acpc_seg;
    end

    cfg = struct('warpmni', 'yes', 'template', template, 'nonlinear', 'yes', ...
        'mri', mriSegmented, 'unit', 'mm', 'inwardshift', -20);
    warpedTemplate = ft_prepare_sourcemodel(cfg);
    for roi = 1:size(roiPositions, 1)
        distance = sqrt(sum((template.pos - roiPositions(roi,:)).^2, 2));
        [~, closest] = min(distance);
        roiPositions(roi,:) = warpedTemplate.pos(closest,:);
    end
end
end

function result = selectRoiTrials(signals, selected, trialLength, sampleRate, decimation)
if decimation == 0
    outputLength = trialLength;
else
    outputLength = ceil(trialLength / decimation);
    sampleRate = sampleRate / decimation;
end
numRois = size(signals, 1);
numTrials = numel(selected);
result.signal = zeros(numRois, numTrials * outputLength);
result.trialen = outputLength;
result.sampling_rate = sampleRate;
for roi = 1:numRois
    trials = reshape(signals(roi,:), trialLength, []);
    trials = trials(:,selected);
    if decimation ~= 0
        downsampled = zeros(outputLength, numTrials);
        for trial = 1:numTrials
            downsampled(:,trial) = decimate(trials(:,trial), decimation);
        end
        trials = downsampled;
    end
    result.signal(roi,:) = reshape(trials, 1, []);
end
end

function writeReconstructionLog(filename, mode, messages)
fid = fopen(filename, mode);
if fid < 0
    error('ASCT:CannotWriteReconstructionLog', 'Cannot open log file %s.', filename);
end
cleanup = onCleanup(@() fclose(fid));
for i = 1:numel(messages)
    if ~isempty(messages{i})
        fprintf(fid, '%s\n', messages{i});
    end
end
end
