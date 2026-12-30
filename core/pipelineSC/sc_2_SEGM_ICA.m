%%%%%%%% TRIG. DEF. AND SEGMENTATION %%%%%%%%

% Segment continuous PREP data into epochs using the EX_SETUP trigger definitions.
% Set prestim, poststim, and baseline in EX_SETUP. For optional trigger
% recoding, set seg.recodeFn to the experiment's recoding function.

clear data_all_prep data_all_prep_eogcorr data_all_prep_ses
clear data_all_segm data_all_segm_eogcorr data_all_segm_ses data_all_segm_ses_eogcorr data_all_segm_cnt
clear data_segm data_segm_eogcorr

poolobj

parfor ds =  1 : length(infile)
    if isempty(infile{ds})
        error(['There is no data in infile(',num2str(ds),').' ] );
    else
        disp(strcat(' [', num2str( round( 100 * ds / length(infile) ) ), '%] Loading DS', num2str(ds), ' - ', infile{ds}, ' file - prep data') );
        datatmp = load(infile{ds});
        data_all_prep(ds) = datatmp.data_prep;
    end
end

switch rc.dataFormat
    case {'bdf', 'eeglab', 'ctf', 'itab-sim', 'syn-sim', 'itab'}
        infile_all = sc_reading(loadFolder, '*_PREP.mat');
    otherwise
        error('ASCT:UnsupportedDataFormat', 'Unsupported data format: %s', rc.dataFormat);
end

infile = infile_all;
if design.concatSes
    firstSession = false(size(infile));
    for ds = 1:numel(infile)
        [~, name] = fileparts(infile{ds});
        firstSession(ds) = str2double(name(design.sesPosStart:design.sesPosEnd)) == 1;
    end
    infile = infile(firstSession);
end

if exist('begId', 'var') && exist('endId', 'var')
    infile = infile(begId:endId);
end

%% RELEVANT TRIGGER LIST

seg.final_trig_list = {};
for i = 1:length(design.COND)
    for j = 1:length(design.COND(i).trig)
        for k = 1:length(design.COND(i).trig{1,j})
            seg.final_trig_list = [seg.final_trig_list design.COND(i).trig{1,j}{1,k}];
        end
    end
end
if ~ischar(seg.final_trig_list{1})  % triggers are numeric
    seg.final_trig_list = unique(cell2mat(seg.final_trig_list));
end

clear j k

%% SEGMENT AND SAVE EACH DATASET

saveFolder = fullfile(rc.analysisFolder, '2_SEGMENTED');
if ~isfolder(saveFolder)
    mkdir(saveFolder);
end

useEogCorrection = rc.eeg && (~isempty(chan.eog) || ~isempty(chan.addMockEOG));
saveOptions = {'-v7.3'};
if ~rc.saveCompress
    saveOptions{end+1} = '-nocompression';
end

if rc.useParallel > 0
    numWorkers = rc.useParallel;
    workerSeg = seg;
    if isfield(seg, 'recodeFn') && ~isempty(seg.recodeFn) && ~isa(seg.recodeFn, 'function_handle')
        workerSeg.recodeFn = str2func(seg.recodeFn);
    end
    parfor (ds = 1:numel(infile), numWorkers)
        segmentAndSave(infile{ds}, saveFolder, rc, chan, filter, workerSeg, design, useEogCorrection, saveOptions);
    end
else
    for ds = 1:numel(infile)
        segmentAndSave(infile{ds}, saveFolder, rc, chan, filter, seg, design, useEogCorrection, saveOptions);
    end
end

save(fullfile(saveFolder, '_SEGM_param.mat'), 'seg');
save(fullfile(saveFolder, '_SEGM_infile.mat'), 'infile');

function segmentAndSave(prepFile, saveFolder, rc, chan, filter, seg, design, useEogCorrection, saveOptions)
    [prepFolder, prepName, extension] = fileparts(prepFile);
    fprintf('Segmenting %s\n', prepName);
    [data_segm, data_segm_eogcorr] = loadAndSegment(prepFile, rc, chan, filter, seg, useEogCorrection);
    outputName = regexprep(prepName, '_PREP$', '');

    if design.concatSes
        prefix = prepName(1:design.sesPosStart-1);
        suffix = prepName(design.sesPosEnd+1:end);
        sessionWidth = design.sesPosEnd - design.sesPosStart + 1;
        outputName = regexprep([prefix suffix], '_?_PREP$', '');

        firstSession = rmfield(data_segm, {'trial', 'time'});
        if useEogCorrection
            firstSessionEog = rmfield(data_segm_eogcorr, {'trial', 'time'});
        end
        cfg = struct('keepsampleinfo', 'no');
        for session = 2:design.concatSes
            sessionName = [prefix sprintf('%0*d', sessionWidth, session) suffix];
            sessionFile = fullfile(prepFolder, [sessionName extension]);
            fprintf('Segmenting %s\n', sessionName);
            [sessionData, sessionEog] = loadAndSegment(sessionFile, rc, chan, filter, seg, useEogCorrection);
            data_segm = ft_appenddata(cfg, data_segm, sessionData);
            if useEogCorrection
                data_segm_eogcorr = ft_appenddata(cfg, data_segm_eogcorr, sessionEog);
            end
        end
        data_segm = finalizeMergedSessions(data_segm, firstSession, outputName);
        if useEogCorrection
            data_segm_eogcorr = finalizeMergedSessions(data_segm_eogcorr, firstSessionEog, outputName);
        end
    end

    % Write complete MAT files before publishing the names read by Stage 2.
    tempStem = tempname(saveFolder);
    tempMain = [tempStem '.mat'];
    tempEog = [tempStem '_EOGcorr.mat'];
    cleanup = onCleanup(@() deleteTemporaryFiles({tempMain, tempEog}));
    save(tempMain, 'data_segm', saveOptions{:});
    if useEogCorrection
        save(tempEog, 'data_segm_eogcorr', saveOptions{:});
        movefile(tempEog, fullfile(saveFolder, [outputName '_SEGM_EOGcorr.mat']), 'f');
    end
    movefile(tempMain, fullfile(saveFolder, [outputName '_SEGM.mat']), 'f');
    fprintf('Saved segmented dataset %s\n', outputName);
end

function [dataSegm, dataSegmEog] = loadAndSegment(prepFile, rc, chan, filter, seg, useEogCorrection)
    if ~isfile(prepFile)
        error('ASCT:MissingPreprocessedFile', 'Preprocessed file not found: %s', prepFile);
    end
    prep = load(prepFile, 'data_prep');
    prepEog = [];
    if useEogCorrection
        eogFile = regexprep(prepFile, '_PREP\.mat$', '_PREP_EOGcorr.mat');
        if ~isfile(eogFile)
            error('ASCT:MissingEogCorrectedFile', 'Missing EOG-corrected file for %s: %s', prepFile, eogFile);
        end
        corrected = load(eogFile, 'data_prep');
        prepEog = corrected.data_prep;
        if ~strcmp(prep.data_prep.hdr.dsname, prepEog.hdr.dsname)
            error('ASCT:MismatchedPreprocessedFiles', ...
                'Dataset names in the headers do not match for %s and %s.', prepFile, eogFile);
        end
    end
    [dataSegm, dataSegmEog] = sc_segment(prepFile, prep.data_prep, prepEog, rc, chan, filter, seg);
end

function data = finalizeMergedSessions(data, firstSession, outputName)
    if isfield(data, 'trialinfo')
        data.trialinfo(:,2) = (1:size(data.trialinfo, 1)).';
    end
    data.hdr = firstSession.hdr;
    data.hdr.dsname = outputName;
    if ~isfield(data, 'grad') && isfield(firstSession, 'grad')
        data.grad = firstSession.grad;
    end
    if ~isfield(data, 'elec') && isfield(firstSession, 'elec')
        data.elec = firstSession.elec;
    end
end

function deleteTemporaryFiles(files)
    for i = 1:numel(files)
        if isfile(files{i})
            delete(files{i});
        end
    end
end
