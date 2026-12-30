% Reject artifacts in one segmented recording at a time, before ICA1.

clear data_all_segm data_all_segm_eogcorr data_all_arj data_all_arj_eogcorr data_segm
loadFolder = fullfile(rc.analysisFolder, '2_SEGMENTED');
if ~isfolder(loadFolder)
    error('ASCT:MissingSegmentedFolder', 'Segmented data folder not found: %s', loadFolder);
end
infile_all = sc_reading(loadFolder, '*_SEGM.mat');
infile = infile_all;
if exist('begId', 'var') && exist('endId', 'var')
    infile = infile(begId:endId);
end
if ~exist('begId', 'var')
    begId = 1;
end

saveFolder = fullfile(rc.analysisFolder, '3_ARTIFREE');
if ~isfolder(saveFolder)
    mkdir(saveFolder);
end

simulated = any(strcmp(rc.dataFormat, {'itab-sim', 'syn-sim'}));
useEogCorrection = rc.eeg && (~isempty(chan.eog) || ~isempty(chan.addMockEOG));
plotFolder = fullfile(saveFolder, 'chanvar');
if ~simulated && ~isfolder(plotFolder)
    mkdir(plotFolder);
end

results = cell(numel(infile), 1);
if rc.useParallel > 0
    numWorkers = rc.useParallel;
    parfor (ds = 1:numel(infile), numWorkers)
        results{ds} = rejectAndSave(infile{ds}, saveFolder, plotFolder, ...
            rc, ar, simulated, useEogCorrection);
    end
else
    for ds = 1:numel(infile)
        results{ds} = rejectAndSave(infile{ds}, saveFolder, plotFolder, ...
            rc, ar, simulated, useEogCorrection);
    end
end

infile = replace(infile, '_SEGM.mat', '.mat');
if simulated
    return
end

REPORT = writeArtifactReports(saveFolder, results, ar, useEogCorrection);
save(fullfile(saveFolder, '_ARTF_param.mat'), 'ar');
save(fullfile(saveFolder, '_ARTF_infile.mat'), 'infile');
if isempty(results) || all(cellfun(@(result) ~isempty(result.rejectionReason), results))
    error('ASCT:NoArtifactFreeDatasets', 'No datasets remain after Stage 2 artifact rejection.');
end

function result = rejectAndSave(segmFile, saveFolder, plotFolder, rc, ar, simulated, useEogCorrection)
    loaded = load(segmFile, 'data_segm');
    data = loaded.data_segm;
    clear loaded
    result.name = data.hdr.dsname;
    fprintf('Artifact rejection for %s\n', result.name);

    if simulated
        saveArtifactFreeData(saveFolder, result.name, data, true);
        return
    end

    data = sc_fixsampleinfo(data);
    if rc.eeg
        channelTypes = data.hdr.actualchantype;
    elseif numel(data.label) == numel(data.hdr.label)
        channelTypes = data.hdr.chantype;
    else
        error('ASCT:ArtifactChannelTypes', 'Inconsistent MEG channel labels in %s.', segmFile);
    end
    signalChannels = find(ismember(channelTypes, {'eeg', 'meg', 'mag', 'meggrad', 'megmag'}));
    if isempty(signalChannels)
        error('ASCT:NoArtifactChannels', 'No EEG or MEG channels found in %s.', segmFile);
    end

    originalVariance = channelTrialVariance(data, signalChannels, ar.temp_trim_trial_frac);
    result.varUncorrected = summarizeChannelVariance(originalVariance, ar);
    result.varCorrected = [];
    if useEogCorrection
        eogFile = replace(segmFile, '_SEGM.mat', '_SEGM_EOGcorr.mat');
        if ~isfile(eogFile)
            error('ASCT:MissingArtifactEogFile', 'No EOG-corrected counterpart for %s. Expected %s.', segmFile, eogFile);
        end
        loaded = load(eogFile, 'data_segm_eogcorr');
        corrected = sc_fixsampleinfo(loaded.data_segm_eogcorr);
        clear loaded
        if ~strcmp(result.name, corrected.hdr.dsname) || ...
                numel(data.trial) ~= numel(corrected.trial) || ...
                ~isequaln(data.sampleinfo, corrected.sampleinfo)
            error('ASCT:MismatchedArtifactTrialPair', ...
                'Recording names or trial boundaries differ between %s and %s.', segmFile, eogFile);
        end
        eegChannels = find(strcmp(corrected.hdr.actualchantype, 'eeg'));
        meegchan_labels = corrected.label(eegChannels);
        originalLabels = data.label(signalChannels);
        if isempty(meegchan_labels) || ...
                ~isequal(sort(lower(string(meegchan_labels(:)))), ...
                    sort(lower(string(originalLabels(:)))))
            error('ASCT:MismatchedArtifactChannelPair', ...
                'EEG labels differ between %s and %s.', segmFile, eogFile);
        end
        decisionVariance = channelTrialVariance(corrected, eegChannels, ar.temp_trim_trial_frac);
        result.varCorrected = summarizeChannelVariance(decisionVariance, ar);
        channelVariance = result.varCorrected;
    else
        meegchan_labels = data.label(signalChannels);
        decisionVariance = originalVariance;
        channelVariance = result.varUncorrected;
    end
    clear originalVariance

    [spread, ~, upperQuartile] = sc_iqr(channelVariance);
    result.channelThreshold = upperQuartile + ar.chIQR * spread;
    badChannels = channelVariance > result.channelThreshold;
    result.badChannelLabels = meegchan_labels(badChannels);
    result.badChannelIqr = (channelVariance(badChannels) - upperQuartile) / spread;
    result.rejectionReason = '';
    result.trial = struct('ntr_pre', numel(data.trial), 'ntr_post', 0, 'ntr_rmv', 0, ...
        'rmv_per', 0, 'ntr_var', 0, 'rmv_tr_var', [], 'ntr_ren', 0, 'rmv_tr_ren', [], ...
        'ntr_ran', 0, 'rmv_tr_ran', [], 'ntr_msc', 0, 'rmv_tr_msc', [], 'muscle_peak_z', []);
    result.varianceIqr = [];
    if nnz(badChannels) > ar.chRmLimit
        result.rejectionReason = 'too many bad channels';
    elseif all(badChannels)
        result.rejectionReason = 'no EEG or MEG channels left';
    end
    plotChannelVariance(result, plotFolder, ar.chIQR);
    if ~isempty(result.rejectionReason)
        return
    end

    cfg = struct();
    cfg.channel = data.label(~ismember(lower(string(data.label)), lower(string(result.badChannelLabels))));
    data = ft_selectdata(cfg, data);
    if useEogCorrection
        cfg.channel = corrected.label(~ismember(lower(string(corrected.label)), ...
            lower(string(result.badChannelLabels))));
        corrected = ft_selectdata(cfg, corrected);
    end

    trialVariance = mean(decisionVariance(~badChannels, :), 1);
    clear decisionVariance
    [spread, lowerQuartile, upperQuartile] = sc_iqr(trialVariance);
    keep = (lowerQuartile - ar.varIQR_down * spread < trialVariance) & ...
        (trialVariance <= upperQuartile + ar.varIQR * spread);
    result.trial.rmv_tr_var = reshape(find(~keep), 1, []);
    result.trial.ntr_var = numel(result.trial.rmv_tr_var);
    result.varianceIqr = (trialVariance(~keep) - upperQuartile) / spread;
    originalTrial = reshape(find(keep), 1, []);
    if isempty(originalTrial)
        result.rejectionReason = 'no trials left after variance rejection';
        result.trial.ntr_rmv = result.trial.ntr_pre;
        result.trial.rmv_per = 100;
        return
    end
    cfg = struct('trials', originalTrial);
    data = sc_fix_chantype(ft_selectdata(cfg, data));
    if useEogCorrection && ar.rangeThr
        corrected = ft_selectdata(cfg, corrected);
    end

    signalLabels = data.label(ismember(data.hdr.actualchantype, {'eeg', 'meg', 'mag', 'meggrad', 'megmag'}));
    if ar.rangeThr
        cfg = [];
        cfg.continuous = 'no';
        cfg.artfctdef.threshold.range = ar.rangeThr;
        cfg.artfctdef.threshold.bpfilter = 'no';
        cfg.artfctdef.threshold.channel = signalLabels;
        if useEogCorrection
            cfg = ft_artifact_threshold(cfg, corrected);
        else
            cfg = ft_artifact_threshold(cfg, data);
        end
        [data, removed] = rejectMarkedTrials(cfg, data);
        result.trial.rmv_tr_ran = originalTrial(removed);
        result.trial.ntr_ran = nnz(removed);
        originalTrial(removed) = [];
    end
    clear corrected

    if ~isempty(originalTrial)
        cfg = [];
        cfg.continuous = 'no';
        cfg.artfctdef.muscle.bpfilter = 'yes';
        cfg.artfctdef.muscle.bpfreq = [ar.muscHP ar.muscLP];
        cfg.artfctdef.muscle.bpfilttype = 'but';
        cfg.artfctdef.muscle.hilbert = 'yes';
        cfg.artfctdef.muscle.boxcar = 0.5;
        cfg.artfctdef.muscle.channel = signalLabels;
        cfg.artfctdef.muscle.cutoff = ar.muscThr;
        cfg.artfctdef.muscle.interactive = 'no';
        cfg.artfctdef.muscle.keepintermediate = 'yes';
        cfg = ft_artifact_muscle(cfg, data);
        peakZ = nan(size(originalTrial));
        if isfield(cfg.artfctdef.muscle, 'datagui')
            detector = cfg.artfctdef.muscle.datagui;
            % zval is the score FieldTrip compares with the cutoff.
            if isfield(detector, 'zval') && numel(detector.zval) == numel(peakZ)
                peakZ(:) = cellfun(@(z) max(z, [], 'omitnan'), detector.zval);
            end
            % Keep the scores out of the saved artifact-rejection configuration.
            cfg.artfctdef.muscle = rmfield(cfg.artfctdef.muscle, 'datagui');
            clear detector
        end
        [data, removed] = rejectMarkedTrials(cfg, data);
        result.trial.rmv_tr_msc = originalTrial(removed);
        result.trial.muscle_peak_z = peakZ(removed);
        result.trial.ntr_msc = nnz(removed);
        originalTrial(removed) = [];
    end

    result.trial.ntr_post = numel(originalTrial);
    result.trial.ntr_rmv = result.trial.ntr_pre - result.trial.ntr_post;
    result.trial.rmv_per = round(100 * result.trial.ntr_rmv / result.trial.ntr_pre);
    if isempty(originalTrial)
        result.rejectionReason = 'no trials left after range or muscle rejection';
        return
    end
    channelTypes = data.hdr.actualchantype;
    if rc.eeg
        cfg = [];
        cfg.reref = 'yes';
        cfg.refchannel = data.label(strcmp(channelTypes, 'eeg'));
        cfg.refmethod = 'avg';
        data = ft_preprocessing(cfg, data);
    end
    data.hdr.dsname = result.name;
    data.hdr.actualchantype = channelTypes;
    saveArtifactFreeData(saveFolder, result.name, data, rc.saveCompress);
end

function variance = channelTrialVariance(data, channels, trimFraction)
    variance = zeros(numel(channels), numel(data.trial));
    for trial = 1:numel(data.trial)
        signal = data.trial{trial}(channels, :);
        trim = round(length(signal) * trimFraction);
        variance(:, trial) = std(signal(:, trim+1:end-trim), [], 2, 'omitnan').^2;
    end
end

function summary = summarizeChannelVariance(variance, ar)
    if ar.chWorstFraction
        % Keep the existing ascending-rank subset for the channel summary only.
        numTrials = min(size(variance, 2), ceil(size(variance, 2) / ar.chWorstFraction));
        variance = sort(variance, 2);
        variance = variance(:, 1:numTrials);
    end
    if ar.chTrimMean
        summary = trimmean(variance, 100 - ar.chTrimMean, 2);
    else
        summary = mean(variance, 2);
    end
end

function [data, removed] = rejectMarkedTrials(cfg, data)
    % FieldTrip's complete rejection removes any trial overlapping an artifact.
    before = data.sampleinfo;
    if isfield(cfg.artfctdef, 'threshold')
        intervals = cfg.artfctdef.threshold.artifact;
    else
        intervals = cfg.artfctdef.muscle.artifact;
    end
    if istable(intervals)
        intervals = table2array(intervals(:, 1:2));
    end
    % Handle the all-rejected case before FieldTrip raises "No trials left".
    removed = false(size(before, 1), 1);
    for interval = 1:size(intervals, 1)
        removed = removed | (before(:,1) <= intervals(interval,2) & before(:,2) >= intervals(interval,1));
    end
    if all(removed)
        data = [];
    else
        data = ft_rejectartifact(cfg, data);
        removed = ~ismember(before, data.sampleinfo, 'rows');
    end
end

function plotChannelVariance(result, folder, multiplier)
    hFig = figure('Visible', 'off', 'NumberTitle', 'on');
    cleanup = onCleanup(@() close(hFig));
    name = ['chan var sorted - DS: ' result.name];
    if ~isempty(result.rejectionReason)
        name = [name ' - REMOVED'];
    end
    title(strrep(name, '_', '\_'));
    hold on;
    set(gca, 'FontSize', 14);
    plot(sort(result.varUncorrected, 'descend'));
    limit = sprintf('iqr = %.1f', multiplier);
    if isempty(result.varCorrected)
        yline(result.channelThreshold, '--g');
        legend('original', limit);
    else
        plot(sort(result.varCorrected, 'descend'));
        yline(result.channelThreshold, '--g');
        legend('original', 'EOG-corrected', limit);
    end
    print(hFig, fullfile(folder, [result.name '_chvar.jpg']), '-djpeg', '-r100');
end

function saveArtifactFreeData(folder, name, data, compress)
    output = fullfile(folder, [name '_ARJ.mat']);
    tempFile = [tempname(folder) '.mat'];
    cleanup = onCleanup(@() removeTemporaryFile(tempFile));
    data_artf = orderfields(data);
    if compress
        save(tempFile, 'data_artf');
    else
        save(tempFile, 'data_artf', '-nocompression', '-v7.3');
    end
    movefile(tempFile, output, 'f');
end

function removeTemporaryFile(filename)
    if isfile(filename)
        delete(filename);
    end
end

function report = writeArtifactReports(folder, results, ar, useEogCorrection)
    channelLines = cell(size(results));
    report.varnc_ch = cell(1, numel(results));
    report.varnc_ch_sorted = cell(1, numel(results));
    if useEogCorrection
        report.varcr_ch = cell(1, numel(results));
        report.varcr_ch_sorted = cell(1, numel(results));
    end
    fid = fopen(fullfile(folder, '_AR_Trial_Report.txt'), 'wt');
    if fid < 0
        error('ASCT:ArtifactReportWriteFailed', 'Cannot open the artifact trial report in %s.', folder);
    end
    cleanup = onCleanup(@() fclose(fid));
    for ds = 1:numel(results)
        row = results{ds};
        report.trial(ds) = row.trial;
        report.varnc_ch{ds} = row.varUncorrected;
        report.varnc_ch_sorted{ds} = sort(row.varUncorrected, 'descend');
        if useEogCorrection
            report.varcr_ch{ds} = row.varCorrected;
            report.varcr_ch_sorted{ds} = sort(row.varCorrected, 'descend');
        end
        channelLines{ds} = sprintf('DS: %d-%s outlier chs: %s (iqr dev: %s)', ...
            ds, row.name, strjoin(row.badChannelLabels, ', '), num2str(row.badChannelIqr(:).', '%.1f '));
        fprintf(fid, '\n----------------------------------------------------------\nDS: %d\n%s\n', ds, row.name);
        if ~isempty(row.rejectionReason)
            fprintf(fid, '\nDataset REMOVED due to %s\n', row.rejectionReason);
        end
        fprintf(fid, '\nREMOVED CHANNEL(S) (iqr = %.1f)\n', ar.chIQR);
        if isempty(row.badChannelLabels)
            fprintf(fid, '    None\n');
        else
            for channel = 1:numel(row.badChannelLabels)
                fprintf(fid, '%s (%.1f)\n', row.badChannelLabels{channel}, row.badChannelIqr(channel));
            end
        end
        trial = row.trial;
        fprintf(fid, '\nREMOVED TRIALS (%d/%d; %.1f%%)\n', trial.ntr_rmv, trial.ntr_pre, trial.rmv_per);
        fprintf(fid, '  %d trial(s) removed due to VARIANCE (iqr=%g)\n', trial.ntr_var, ar.varIQR);
        for i = 1:trial.ntr_var
            fprintf(fid, '    %d (%.1f)\n', trial.rmv_tr_var(i), row.varianceIqr(i));
        end
        fprintf(fid, '  %d trial(s) removed due to RANGE (thr=%g)\n', trial.ntr_ran, ar.rangeThr);
        fprintf(fid, '    %d\n', trial.rmv_tr_ran);
        fprintf(fid, '  %d trial(s) removed due to MUSCLE (zthr=%g,freq=(%g,%g))\n', ...
            trial.ntr_msc, ar.muscThr, ar.muscHP, ar.muscLP);
        for i = 1:trial.ntr_msc
            peakZ = trial.muscle_peak_z(i);
            if isnan(peakZ)
                fprintf(fid, '    %d (z unavailable)\n', trial.rmv_tr_msc(i));
            elseif peakZ <= ar.muscThr
                fprintf(fid, '    %d (z=%.2f, overlaps a muscle artifact)\n', trial.rmv_tr_msc(i), peakZ);
            else
                fprintf(fid, '    %d (z=%.2f)\n', trial.rmv_tr_msc(i), peakZ);
            end
        end
    end
    report.report = strjoin(channelLines, newline);
    writelines(report.report, fullfile(folder, '_REPORT_ch.txt'));
end
