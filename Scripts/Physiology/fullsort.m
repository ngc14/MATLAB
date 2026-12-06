function result = fullsort(nsxFile, cfg)
%AUTOSPIKESORTBLACKROCK  Automatic, probe-wide spike sorting of ONE Blackrock
%   recording (.ns5, with its paired .nev if present) from an acute (non-chronic)
%   32-channel linear multielectrode, using SpikeInterface through MATLAB's
%   Python interface.
%
%   Design choices for this use case
%   - The whole probe is sorted jointly (multi-channel templates / neighbourhoods).
%     Nothing is sorted channel-by-channel; each unit gets an "extremum channel"
%     only as a label for downstream QC.
%   - Every recording is treated as independent: bad channels, noise levels,
%     reference and sorting are all estimated per recording. No cross-recording
%     unit tracking or chronic-drift assumptions are made.
%   - Global median reference (robust if some top contacts sit outside tissue).
%   - Nothing is discarded automatically. Units get a good/mua/noise label plus
%     quality metrics so you can QC them manually (e.g. in Offline Sorter).
%   - The sorted units are written to a .nev (via the modified saveNEV.m) that
%     Offline Sorter 4.6.2 can open. The paired .nev is used as the header template.
%
%   One-time setup (before the first py.* call in this MATLAB session):
%     pyenv('Version','C:\path\to\python.exe');   % env with the packages below
%     % pip install "spikeinterface[full]" probeinterface neo mountainsort5
%     % If you hit DLL/MKL conflicts, use pyenv(...,'ExecutionMode','OutOfProcess').
%     % NPMK (openNEV/openNSx) and the modified saveNEV.m must be on the MATLAB path.
%
%   Usage:
%     cfg = struct('contactPitchUm', 50, 'sorter', 'mountainsort5');
%     res = autoSpikeSortBlackrock('D:\data\rec001.ns5', cfg);
%
%     % Many acute recordings: sort each one independently
%     files = dir(fullfile(dataDir,'**','*.ns5'));
%     res = cell(numel(files),1);
%     for k = 1:numel(files)
%         res{k} = autoSpikeSortBlackrock(fullfile(files(k).folder, files(k).name), cfg);
%     end
%
%   Key cfg fields (all optional; see applyDefaults for the full list)
%     nChannels            32
%     channelIdx           1-based positions of the probe channels inside the NS5
%                          stream ([] -> 1:nChannels)
%     deviceChannelIndices 0-based; entry i = which selected channel feeds contact i,
%                          counting from contact 1 (y = 0). Use to undo headstage /
%                          adaptor remapping ([] -> 0:nChannels-1)
%     contactPitchUm       contact spacing along the shank (CHECK for your probe)
%     sorter               'mountainsort5' (CPU, default) | 'kilosort4' | 'spykingcircus2' ...
%     sorterParams         struct of overrides, e.g. struct('detect_threshold',6)
%     motionPreset         '' (off) or e.g. 'rigid_fast' if you see drift in a recording
%     saveNEV              true -> write sorted units to a .nev for Offline Sorter
%     nevTemplate          .nev whose header is reused ('' -> <nsxFile>.nev)
%     nevOutFile           output .nev ('' -> <outDir>/<base>.nev)
%     nevPreSamples        waveform samples before the spike time (default 15 = 0.5 ms)
%     nevTimestampAt       'peak' (spike time) | 'start' (first waveform sample)
%     reuseSorting         true -> skip the Docker sort if <outDir>/spykingcircus_output exists
%
%   Output: result struct (also saved to <outDir>/sorting_result.mat) with
%     units         table: unit_id, extremum channel, depth along probe (um),
%                   n_spikes, quality metrics, auto label, nev_unit
%     spikeSamples  {nUnits x 1} 0-based sample indices on the sorted timeline
%     spikeTimesSec spikeSamples / fs (seconds from start of the NS5 data)
%     segmentStartSamples / segmentLengthsSamples  (if the NS5 had paused segments,
%                   they were concatenated for sorting; use these to split again)
%     nevFile       path of the written .nev ('' if not written)

arguments
    nsxFile (1,:) char
    cfg (1,1) struct = struct()
end

cfg = applyDefaults(cfg);
chMap = loadChannelMap(fileparts(nsxFile));
[~,cfg.deviceChannelIndices] = sort(chMap{2});
cfg.deviceChannelIndices = cfg.deviceChannelIndices-1;
if ~isfile(nsxFile), error('autoSpikeSort:noFile', 'File not found: %s', nsxFile); end
[folder, base] = fileparts(nsxFile);
outDir = cfg.outDir;
if isempty(outDir), outDir = fullfile(folder, [base '_si_sort']); end
if ~isfolder(outDir), mkdir(outDir); end

si = loadSpikeInterface();
siVersion = pyStr(py.getattr(si, '__version__'));
si.set_global_job_kwargs(pyargs('n_jobs', int64(cfg.nJobs), ...
    'chunk_duration', '1s', 'progress_bar', false,'pool_engine', 'loop'));
say('SpikeInterface %s | sorter: %s', siVersion, cfg.sorter);

%% 1. Read the recording and attach the probe ------------------------------------
rec_Raw = readBlackrock(si, nsxFile, cfg.streamId);
fs = rec_Raw.get_sampling_frequency();
if abs(fs - 30000) > 1
    warning('autoSpikeSort:fs', 'Sampling rate is %.1f Hz (expected 30000 for NS5).', fs);
end

allIds = cellfun(@pyStr, cell(py.list(rec_Raw.get_channel_ids().tolist())), 'UniformOutput', false);
sel = cfg.channelIdx;
if isempty(sel), sel = 1:cfg.nChannels; end
if numel(sel) ~= cfg.nChannels || max(sel) > numel(allIds)
    error('autoSpikeSort:channels', ...
        'Need %d channels; stream has %d. Set cfg.channelIdx.', cfg.nChannels, numel(allIds));
end
rec_Raw = rec_Raw.select_channels(py.list(allIds(sel)));
pif = py.importlib.import_module('probeinterface');
probe = pif.generate_linear_probe(pyargs('num_elec', int64(cfg.nChannels), ...
    'ypitch', cfg.contactPitchUm, 'contact_shapes', 'circle', ...
    'contact_shape_params', py.dict(pyargs('radius', cfg.contactRadiusUm))));
idx = cfg.deviceChannelIndices;
if isempty(idx), idx = 0:cfg.nChannels-1; end
probe.set_device_channel_indices(py.numpy.array(int64(idx(:)')));
rec_Raw = rec_Raw.set_probe(probe);

% Paused NS5 recordings come in as several segments: concatenate for sorting.
nSeg = double(rec_Raw.get_num_segments());
segLens = zeros(1, nSeg);
for s = 1:nSeg
    segLens(s) = double(rec_Raw.get_num_samples(pyargs('segment_index', int64(s-1))));
end
segStarts = [0, cumsum(segLens(1:end-1))];
if nSeg > 1
    say('%d segments found; concatenating for sorting.', nSeg);
    rec_Raw = si.concatenate_recordings(si.split_recording(rec_Raw));
end

% Channel ids and uV scaling of the raw traces (needed for the NEV waveforms)
rawIds = cellfun(@pyStr, cell(py.list(rec_Raw.get_channel_ids().tolist())), 'UniformOutput', false);
rawGainsUV = pyVec(rec_Raw.get_channel_gains());
rawOffsetsUV = pyVec(rec_Raw.get_channel_offsets());

%% 2. Preprocess (per recording, no chronic assumptions) -------------------------
rec_filt = si.scale_to_uV(rec_Raw);
rec_filt = si.bandpass_filter(rec_filt, pyargs('freq_min', cfg.freqMin, 'freq_max', cfg.freqMax));
rec = rec_filt;%si.whiten(rec_filt, pyargs('mode', 'local', 'radius_um',2*cfg.contactPitchUm,'dtype', 'float32'));
[rec, badIds] = handleBadChannels(si, rec, cfg);
rec = applyReference(si, rec, cfg);
if ~isempty(cfg.motionPreset)
    say('Motion correction: %s', cfg.motionPreset);
    rec = si.correct_motion(rec, pyargs('preset', cfg.motionPreset));
end

binDir = fullfile(outDir, 'preprocessed');
if isfolder(binDir), rmdir(binDir, 's'); end
say('Caching preprocessed recording...');
%rec = rec.save(pyargs('folder', binDir, 'format', 'binary'));
usedIds = cellfun(@pyStr, cell(py.list(rec.get_channel_ids().tolist())), 'UniformOutput', false);
%% 3. Sort the whole probe jointly -----------------------------------------------
sortDir = fullfile(outDir, 'sorter');
cfg.sorterParams = si.get_default_sorter_params('spykingcircus');
sp = cfg.sorterParams.dictionary;
sp{"filter"} = false;
sp{"detect_sign"} = py.int(0);
sp{"detect_threshold"} = 5.5;
%sp{"whiten"} = false;
%sp{"max_threads_per_worker"} = py.int(8);
cfg.sorterParams = py.dict(sp);
kw = buildSorterKwargs(si, cfg.sorter, cfg.sorterParams);
%dkwargs = struct('installation_mode', 'dev','spikeinterface_folder_source','C:\ProgramData\anaconda3\envs\si\Lib\site-packages\spikeinterface');
args = [{'folder', sortDir, 'remove_existing_folder', true, 'verbose', true}, kw];
say('Running %s...', cfg.sorter);
fprintf('Step 1: Extracting and writing raw data payload natively via MATLAB...\n');

% Extract the raw matrix using the original file reader before any filters were applied
% (Replace 'si' with the variable name of your raw loaded dataset if different)
py_raw_traces = rec_Raw.get_traces(); 
mat_traces = int16(py.numpy.array(py_raw_traces));   % samples x channels, kept for the NEV waveforms

sortOut = fullfile(outDir, 'spykingcircus_output');
reuse = cfg.reuseSorting && isfolder(sortOut);
if reuse
    say('Reusing existing sorter output in %s (cfg.reuseSorting = true).', sortOut);
    status = 0;
else
% Save the raw binary file out to disk safely
binary_file_path = fullfile(outDir, 'raw_recording.dat');
fid = fopen(binary_file_path, 'wb');
fwrite(fid, mat_traces', 'int16'); 
fclose(fid);

fprintf('Step 2: Generating a standalone Python pipeline script...\n');

% 2. Write a Python script that applies filters AND runs the sorter inside the container environment
script_path = fullfile(outDir, 'run_pipeline.py');
fid = fopen(script_path, 'w');
fprintf(fid, 'import spikeinterface.core as si\n');
fprintf(fid, 'import spikeinterface.preprocessing as spr\n');
fprintf(fid, 'import spikeinterface.sorters as ss\n');
fprintf(fid, 'import probeinterface as pif\n');
fprintf(fid, 'if __name__ == "__main__":\n');
% Load raw binary file
fprintf(fid, '    rec = si.read_binary(r"/data/raw_recording.dat", sampling_frequency=%f, dtype="int16", num_channels=%d)\n',...
    fs,cfg.nChannels);
% Safely apply filtering/common reference inside the Linux container space
fprintf(fid, '    rec_filtered = spr.bandpass_filter(rec, freq_min=%f, freq_max=%f)\n',...
    cfg.freqMin, cfg.freqMax);
fprintf(fid, '    rec_cmr = spr.common_reference(rec_filtered, reference="global", operator="median")\n');
fprintf(fid, '    probe = pif.generate_linear_probe(num_elec=%d,ypitch=%d,contact_shapes="circle",contact_shape_params={"radius":%d})\n',...
    cfg.nChannels,cfg.contactPitchUm,cfg.contactRadiusUm);
devIdx = double(cfg.deviceChannelIndices(:)');
if numel(devIdx) ~= cfg.nChannels || numel(unique(devIdx)) ~= cfg.nChannels
    error('autoSpikeSort:devIdx', ['deviceChannelIndices must be %d unique values ' ...
        '(got %d values, %d unique). Check the channel map.'], ...
        cfg.nChannels, numel(devIdx), numel(unique(devIdx)));
end
% Write the whole vector as ONE list (fprintf with a vector argument would
% repeat the line once per element, leaving only the last index)
fprintf(fid, '    probe.set_device_channel_indices([%s])\n', strjoin(compose('%d', devIdx), ', '));
fprintf(fid, '    rec_cmr = rec_cmr.set_probe(probe)\n');
fprintf(fid, '    print("Running complete processing pipeline inside the container environment...")\n');
fprintf(fid, '    sorting = ss.run_sorter("spykingcircus", rec_cmr, folder="/data/spykingcircus_output", verbose=True, remove_existing_folder=True)\n');
fclose(fid);

fprintf('Step 3: Launching Docker container outside of MATLAB...\n');

% 3. Build a Docker command to run everything safely inside a SpikeInterface Linux environment
% This mounts your local output directory to the /data directory inside the container
docker_cmd = sprintf('docker run --rm -v "%s:/data" spikeinterface/spyking-circus-base:1.0.7 /bin/bash -c "pip install spikeinterface && python /data/run_pipeline.py"', outDir);
% Execute via native Windows terminal (Zero MATLAB-Python thread crash exposure)
[status, cmdout] = system(docker_cmd, '-echo');
end

if status ~= 0
    error('Pipeline failed inside Docker container with error:\n%s', cmdout);
end

%% 4. Per-unit analysis in Docker: waveforms, locations, quality metrics ---------
% Runs in the container like the sort: create_sorting_analyzer crashed MATLAB's
% Python process. The results come back as plain CSV / binary files, so nothing
% below needs Python. The analyzer recording matches rec_filt (uV, bandpassed,
% no common reference) and keeps the original channel ids.
fprintf('Step 4: Running the analyzer inside Docker...\n');
exportDir = fullfile(outDir, 'export');
if isfolder(exportDir), rmdir(exportDir, 's'); end
writeAnalyzerScript(fullfile(outDir, 'run_analyzer.py'), cfg, fs, rawIds, rawGainsUV, rawOffsetsUV);
docker_cmd = sprintf(['docker run --rm -v "%s:/data" spikeinterface/spyking-circus-base:1.0.7 ' ...
    '/bin/bash -c "pip install spikeinterface pandas scipy && python /data/run_analyzer.py"'], outDir);
[status, cmdout] = system(docker_cmd, '-echo');
unitsCsv = fullfile(exportDir, 'units.csv');
if status ~= 0 || ~isfile(unitsCsv)
    error('autoSpikeSort:analyzer', 'Analyzer failed inside Docker container:\n%s', cmdout);
end

% Unit table (unit_id, extremum channel, contact, depth, quality metrics)
opts = detectImportOptions(unitsCsv);
if ismember('extremum_channel_id', opts.VariableNames)
    opts = setvartype(opts, 'extremum_channel_id', 'char');
end
T = readtable(unitsCsv, opts);
nUnits = height(T);
say('%d units found.', nUnits);

result = struct('file', nsxFile, 'fs', fs, 'siVersion', siVersion, 'sorter', cfg.sorter, ...
    'sorterKwargs', {kw}, 'channelIdsUsed', {usedIds}, 'badChannelIds', {badIds}, ...
    'segmentStartSamples', segStarts, 'segmentLengthsSamples', segLens, ...
    'units', table(), 'spikeSamples', {{}}, 'spikeTimesSec', {{}}, 'cfg', cfg, 'nevFile', '');
if nUnits == 0
    warning('autoSpikeSort:none', 'Sorter returned no units.');
    save(fullfile(outDir, 'sorting_result.mat'), 'result', '-v7.3');
    return
end
ids = T.unit_id;

% Spike trains (0-based sample indices on the concatenated timeline) -------------
smp = readInt64(fullfile(exportDir, 'spike_samples.int64'));
uix = readInt64(fullfile(exportDir, 'spike_units.int64'));
spikeSamples = accumarray(uix + 1, smp, [nUnits 1], @(x) {sort(x)'});
spikeSamples(cellfun(@isempty, spikeSamples)) = {zeros(1, 0)};
nSpk = cellfun(@numel, spikeSamples);

% Extremum channel (label only; sorting itself was probe-wide) ---------------------
if ismember('extremum_channel_id', T.Properties.VariableNames)
    extLabel = T.extremum_channel_id;
    extLabel(cellfun(@(x) isempty(x) || isequal(x, 'nan'), extLabel)) = {''};
else
    warning('autoSpikeSort:ext', 'Extremum channels unavailable (see Docker output).');
    extLabel = repmat({''}, nUnits, 1);
end
T.extremum_channel = str2double(extLabel);
T.extremum_channel_id = string(extLabel);
T.n_spikes = nSpk;
for v = {'depth_um', 'contactID', 'position'}
    if ~ismember(v{1}, T.Properties.VariableNames), T.(v{1}) = nan(nUnits, 1); end
end
T = movevars(T, {'extremum_channel', 'extremum_channel_id', 'depth_um', 'n_spikes', ...
    'contactID', 'position'}, 'After', 'unit_id');

% Automatic labels (nothing is removed; thresholds are in cfg) --------------------
snr = getVar(T, 'snr');
isi = getVar(T, 'isi_violations_ratio');
amp = getVar(T, 'amplitude_cutoff');
isGood = snr >= cfg.snrMin & (isnan(isi) | isi <= cfg.isiViolMax) & ...
         (isnan(amp) | amp <= cfg.ampCutoffMax) & T.n_spikes >= cfg.minSpikes;
isNoise = snr < cfg.noiseSnr;
lab = repmat("mua", height(T), 1);
lab(isNoise) = "noise";
lab(isGood) = "good";
T.auto_label = lab;

%% 5. Write the sorted units to an OFS-compatible .nev ---------------------------
% Look labels/channels up by unit_id (T rows are in unit order from units.csv).
[~, rowOf] = ismember(ids, T.unit_id);
T.nev_unit = zeros(height(T), 1);
if cfg.saveNEV
    if all(cellfun(@isempty, extLabel))
        warning('autoSpikeSort:nev', 'No extremum channels, so no .nev was written.');
    else
        try
            [result.nevFile, nevUnit] = exportSortedNEV(nsxFile, cfg, outDir, spikeSamples, ...
                extLabel, lab(rowOf), mat_traces, rawIds, rawGainsUV, rawOffsetsUV, fs, segStarts);
            T.nev_unit(rowOf) = nevUnit;
        catch ME
            warning('autoSpikeSort:nev', 'NEV export failed: %s', ME.message);
        end
    end
end
clear mat_traces

%% 6. Save -------------------------------------------------------------------------
result.units = T;
result.spikeSamples = spikeSamples;
result.spikeTimesSec = cellfun(@(x) x / fs, spikeSamples, 'UniformOutput', false);
save(fullfile(outDir, 'sorting_result.mat'), 'result', '-v7.3');
writetable(T, fullfile(outDir, 'unit_summary.csv'));
if ~cfg.keepPreprocessed && isfolder(binDir), rmdir(binDir, 's'); end
say('Done: %d good / %d mua / %d noise. Output: %s', sum(lab=="good"), sum(lab=="mua"), ...
    sum(lab=="noise"), outDir);
end

%% ------------------------------- local functions ---------------------------------

function cfg = applyDefaults(cfg)
d = struct( ...
    'nChannels', 32, ...
    'channelIdx', [], ...
    'deviceChannelIndices', [], ...
    'contactPitchUm', 100, ...          % CHECK against your probe's datasheet
    'contactRadiusUm', 15, ...
    'streamId', '5', ...               % '5' = NS5 (30 kHz)
    'freqMin', 300, 'freqMax', 6000, ...
    'badChannelMethod', 'std', 'badChannelThreshold', 5, ...
    'badChannelAction', 'none', ...  % 'remove' | 'interpolate' | 'none'
    'reference', 'global', ...         % 'global' | 'local'
    'motionPreset', '', ...
    'sorter', 'spykingcircus', ...
    'sorterParams', struct(), ...
    'sparsityRadiusUm', 150, ...
    'maxSpikesPerUnit', 150, ...
    'snrMin', 4, 'isiViolMax', 0.5, 'ampCutoffMax', 0.2, 'minSpikes', 50, 'noiseSnr', 2.5, ...
    'nJobs', 1, ...                    % >1 is safest with pyenv ExecutionMode OutOfProcess
    'outDir', '', ...
    'keepPreprocessed', true, ...
    'saveNEV', true, ...               % write sorted units to a .nev for Offline Sorter
    'nevTemplate', '', ...             % '' -> <nsxFile base>.nev next to the .ns5
    'nevOutFile', '', ...              % '' -> <outDir>/<nsxFile base>.nev
    'nevPreSamples', 15, ...           % waveform samples before the spike time
    'nevTimestampAt', 'peak', ...      % 'peak' | 'start' (first waveform sample)
    'reuseSorting', false);            % true -> skip Docker if spykingcircus_output exists
f = fieldnames(d);
for i = 1:numel(f)
    if ~isfield(cfg, f{i}), cfg.(f{i}) = d.(f{i}); end
end
end

function [nevFile, nevUnit] = exportSortedNEV(nsxFile, cfg, outDir, spikeSamples, extIds, ...
    labels, traces, traceIds, gainsUV, offsetsUV, fs, segStarts)
% Build an NEV struct from the sorting and save it with the modified saveNEV.
% The header (basic, array and electrode info, digital/comment data) comes from
% a template .nev of the same recording; only the spike packets are replaced.
%   Electrode = ElectrodeID of the unit's extremum channel
%   Unit      = 1,2,... per electrode in unit_id order; 'noise' units -> 0 (unsorted)
%   Waveform  = bandpassed (cfg.freqMin-freqMax) data on that channel, in NEV digital units
[folder, base] = fileparts(nsxFile);
tmpl = cfg.nevTemplate;
if isempty(tmpl), tmpl = fullfile(folder, [base '.nev']); end
if ~isfile(tmpl)
    error('No template .nev found (%s). Set cfg.nevTemplate.', tmpl);
end
nevFile = cfg.nevOutFile;
if isempty(nevFile), nevFile = fullfile(outDir, [base '.nev']); end
if strcmpi(nevFile, tmpl)
    error('cfg.nevOutFile would overwrite the template .nev.');
end

say('Writing sorted units to %s', nevFile);
NEV = openNEV(tmpl, 'nosave', 'nomat');
nWf = (double(NEV.MetaTags.PacketBytes) - 8) / 2;      % samples per waveform in this file
nPre = cfg.nevPreSamples;
nevIDs = [NEV.ElectrodesInfo.ElectrodeID];

% Sorted (concatenated) sample index -> NEV clock, per NS5 segment
hdr = openNSx(nsxFile, 'noread');
segTs = double(hdr.MetaTags.Timestamp(:)');
if numel(segTs) ~= numel(segStarts)
    warning('autoSpikeSort:nevSeg', ['NS5 header has %d segment timestamps but %d segments ' ...
        'were sorted; using the first timestamp for all.'], numel(segTs), numel(segStarts));
    segTs = repmat(segTs(1), 1, numel(segStarts));
end
nsxTicksPerSample = double(hdr.MetaTags.TimeRes) / fs;
nevPerNsx = double(NEV.MetaTags.TimeRes) / double(hdr.MetaTags.TimeRes);

% Same bandpass as SpikeInterface's bandpass_filter (Butterworth, order 5, zero-phase)
[z, p, k] = butter(5, [cfg.freqMin cfg.freqMax] / (fs/2), 'bandpass');
[sos, g] = zp2sos(z, p, k);

nUnits = numel(spikeSamples);
nevUnit = zeros(nUnits, 1);
TS = cell(nUnits, 1); EL = TS; UN = TS; WF = TS;
offs = (0:nWf-1)' - nPre;
chans = unique(extIds(~cellfun(@isempty, extIds)));
for c = 1:numel(chans)
    col = find(strcmp(traceIds, chans{c}), 1);
    eid = str2double(chans{c});
    e = find(nevIDs == eid, 1);
    if isempty(col) || isempty(e)
        warning('autoSpikeSort:nevChan', 'Channel %s not found in the traces or template NEV; skipped.', chans{c});
        continue
    end
    df = double(NEV.ElectrodesInfo(e).DigitalFactor);   % nV per bit
    if ~(df > 0 && df < 1e4)
        df = gainsUV(col) * 1000;
        warning('autoSpikeSort:nevScale', 'Electrode %d: unusable DigitalFactor, using NS5 scale.', eid);
    end
    x = double(traces(:, col)) * gainsUV(col) + offsetsUV(col);
    x = filtfilt(sos, g, x) * 1000 / df;                % uV -> NEV digital units
    N = numel(x);

    us = find(strcmp(extIds, chans{c}));
    nSorted = 0;
    for u = us(:)'
        if labels(u) == "noise"
            code = 0;
        else
            nSorted = nSorted + 1;
            code = min(nSorted, 254);
        end
        nevUnit(u) = code;
        s0 = round(spikeSamples{u}(:)');                % 0-based, concatenated timeline
        wIdx = min(max(s0 + 1 + offs, 1), N);           % clamp at the edges
        WF{u} = int16(x(wIdx));
        [~, ~, seg] = histcounts(s0, [segStarts inf]);
        tick = segTs(seg) + (s0 - segStarts(seg)) * nsxTicksPerSample;
        if strcmpi(cfg.nevTimestampAt, 'start'), tick = tick - nPre * nsxTicksPerSample; end
        TS{u} = round(max(tick, 0) * nevPerNsx);
        EL{u} = repmat(eid, 1, numel(s0));
        UN{u} = repmat(code, 1, numel(s0));
    end
    NEV.ElectrodesInfo(e).Units = min(nSorted, 255);
end

TS = [TS{:}]; EL = [EL{:}]; UN = [UN{:}]; WF = [WF{:}];
[~, si] = sort(TS);
NEV.Data.Spikes.TimeStamp = uint32(TS(si));
NEV.Data.Spikes.Electrode = uint16(EL(si));
NEV.Data.Spikes.Unit = uint8(UN(si));
NEV.Data.Spikes.Waveform = WF(:, si);
fields = fieldnames(NEV.Data);
NEV.MetaTags.PacketCount = sum(structfun(@(a) numel(a.TimeStamp), ...
    rmfield(NEV.Data, fields(structfun(@isempty, NEV.Data)))));

if isfile(nevFile), delete(nevFile); end               % our own output; avoids saveNEV's prompt
saveNEV(NEV, nevFile, 'noreport');
say('NEV written: %d spikes on %d electrodes.', numel(TS), numel(chans));
end

function writeAnalyzerScript(path, cfg, fs, chanIds, gainsUV, offsetsUV)
% Python run inside the container after the sort: builds the analyzer and
% exports units.csv, spike_samples.int64 and spike_units.int64 to /data/export.
lst = @(v, fmt) strjoin(compose(fmt, v(:)'), ', ');
idsStr = strjoin(strcat('"', chanIds(:)', '"'), ', ');
devIdx = double(cfg.deviceChannelIndices(:)');
if isempty(devIdx), devIdx = 0:cfg.nChannels-1; end
L = {
'import os, shutil'
'import numpy as np'
'import pandas as pd'
'import spikeinterface.core as si'
'import spikeinterface.preprocessing as spr'
'import spikeinterface.sorters as ss'
'import probeinterface as pif'
'if __name__ == "__main__":'
sprintf('    si.set_global_job_kwargs(n_jobs=%d, chunk_duration="1s", progress_bar=False)', cfg.nJobs)
sprintf('    ids = [%s]', idsStr)
sprintf(['    rec = si.read_binary("/data/raw_recording.dat", sampling_frequency=%.10g, dtype="int16", ' ...
    'num_channels=%d, channel_ids=ids, gain_to_uV=np.array([%s]), offset_to_uV=np.array([%s]))'], ...
    fs, numel(chanIds), lst(gainsUV, '%.10g'), lst(offsetsUV, '%.10g'))
sprintf('    rec = spr.bandpass_filter(rec, freq_min=%g, freq_max=%g, dtype="float32")', cfg.freqMin, cfg.freqMax)
sprintf(['    probe = pif.generate_linear_probe(num_elec=%d, ypitch=%g, contact_shapes="circle", ' ...
    'contact_shape_params={"radius": %g})'], cfg.nChannels, cfg.contactPitchUm, cfg.contactRadiusUm)
sprintf('    probe.set_device_channel_indices([%s])', lst(devIdx, '%d'))
'    rec = rec.set_probe(probe)'
'    sorting = ss.read_sorter_folder("/data/spykingcircus_output", register_recording=False)'
'    if os.path.isdir("/data/analyzer"):'
'        shutil.rmtree("/data/analyzer")'
'    os.makedirs("/data/export", exist_ok=True)'
sprintf(['    an = si.create_sorting_analyzer(sorting, rec, format="binary_folder", folder="/data/analyzer", ' ...
    'sparse=True, method="radius", radius_um=%g)'], cfg.sparsityRadiusUm)
'    def comp(name, **kw):'
'        try:'
'            an.compute(name, **kw)'
'        except Exception as e:'
'            print(f"Extension {name} failed: {e}")'
sprintf('    comp("random_spikes", method="uniform", max_spikes_per_unit=%d)', cfg.maxSpikesPerUnit)
'    comp("noise_levels")'
'    comp("waveforms", ms_before=0.5, ms_after=1.2)'
'    comp("templates")'
'    comp("spike_amplitudes")'
'    comp("unit_locations", method="center_of_mass")'
'    comp("quality_metrics", metric_names=["num_spikes", "firing_rate", "presence_ratio", "snr", "isi_violation", "amplitude_cutoff"])'
'    uids = list(sorting.unit_ids)'
'    df = pd.DataFrame({"unit_id": uids})'
'    try:'
'        ex = si.get_template_extremum_channel(an, peak_sign="neg", outputs="id")'
'        exids = [str(ex[u]) for u in uids]'
'        cidx = rec.ids_to_indices(exids)'
'        df["extremum_channel_id"] = exids'
'        df["contactID"] = cidx + 1'
'        df["position"] = rec.get_channel_locations()[cidx, 1]'
'    except Exception as e:'
'        print(f"Extremum channel failed: {e}")'
'    try:'
'        df["depth_um"] = an.get_extension("unit_locations").get_data()[:, 1]'
'    except Exception as e:'
'        print(f"Unit locations unavailable: {e}")'
'    try:'
'        qm = an.get_extension("quality_metrics").get_data()'
'        df = df.merge(qm, left_on="unit_id", right_index=True, how="left")'
'    except Exception as e:'
'        print(f"Quality metrics unavailable: {e}")'
'    df.to_csv("/data/export/units.csv", index=False)'
'    st = [np.asarray(sorting.get_unit_spike_train(unit_id=u), dtype=np.int64) for u in uids]'
'    empty = [np.zeros(0, np.int64)]'
'    np.concatenate(st + empty).tofile("/data/export/spike_samples.int64")'
'    np.concatenate([np.full(len(x), i, np.int64) for i, x in enumerate(st)] + empty).tofile("/data/export/spike_units.int64")'
'    print("Analyzer export done.")'
};
fid = fopen(path, 'w');
fprintf(fid, '%s\n', L{:});
fclose(fid);
end

function v = readInt64(path)
fid = fopen(path, 'r', 'ieee-le');
if fid < 0, error('autoSpikeSort:export', 'Missing analyzer export file %s', path); end
v = double(fread(fid, inf, '*int64'));
fclose(fid);
end

function v = pyVec(x)
v = double(py.array.array('d', py.numpy.asarray(x).astype('float64').flatten().tolist()));
v = v(:);
end

function si = loadSpikeInterface()
pe = pyenv;
if strlength(string(pe.Version)) == 0
    error('autoSpikeSort:noPython', ...
        'No Python configured. Run pyenv(''Version'', ''<path to python>'') first.');
end
try
    si = py.importlib.import_module('spikeinterface.full');
catch ME
    error('autoSpikeSort:noSI', ['Could not import spikeinterface.full from %s.\n' ...
        'pip install "spikeinterface[full]" probeinterface neo mountainsort5\n%s'], ...
        pe.Executable, ME.message);
end
end

function rec = readBlackrock(si, f, streamId)
attempts = {{'stream_id', streamId}, {'stream_name', ['nsx' streamId]}};
err = [];
for k = 1:numel(attempts)
    a = attempts{k};
    try
        rec = si.read_blackrock(pyargs('file_path', f, a{1}, a{2}));
        return
    catch ME
        err = ME;
    end
end
rethrow(err);
end

function [rec, badIds] = handleBadChannels(si, rec, cfg)
badIds = {};
if strcmp(cfg.badChannelAction, 'none'), return; end
out = cell(si.detect_bad_channels(rec, pyargs('method', cfg.badChannelMethod, ...
    'std_mad_threshold', cfg.badChannelThreshold)));
badIds = cellfun(@pyStr, cell(py.list(out{1}.tolist())), 'UniformOutput', false);
if isempty(badIds), return; end
say('Bad channels: %s', strjoin(badIds, ', '));
if numel(badIds) > cfg.nChannels / 4
    warning('autoSpikeSort:manyBad', ...
        '%d of %d channels flagged bad - check this recording / the channel mapping.', ...
        numel(badIds), cfg.nChannels);
end
if strcmp(cfg.badChannelAction, 'interpolate')
    try
        rec = si.interpolate_bad_channels(rec, py.list(badIds));
        return
    catch ME
        warning('autoSpikeSort:interp', 'Interpolation failed (%s); removing instead.', ME.message);
    end
end
rec = rec.remove_channels(py.list(badIds));
end

function rec = applyReference(si, rec, cfg)
switch cfg.reference
    case 'global'
        rec = si.common_reference(rec, pyargs('reference', 'global', 'operator', 'median'));
    case 'local'
        r = [1.5 5] * cfg.contactPitchUm;   % annulus must exceed one pitch
        rec = si.common_reference(rec, pyargs('reference', 'local', 'operator', 'median', ...
            'local_radius', py.tuple({r(1), r(2)})));
    otherwise
        error('autoSpikeSort:ref', 'Unknown reference mode "%s".', cfg.reference);
end
end

function kw = buildSorterKwargs(si, name, user)
defaults = si.get_default_sorter_params(name);
p = struct();
switch lower(name)
    case 'kilosort4'
        p.do_CAR = false;               % already referenced
        p.nblocks = int64(0);           % no drift registration by default
    case 'spykingcircus2'
        p.apply_preprocessing = false;  % already preprocessed
end
user = user.struct;
f = fieldnames(user);
for i = 1:numel(f), p.(f{i}) = user.(f{i}); end
f = fieldnames(p);
kw = {};
for i = 1:numel(f)
    if logical(py.operator.contains(defaults, f{i}))
        kw = [kw, {f{i}, p.(f{i})}]; %#ok<AGROW>
    else
        warning('autoSpikeSort:param', ...
            '"%s" has no parameter "%s" in this SpikeInterface version; skipped.', name, f{i});
    end
end
end

function tryCompute(an, name, varargin)
try
    if isempty(varargin)
        an.compute(name);
    else
        an.compute(name, pyargs(varargin{:}));
    end
catch ME
    warning('autoSpikeSort:ext', 'Extension "%s" failed: %s', name, ME.message);
end
end

function v = getVar(T, name)
if ismember(name, T.Properties.VariableNames), v = T.(name); else, v = nan(height(T), 1); end
end

function s = pyStr(x)
s = char(py.str(x));
end

function say(fmt, varargin)
fprintf('[%s] %s\n', datestr(now, 'HH:MM:SS'), sprintf(fmt, varargin{:}));
end