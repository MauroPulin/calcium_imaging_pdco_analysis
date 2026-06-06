%% ============================================================
%  WAVESURFER TIMING VERIFICATION UTILITY
%  Reads Janelia WaveSurfer .h5 files to extract stimulus
%  trigger timestamps and verify frame alignment.
%
%  Call from main script:
%    ws_data = load_wavesurfer_trials(params.wavesurfer_dir, params);
%% ============================================================

function ws_data = load_wavesurfer_trials(ws_dir, params)
% LOAD_WAVESURFER_TRIALS  Read WaveSurfer h5 files and extract stim timing.
%
%  WaveSurfer h5 structure (typical):
%    /header           – acquisition settings
%    /sweep_XXXXX/     – one sweep per trial
%       analogScans    – [n_samples × n_channels] int16
%       digitalScans   – digital lines (optional)
%       sampleRate     – samples per second
%
%  Returns ws_data struct with fields per trial:
%    .stim_onset_s   – stimulus onset time in seconds
%    .stim_type      – inferred type from channel (if available)
%    .Fs_ws          – WaveSurfer sampling rate

    h5_files = dir(fullfile(ws_dir,'*.h5'));
    if isempty(h5_files)
        warning('No .h5 files found in %s', ws_dir);
        ws_data = [];
        return;
    end
    h5_files = natsortfiles(h5_files);  % requires natsort (File Exchange)

    fprintf('  Found %d WaveSurfer h5 files.\n', numel(h5_files));

    ws_data = struct();
    for f = 1:numel(h5_files)
        fpath = fullfile(ws_dir, h5_files(f).name);
        try
            info = h5info(fpath);
            % Find sweep groups
            sweep_names = {};
            for g = 1:numel(info.Groups)
                if contains(info.Groups(g).Name, 'sweep')
                    sweep_names{end+1} = info.Groups(g).Name; %#ok
                end
            end

            for sw = 1:numel(sweep_names)
                trial_idx = (f-1)*numel(sweep_names) + sw;
                try
                    scans    = h5read(fpath, [sweep_names{sw} '/analogScans']);
                    Fs_ws    = h5read(fpath, [sweep_names{sw} '/sampleRate']);
                catch
                    % Try alternative path structure
                    scans    = h5read(fpath, '/analogScans');
                    Fs_ws    = double(h5read(fpath, '/header/AcquisitionSampleRate'));
                end

                scans = double(scans);
                % Assume channel 1 = optical trigger, channel 2 = whisker trigger
                % (adjust channel indices to your setup)
                n_channels = size(scans, 2);

                ws_data(trial_idx).filename  = h5_files(f).name;
                ws_data(trial_idx).Fs_ws     = Fs_ws;
                ws_data(trial_idx).n_samples = size(scans, 1);

                % Detect threshold crossings (stimulus onset)
                threshold = 1.0;  % Volts — adjust to your TTL level
                for ch = 1:min(n_channels, 2)
                    sig = scans(:, ch);
                    onset_samples = find(diff(sig > threshold) == 1) + 1;
                    if ~isempty(onset_samples)
                        ws_data(trial_idx).stim_onset_s(ch)     = onset_samples(1) / Fs_ws;
                        ws_data(trial_idx).stim_onset_frame(ch) = ...
                            round(onset_samples(1) / Fs_ws * params.Fs) + 1;
                    else
                        ws_data(trial_idx).stim_onset_s(ch)     = NaN;
                        ws_data(trial_idx).stim_onset_frame(ch) = NaN;
                    end
                end

                % Infer stim type from which channel fired
                ch1_fired = ~isnan(ws_data(trial_idx).stim_onset_s(1));
                ch2_fired = n_channels >= 2 && ~isnan(ws_data(trial_idx).stim_onset_s(2));
                if ch1_fired && ~ch2_fired
                    ws_data(trial_idx).stim_type = 1;  % optical
                elseif ~ch1_fired && ch2_fired
                    ws_data(trial_idx).stim_type = 2;  % whisker
                elseif ch1_fired && ch2_fired
                    ws_data(trial_idx).stim_type = 3;  % both (unexpected)
                else
                    ws_data(trial_idx).stim_type = 0;  % neither detected
                end
            end
        catch ME
            fprintf('    Warning: could not read %s — %s\n', h5_files(f).name, ME.message);
        end
    end

    % Summary
    n_loaded = numel(ws_data);
    fprintf('  Loaded %d WaveSurfer sweeps.\n', n_loaded);
    stim_frames = arrayfun(@(x) x.stim_onset_frame(1), ws_data, 'UniformOutput', false);
    stim_frames = cell2mat(stim_frames);
    stim_frames = stim_frames(~isnan(stim_frames));
    if ~isempty(stim_frames)
        fprintf('  Detected stim frame (mean ± std): %.1f ± %.1f\n',...
            mean(stim_frames), std(stim_frames));
        if abs(mean(stim_frames) - params.stim_frame) > 3
            warning('WaveSurfer stim onset (frame %.1f) differs from params.stim_frame (%d)!',...
                mean(stim_frames), params.stim_frame);
        end
    end
end
