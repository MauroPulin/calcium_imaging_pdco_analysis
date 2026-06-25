%% ============================================================
%  CALCIUM IMAGING ANALYSIS — PdCO / Whisker / Optical Stim
%  In vivo 2-photon cortical dendritic imaging (Suite2p output)
%  Sampling rate: 30 Hz | Stimulation onset: frame 61
%% ============================================================
%
%  EXPERIMENT STRUCTURE
%  --------------------
%  Three blocks of 20 trials each:
%    Block 1: "Baseline"  — no PdCO         (trials  1–20)
%    Block 2: "PdCO on"   — inhibition active (trials 21–40)
%    Block 3: "PdCO off"  — recovery         (trials 41–60)
%
%  Within each block, trials alternate:
%    Odd  acquisitions → Optical stimulation
%                        (paired pulse: frames 61 & 62, ~50 ms apart)
%    Even acquisitions → Whisker stimulation (single pulse at frame 61)
%  (override params.stim_sequence if your interleaving differs)
%
%  SUITE2P INPUT
%  -------------
%    Fall.mat  in params.suite2p_dir  containing:
%      F        [nROI × nFrames]   raw fluorescence
%      Fneu     [nROI × nFrames]   neuropil signal
%      iscell   [nROI × 2]         cell classifier (col1 = 0/1)
%      stat     {nROI × 1}         struct per ROI: ypix, xpix, med, etc.
%      ops      struct              acquisition options (Fs, Ly, Lx, …)
%      spks     [nROI × nFrames]   deconvolved spikes (optional)
%
%  WAVESURFER h5 FILES (optional — for timing verification)
%  --------------------------------------------------------
%    load_wavesurfer_trials.m  (companion file)
%
%% ============================================================

clear; clc; close all;

%% ──────────────────────────────────────────────────────────
%  0.  USER PARAMETERS  ← edit this section only
%% ──────────────────────────────────────────────────────────
params = struct();

% --- Paths ---
params.suite2p_dir    = '\\sv-nas1.rcp.epfl.ch\Petersen-Lab\analysis\Mauro_Pulin\Data_all\Rig6\2026\20260324_GCaMP_PdCO\MP099\FOV2\tiffs_to_analyse\suite2p\plane0';
params.wavesurfer_dir = '\\sv-nas1.rcp.epfl.ch\Petersen-Lab\analysis\Mauro_Pulin\Data_all\Rig6\2026\20260324_GCaMP_PdCO\MP099\FOV2\wavesurfer';
params.output_dir     = '\\sv-nas1.rcp.epfl.ch\Petersen-Lab\analysis\Mauro_Pulin\Data_all\Rig6\2026\20260324_GCaMP_PdCO\MP099\FOV2\results';

% --- Acquisition structure ---
params.Fs                 = 30;    % imaging frame rate (Hz); overridden by ops.fs if present
params.n_trials_per_block = 20;    % trials per condition
params.n_blocks           = 3;     % baseline / PdCO on / PdCO off
params.block_names        = {'Baseline','PdCO on','PdCO off'};

% --- Stimulation ---
params.stim_frame         = 61;    % first stim frame (1-indexed, matches Fiji/ScanImage frame number)
params.opt_pulse2_offset_s = 0.050; % 2nd optical pulse: exactly 50 ms after first pulse
% Trial type sequence within each block: 1 = optical, 2 = whisker
% Default: odd trials = optical, even = whisker
params.stim_sequence = repmat([1 2], 1, params.n_trials_per_block/2);

% --- Neuropil correction ---
params.neuropil_coeff = 0.0;       % no neuropil subtraction — measuring dendritic/neuropil signal directly

% --- ΔF/F baseline ---
params.baseline_frames = 1:59;     % pre-stim frames for F0 (full pre-stim period up to stim onset)

% --- Response detection ---
params.response_window       = [63 73];  % frames defining the response epoch (post-stim)
params.baseline_window       = params.baseline_frames;
params.snr_threshold         = 3.0;    % peak ΔF/F must exceed N × SD of that trial's baseline
params.min_peak_dff          = 0.10;   % minimum peak ΔF/F (10 %) — guards against low-amplitude noise
params.min_responsive_trials = 5;      % must pass SNR criterion in at least N/10 baseline trials

% --- ROI filtering ---
params.use_iscell_filter = true;   % only analyse ROIs Suite2p classified as cells

% --- Spatial map ---
params.spatial_dot_scale = 80;     % scatter dot area for spatial maps (pt²)

% --- Plotting / saving ---
params.plot_traces   = true;
params.plot_heatmaps = true;
params.plot_spatial  = true;
params.save_figures  = true;

%% ──────────────────────────────────────────────────────────
%  1.  LOAD SUITE2P  (mixed: .npy for arrays, Fall.mat for ops/stat)
%
%  Loading strategy per variable:
%    iscell.npy  — ALWAYS from .npy: the Suite2p GUI writes manual
%                  curation changes here; Fall.mat iscell is stale.
%    F.npy       — .npy (large array, same in both sources)
%    Fneu.npy    — .npy (large array, same in both sources)
%    ops         — Fall.mat: ops.npy is a Python dict object array
%                  that readNPY cannot parse.
%    stat        — Fall.mat: same reason (nested Python objects).
%% ──────────────────────────────────────────────────────────
fprintf('\n=== Loading Suite2p data ===\n');

% ── Auto-install npy-matlab if readNPY is not on the path ──────────────
if ~exist('readNPY','file')
    fprintf('  readNPY not found — downloading npy-matlab to MATLAB userpath...\n');
    npy_dir = fullfile(userpath, 'npy-matlab');
    if ~exist(npy_dir,'dir')
        zip_url  = 'https://github.com/kwikteam/npy-matlab/archive/refs/heads/master.zip';
        zip_path = fullfile(tempdir, 'npy-matlab.zip');
        try
            websave(zip_path, zip_url);
            unzip(zip_path, userpath);
            src = fullfile(userpath,'npy-matlab-master');
            if exist(src,'dir') && ~exist(npy_dir,'dir')
                movefile(src, npy_dir);
            elseif exist(src,'dir')
                npy_dir = src;
            end
            delete(zip_path);
            fprintf('  Downloaded to: %s\n', npy_dir);
        catch ME
            error(['Auto-download of npy-matlab failed: %s\n' ...
                   'Please install manually:\n' ...
                   '  1. Download https://github.com/kwikteam/npy-matlab\n' ...
                   '  2. addpath(genpath(folder)) then savepath'], ME.message);
        end
    end
    addpath(genpath(npy_dir));
    savepath;
    fprintf('  npy-matlab added to path.\n');
    if ~exist('readNPY','file')
        error('readNPY still not found after install. Check: %s', npy_dir);
    end
end

% ── Load F, Fneu, iscell from .npy (iscell.npy = ground truth) ─────────
for fi = 1:3
    chk = {fullfile(params.suite2p_dir,'F.npy'), ...
           fullfile(params.suite2p_dir,'Fneu.npy'), ...
           fullfile(params.suite2p_dir,'iscell.npy')};
    if ~isfile(chk{fi})
        error('Missing file: %s', chk{fi});
    end
end

fprintf('  Loading F.npy      ...'); F_raw  = double(readNPY(fullfile(params.suite2p_dir,'F.npy')));     fprintf(' [%d x %d]\n', size(F_raw,1), size(F_raw,2));
fprintf('  Loading Fneu.npy   ...'); Fneu   = double(readNPY(fullfile(params.suite2p_dir,'Fneu.npy')));  fprintf(' [%d x %d]\n', size(Fneu,1),  size(Fneu,2));
fprintf('  Loading iscell.npy ...'); iscell =        readNPY(fullfile(params.suite2p_dir,'iscell.npy')); fprintf(' [%d x %d] (post-curation ground truth)\n', size(iscell,1), size(iscell,2));

% ── Load ops and stat from Fall.mat (ops.npy/stat.npy are Python objects
%    that readNPY cannot parse; Fall.mat versions are fine for these) ────
fall_path = fullfile(params.suite2p_dir, 'Fall.mat');
if ~isfile(fall_path)
    error('Fall.mat not found at:\n  %s', fall_path);
end
fprintf('  Loading ops, stat from Fall.mat ...');
tmp  = load(fall_path, 'ops', 'stat');   % load only these two variables
ops  = tmp.ops;
stat = tmp.stat;
fprintf(' done\n');

% Normalise stat to cell array regardless of how Suite2p saved it
if isstruct(stat)
    stat = num2cell(stat);
end

[n_roi_total, n_frames_total] = size(F_raw);

% Override Fs from ops if available
if isfield(ops,'fs') && ops.fs > 0
    params.Fs = ops.fs;
    fprintf('  Frame rate from ops.fs: %.4f Hz\n', params.Fs);
else
    fprintf('  Frame rate from params: %.4f Hz\n', params.Fs);
end

% Image dimensions from ops (for spatial maps)
if isfield(ops,'Ly') && isfield(ops,'Lx')
    img_Ly = ops.Ly;
    img_Lx = ops.Lx;
else
    img_Ly = max(cellfun(@(s) max(s.ypix), stat)) + 1;
    img_Lx = max(cellfun(@(s) max(s.xpix), stat)) + 1;
end

fprintf('  Total ROIs: %d  |  Frames: %d  |  Image: %d × %d px\n', ...
    n_roi_total, n_frames_total, img_Ly, img_Lx);

% ── Neuropil correction ──────────────────────────────────
F_corrected = F_raw - params.neuropil_coeff .* Fneu;

% ── iscell filter ────────────────────────────────────────
if params.use_iscell_filter
    cell_idx = find(iscell(:,1) == 1);
    fprintf('  Kept %d / %d ROIs (iscell filter ON)\n', numel(cell_idx), n_roi_total);
else
    cell_idx = (1:n_roi_total)';
    fprintf('  Kept all %d ROIs (iscell filter OFF)\n', n_roi_total);
end

F      = F_corrected(cell_idx, :);
n_roi  = numel(cell_idx);
stat_f = stat(cell_idx);   % filtered stat — same indexing as F

% ── Extract ROI centroids from stat ──────────────────────
roi_yx = zeros(n_roi, 2);   % [y, x] centroid in pixels
for r = 1:n_roi
    if isfield(stat_f{r}, 'med')
        roi_yx(r,:) = stat_f{r}.med;          % Suite2p stores [y, x]
    elseif isfield(stat_f{r}, 'ypix') && isfield(stat_f{r}, 'xpix')
        roi_yx(r,1) = mean(stat_f{r}.ypix);
        roi_yx(r,2) = mean(stat_f{r}.xpix);
    end
end

% ── Extract ROI radius (for spatial map dot sizing) ──────
roi_radius = zeros(n_roi, 1);
for r = 1:n_roi
    if isfield(stat_f{r}, 'radius')
        roi_radius(r) = stat_f{r}.radius;
    elseif isfield(stat_f{r}, 'ypix')
        roi_radius(r) = sqrt(numel(stat_f{r}.ypix) / pi);
    else
        roi_radius(r) = 3;
    end
end

%% ──────────────────────────────────────────────────────────
%  2.  PARSE TRIALS FROM CONCATENATED TRACE
%      Suite2p concatenates all tiffs in acquisition order.
%      We split the trace assuming equal-length trials.
%% ──────────────────────────────────────────────────────────
fprintf('\n=== Parsing trials ===\n');

n_trials = params.n_trials_per_block * params.n_blocks;   % 60

% If ops stores per-file frame counts, use them for exact boundaries
if isfield(ops,'frames_per_folder') && numel(ops.frames_per_folder) == n_trials
    trial_boundaries = [0, cumsum(ops.frames_per_folder(:)')];
    n_frames_per_trial_vec = ops.frames_per_folder(:)';
    fprintf('  Using per-file frame counts from ops.frames_per_folder\n');
    variable_length = true;
elseif isfield(ops,'nframes_per_folder') && numel(ops.nframes_per_folder) == n_trials
    trial_boundaries = [0, cumsum(ops.nframes_per_folder(:)')];
    n_frames_per_trial_vec = ops.nframes_per_folder(:)';
    fprintf('  Using per-file frame counts from ops.nframes_per_folder\n');
    variable_length = true;
else
    % Fall back to equal-length splitting
    n_frames_per_trial = floor(n_frames_total / n_trials);
    n_frames_per_trial_vec = repmat(n_frames_per_trial, 1, n_trials);
    trial_boundaries = (0:n_trials) * n_frames_per_trial;
    variable_length = false;
    fprintf('  Equal-length split: %d frames/trial (%.2f s)\n', ...
        n_frames_per_trial, n_frames_per_trial/params.Fs);
end

n_frames_per_trial = n_frames_per_trial_vec(1);   % used for pre-alloc; adjust below if variable
if ~variable_length && n_frames_per_trial < params.stim_frame + 30
    warning('Trial duration may be too short for analysis window. Check params.');
end

% Split F into cell array (handles variable-length trials gracefully)
F_trials_cell = cell(1, n_trials);
for t = 1:n_trials
    fs = trial_boundaries(t) + 1;
    fe = trial_boundaries(t+1);
    fe = min(fe, n_frames_total);
    F_trials_cell{t} = F(:, fs:fe);   % [n_roi × n_frames_t]
end

% For array operations, pad/crop all trials to the minimum length
min_trial_len = min(cellfun(@(x) size(x,2), F_trials_cell));
n_frames_per_trial = min_trial_len;
fprintf('  Working trial length: %d frames (%.2f s)\n', ...
    n_frames_per_trial, n_frames_per_trial/params.Fs);

F_trials = zeros(n_roi, n_frames_per_trial, n_trials);
for t = 1:n_trials
    F_trials(:,:,t) = F_trials_cell{t}(:, 1:n_frames_per_trial);
end
clear F_trials_cell;

% ── Trial metadata ───────────────────────────────────────
trial_meta(n_trials) = struct('trial_num',[],'block',[],'block_name','',...
    'trial_in_block',[],'stim_type',[],'stim_name','');
for t = 1:n_trials
    block_idx      = ceil(t / params.n_trials_per_block);
    trial_in_block = mod(t-1, params.n_trials_per_block) + 1;
    stim_idx       = mod(trial_in_block-1, numel(params.stim_sequence)) + 1;
    stim_type      = params.stim_sequence(stim_idx);

    trial_meta(t).trial_num      = t;
    trial_meta(t).block          = block_idx;
    trial_meta(t).block_name     = params.block_names{block_idx};
    trial_meta(t).trial_in_block = trial_in_block;
    trial_meta(t).stim_type      = stim_type;
    trial_meta(t).stim_name      = stim_type_label(stim_type);
end

fprintf('  Trial parsing complete.\n');
print_trial_summary(trial_meta, params);

%% ──────────────────────────────────────────────────────────
%  3.  COMPUTE ΔF/F
%      F0 = median fluorescence across pre-stim baseline frames
%% ──────────────────────────────────────────────────────────
fprintf('\n=== Computing ΔF/F ===\n');

% Clip baseline_frames to actual trial length
bl_frames = params.baseline_frames;
bl_frames = bl_frames(bl_frames <= n_frames_per_trial);
params.baseline_frames = bl_frames;
params.baseline_window = bl_frames;

dFF = compute_dFF(F_trials, bl_frames, n_roi, n_frames_per_trial, n_trials);
fprintf('  ΔF/F computed for %d ROIs × %d trials.\n', n_roi, n_trials);

%% ──────────────────────────────────────────────────────────
%  4.  IDENTIFY RESPONSIVE ROIs
%      Uses only BASELINE-block trials for classification.
%      Criteria (all must be met):
%        (1) Peak ΔF/F in response window > snr_threshold × SD of baseline,
%            in at least min_responsive_trials out of 10 baseline trials
%        (2) Mean peak ΔF/F across those trials > min_peak_dff
%% ──────────────────────────────────────────────────────────
fprintf('\n=== Identifying responsive ROIs ===\n');

[opt_trials_baseline, wh_trials_baseline] = get_trial_indices(trial_meta, 1);
[opt_trials_pdco_on,  wh_trials_pdco_on ] = get_trial_indices(trial_meta, 2);
[opt_trials_pdco_off, wh_trials_pdco_off] = get_trial_indices(trial_meta, 3);

resp_window = params.response_window(1):min(params.response_window(2), n_frames_per_trial);
base_window = bl_frames;

[is_resp_optical, resp_stat_optical] = detect_responsive_rois(...
    dFF, opt_trials_baseline, resp_window, base_window, params);
[is_resp_whisker, resp_stat_whisker] = detect_responsive_rois(...
    dFF, wh_trials_baseline,  resp_window, base_window, params);

is_resp_both    = is_resp_optical & is_resp_whisker;
is_resp_opt_only = is_resp_optical & ~is_resp_whisker;
is_resp_wh_only  = is_resp_whisker & ~is_resp_optical;
is_resp_any      = is_resp_optical | is_resp_whisker;

fprintf('  Optical-responsive ROIs : %d / %d\n', sum(is_resp_optical), n_roi);
fprintf('  Whisker-responsive ROIs : %d / %d\n', sum(is_resp_whisker), n_roi);
fprintf('  Both-responsive ROIs    : %d / %d\n', sum(is_resp_both),    n_roi);
fprintf('  Any-responsive ROIs     : %d / %d\n', sum(is_resp_any),     n_roi);

%% ──────────────────────────────────────────────────────────
%  5.  MEAN RESPONSES PER STIM TYPE × BLOCK
%% ──────────────────────────────────────────────────────────
fprintf('\n=== Computing mean ± SEM responses ===\n');

stim_labels = {'optical','whisker'};
stim_trial_sets = {
    {opt_trials_baseline, opt_trials_pdco_on, opt_trials_pdco_off};
    {wh_trials_baseline,  wh_trials_pdco_on,  wh_trials_pdco_off }
};
mean_resp = struct();
sem_resp  = struct();

for s = 1:2
    sl = stim_labels{s};
    for b = 1:3
        tidx = stim_trial_sets{s}{b};
        if isempty(tidx)
            mean_resp.(sl){b} = NaN(n_roi, n_frames_per_trial);
            sem_resp.(sl){b}  = NaN(n_roi, n_frames_per_trial);
        else
            D = dFF(:, :, tidx);
            mean_resp.(sl){b} = mean(D, 3, 'omitnan');
            sem_resp.(sl){b}  = std(D, 0, 3, 'omitnan') / sqrt(size(D,3));
        end
    end
end

%% ──────────────────────────────────────────────────────────
%  6.  QUANTIFY PdCO MODULATION
%      Peak and area ΔF/F compared across blocks.
%      Statistics: Friedman + pairwise Wilcoxon signed-rank.
%% ──────────────────────────────────────────────────────────
fprintf('\n=== Quantifying mean peak amplitude ===\n');

modulation = struct();
for s = 1:2
    sl = stim_labels{s};
    for b = 1:3
        tidx = stim_trial_sets{s}{b};
        if isempty(tidx)
            modulation.(sl).peak_mean(:,b) = NaN;
            modulation.(sl).area_mean(:,b) = NaN;
        else
            % Mean of per-trial peaks across all trials (more robust than
            % peak of the mean trace — not sensitive to response timing jitter)
            for r = 1:n_roi
                peaks_per_trial = squeeze(max(dFF(r, resp_window, tidx), [], 2));
                modulation.(sl).peak_mean(r,b) = mean(peaks_per_trial, 'omitnan');
                modulation.(sl).area_mean(r,b) = mean(mean(dFF(r, resp_window, tidx), 2), 'omitnan');
            end
        end
    end
    bl_peak = modulation.(sl).peak_mean(:,1);
    bl_peak(bl_peak <= 0) = NaN;
    modulation.(sl).peak_norm = modulation.(sl).peak_mean ./ bl_peak;
end

% ── Response probability and potency across all 3 blocks ─────────────────
% Apply same per-trial SNR criterion to all blocks:
%   pr      = fraction of trials passing SNR criterion   [n_roi × 3]
%   potency = mean peak ΔF/F on successful trials only   [n_roi × 3]
%   potency_traces = mean trace of successful trials     {stim}{block}
fprintf('  Computing response probability and potency across blocks...\n');

pair_labels = {'Baseline vs PdCO-on','PdCO-on vs PdCO-off','Baseline vs PdCO-off'};
pairs       = {[1 2],[2 3],[1 3]};

potency_traces = struct();
for s = 1:2
    sl = stim_labels{s};
    all_trial_sets = stim_trial_sets{s};
    modulation.(sl).pr      = zeros(n_roi, 3);
    modulation.(sl).potency = zeros(n_roi, 3);
    potency_traces.(sl) = cell(1,3);

    for b = 1:3
        tidx = all_trial_sets{b};
        if isempty(tidx)
            modulation.(sl).pr(:,b)      = NaN;
            modulation.(sl).potency(:,b) = NaN;
            potency_traces.(sl){b}       = NaN(n_roi, n_frames_per_trial);
            continue;
        end
        n_t = numel(tidx);
        pr_b = zeros(n_roi, 1);
        potency_b = zeros(n_roi, 1);
        pot_traces_b = zeros(n_roi, n_frames_per_trial);

        for r = 1:n_roi
            resp_peaks = squeeze(max(dFF(r, resp_window, tidx), [], 2));
            base_stds  = squeeze(std(dFF(r, base_window, tidx), 0, 2));
            snr_trial  = resp_peaks ./ (base_stds + 1e-6);
            passing    = snr_trial >= params.snr_threshold;
            pr_b(r) = sum(passing) / n_t;
            if sum(passing) > 0
                potency_b(r) = mean(resp_peaks(passing), 'omitnan');
                pot_traces_b(r,:) = mean(dFF(r, :, tidx(passing)), 3, 'omitnan');
            else
                potency_b(r) = NaN;
                pot_traces_b(r,:) = NaN;
            end
        end
        modulation.(sl).pr(:,b)      = pr_b;
        modulation.(sl).potency(:,b) = potency_b;
        potency_traces.(sl){b}       = pot_traces_b;
    end
end

% ── Statistical tests ────────────────────────────────────
fprintf('\n  Mean peak amplitude statistics (responsive ROIs):\n');

for s = 1:2
    sl = stim_labels{s};
    if s==1; resp_mask = is_resp_optical; else; resp_mask = is_resp_whisker; end
    n_resp = sum(resp_mask);
    fprintf('\n  [%s stim] n=%d responsive ROIs:\n', sl, n_resp);
    if n_resp < 3
        fprintf('    Too few ROIs for group statistics.\n');
        continue;
    end
    data_blk = modulation.(sl).peak_mean(resp_mask, :);   % [n_resp × 3]
    try
        p_fr = friedman(data_blk, 1, 'off');
        fprintf('    Friedman across blocks: p = %.4f\n', p_fr);
        modulation.(sl).friedman_p = p_fr;
    catch ME
        fprintf('    Friedman failed: %s\n', ME.message);
    end
    for pp = 1:3
        a = data_blk(:, pairs{pp}(1));
        b_data = data_blk(:, pairs{pp}(2));
        try
            p_wx = signrank(a, b_data);
        catch
            p_wx = NaN;
        end
        fprintf('    %s: p = %.4f\n', pair_labels{pp}, p_wx);
        modulation.(sl).pairwise_p(pp) = p_wx;
    end
end

%% ──────────────────────────────────────────────────────────
%  7.  CLASSIFY ROIs
%% ──────────────────────────────────────────────────────────
fprintf('\n=== Classifying ROIs ===\n');

roi_class = zeros(n_roi, 1);
roi_class(is_resp_opt_only) = 1;
roi_class(is_resp_wh_only)  = 2;
roi_class(is_resp_both)     = 3;
class_labels = {'Non-responsive','Optical only','Whisker only','Both'};
class_colors = [0.75 0.75 0.75; 0.20 0.50 0.90; 0.90 0.40 0.10; 0.60 0.20 0.70];

for c = 0:3
    fprintf('  %s: %d ROIs\n', class_labels{c+1}, sum(roi_class==c));
end

% PdCO suppression categories (per stim type, for responsive ROIs only)
threshold_decrease = 0.30;   % ≥30 % decrease = suppressed
threshold_recovery = 0.70;   % ≥70 % of baseline = recovered

pdco_mod_category = zeros(n_roi, 2);   % col1=optical, col2=whisker
pdco_cat_labels = {'Suppressed + Recovered','Suppressed + Not recovered','Not suppressed'};

for s = 1:2
    sl = stim_labels{s};
    if s==1; resp_mask=is_resp_optical; else; resp_mask=is_resp_whisker; end
    norm = modulation.(sl).peak_norm;
    suppressed = norm(:,2) < (1 - threshold_decrease);
    recovered  = norm(:,3) >= threshold_recovery;
    cat = zeros(n_roi,1);
    cat(resp_mask & suppressed &  recovered) = 1;
    cat(resp_mask & suppressed & ~recovered) = 2;
    cat(resp_mask & ~suppressed)             = 3;
    pdco_mod_category(:,s) = cat;
    fprintf('\n  [%s stim] PdCO modulation of %d responsive ROIs:\n', sl, sum(resp_mask));
    for c = 1:3
        fprintf('    %s: %d\n', pdco_cat_labels{c}, sum(cat(resp_mask)==c));
    end
end

%% ──────────────────────────────────────────────────────────
%  8.  SPATIAL ROI MAPS  (actual ROI outlines from stat ypix/xpix)
%% ──────────────────────────────────────────────────────────
if ~exist(params.output_dir,'dir'); mkdir(params.output_dir); end

if params.plot_spatial
    fprintf('\n=== Generating spatial maps ===\n');

    % ── Pre-compute ROI boundary outlines from stat ypix/xpix ────────────
    % For each ROI, reconstruct binary mask → find boundary → store as
    % {x_boundary, y_boundary} for plotting with plot() or fill().
    fprintf('  Computing ROI boundaries...');
    roi_boundaries = cell(n_roi, 1);   % {r} = [n_pts x 2] [y x] boundary coords
    for r = 1:n_roi
        if ~isfield(stat_f{r},'ypix') || ~isfield(stat_f{r},'xpix')
            roi_boundaries{r} = [];
            continue;
        end
        ypix = stat_f{r}.ypix(:) + 1;   % Suite2p is 0-indexed → 1-indexed
        xpix = stat_f{r}.xpix(:) + 1;
        % Clamp to image bounds
        ypix = max(1, min(img_Ly, ypix));
        xpix = max(1, min(img_Lx, xpix));
        % Build binary mask for this ROI
        mask_img = false(img_Ly, img_Lx);
        idx = sub2ind([img_Ly img_Lx], ypix, xpix);
        mask_img(idx) = true;
        % Dilate slightly so boundary is visible on 1-pixel-wide ROIs
        mask_img = imdilate(mask_img, strel('disk', 1));
        % Trace boundary
        B = bwboundaries(mask_img, 'noholes');
        if ~isempty(B)
            roi_boundaries{r} = B{1};   % [n_pts x 2]: col1=y, col2=x
        else
            roi_boundaries{r} = [];
        end
    end
    fprintf(' done.\n');

    % Background image — load meanImg from ops (Fall.mat) if available
    if isfield(ops,'meanImg') && ~isempty(ops.meanImg)
        ops_meanImg = ops.meanImg;
    else
        ops_meanImg = [];
    end
    if ~isempty(ops_meanImg)
        img_bg = ops_meanImg;
        img_bg = (img_bg - min(img_bg(:))) / (max(img_bg(:)) - min(img_bg(:)) + eps);
    else
        img_bg = [];
    end

    % ── Fig S1a: ROI classification map ──────────────────────────────────
    fig_s1a = figure('Name','Spatial map — ROI classification','Color','w',...
                     'Position',[50 50 700 700]);
    ax = axes('Parent',fig_s1a);
    hold(ax,'on');
    if ~isempty(img_bg)
        imagesc(ax, img_bg, [0 1]); colormap(ax, gray);
    else
        set(ax,'Color','k'); xlim(ax,[0 img_Lx]); ylim(ax,[0 img_Ly]);
    end
    axis(ax,'image','ij');

    % Draw outlines: non-responsive (thin, transparent) then responsive classes
    draw_roi_outlines(ax, find(roi_class==0), [0.6 0.6 0.6], 0.05, 0.5, ...
        sprintf('Non-responsive (n=%d)',sum(roi_class==0)), roi_boundaries);
    for c = 1:3
        idx = find(roi_class==c);
        if isempty(idx); continue; end
        draw_roi_outlines(ax, idx, class_colors(c+1,:), 0.30, 1.0, ...
            sprintf('%s (n=%d)',class_labels{c+1},numel(idx)), roi_boundaries);
    end
    lgd = legend(ax,'Location','southoutside','NumColumns',2);
    lgd.TextColor = 'k'; lgd.EdgeColor = [0.8 0.8 0.8]; lgd.Color = 'w';
    title(ax,'ROI classification'); xlabel(ax,'x (px)'); ylabel(ax,'y (px)');
    set(ax,'XColor','k','YColor','k','FontSize',10);
    if params.save_figures
        savefig(fig_s1a, fullfile(params.output_dir,'figS1a_spatial_classification.fig'));
        exportgraphics(fig_s1a, fullfile(params.output_dir,'figS1a_spatial_classification.pdf'),...
            'ContentType','image','Resolution',300);
        exportgraphics(fig_s1a, fullfile(params.output_dir,'figS1a_spatial_classification.png'),...
            'Resolution',300);
    end

    % ── Fig S1b: PdCO modulation maps (one per stim type) ────────────────
    pdco_cmap = [0.20 0.70 0.30;   % Suppressed + Recovered      → green
                 0.85 0.15 0.15;   % Suppressed + Not recovered  → red
                 0.85 0.70 0.10;   % Not suppressed              → yellow
                 0.55 0.55 0.55];  % Non-responsive              → grey

    for s = 1:2
        sl = stim_labels{s};
        if s==1; resp_mask=is_resp_optical; else; resp_mask=is_resp_whisker; end

        fig_s1b = figure('Name',sprintf('Spatial map — PdCO effect [%s]',sl),...
                         'Color','w','Position',[100+s*20 100 700 700]);
        ax2 = axes('Parent',fig_s1b);
        hold(ax2,'on');
        if ~isempty(img_bg)
            imagesc(ax2, img_bg, [0 1]); colormap(ax2, gray);
        else
            set(ax2,'Color','k'); xlim(ax2,[0 img_Lx]); ylim(ax2,[0 img_Ly]);
        end
        axis(ax2,'image','ij');

        % Non-responsive ROIs: thin grey outlines
        draw_roi_outlines(ax2, find(~resp_mask), pdco_cmap(4,:), 0.05, 0.5, ...
            sprintf('Non-responsive (n=%d)',sum(~resp_mask)), roi_boundaries);

        % Responsive ROIs coloured by PdCO modulation category
        cat_col = pdco_mod_category(:,s);
        for c = 1:3
            idx = find(resp_mask & (cat_col==c));
            if isempty(idx); continue; end
            draw_roi_outlines(ax2, idx, pdco_cmap(c,:), 0.40, 1.2, ...
                sprintf('%s (n=%d)',pdco_cat_labels{c},numel(idx)), roi_boundaries);
        end
        lgd2 = legend(ax2,'Location','southoutside','NumColumns',1);
        lgd2.TextColor = 'k'; lgd2.EdgeColor = [0.8 0.8 0.8]; lgd2.Color = 'w';
        title(ax2, sprintf('PdCO modulation — %s stimulation', sl));
        xlabel(ax2,'x (px)'); ylabel(ax2,'y (px)');
        set(ax2,'XColor','k','YColor','k','FontSize',10);
        if params.save_figures
            savefig(fig_s1b, fullfile(params.output_dir,...
                sprintf('figS1b_spatial_pdco_%s.fig',sl)));
            exportgraphics(fig_s1b, fullfile(params.output_dir,...
                sprintf('figS1b_spatial_pdco_%s.pdf',sl)),'ContentType','image','Resolution',300);
            exportgraphics(fig_s1b, fullfile(params.output_dir,...
                sprintf('figS1b_spatial_pdco_%s.png',sl)),'Resolution',300);
        end
    end

    % ── Fig S1d: Peak ΔF/F magnitude map (baseline block) ────────────────
    % ROI outlines coloured by peak ΔF/F using a hot colormap,
    % drawn as filled patches with colour mapped per ROI.
    fig_s1d = figure('Name','Spatial map — Response magnitude','Color','k',...
                     'Position',[150 150 1200 550]);
    stim_disp = {'optical','whisker'};
    for s = 1:2
        sl = stim_labels{s};
        subplot(1,2,s);
        ax3 = gca; hold(ax3,'on');
        if ~isempty(img_bg)
            imagesc(ax3, img_bg, [0 1]); colormap(ax3, gray);
        else
            set(ax3,'Color','k'); xlim(ax3,[0 img_Lx]); ylim(ax3,[0 img_Ly]);
        end
        axis(ax3,'image','ij');

        peak_vals = modulation.(sl).peak_mean(:,1);
        peak_vals(peak_vals < 0) = 0;
        pv_max = max(peak_vals(:)) + eps;

        % Draw each ROI filled with a colour from the hot colormap
        cmap_hot = hot(256);
        for r = 1:n_roi
            B = roi_boundaries{r};
            if isempty(B); continue; end
            cmap_idx = max(1, round(peak_vals(r)/pv_max * 255) + 1);
            col = cmap_hot(cmap_idx,:);
            alpha_val = 0.3 + 0.7*(peak_vals(r)/pv_max);   % brighter ROIs more opaque
            patch(ax3, B(:,2), B(:,1), col, ...
                'EdgeColor', col, 'FaceAlpha', alpha_val, ...
                'EdgeAlpha', 1.0, 'LineWidth', 0.5, 'HandleVisibility','off');
        end
        colormap(ax3, hot);
        cb = colorbar(ax3);
        clim(ax3, [0 pv_max]);
        cb.Color = 'k'; cb.Label.String = 'Peak ΔF/F (baseline)';
        cb.Label.Color = 'k'; cb.Label.FontSize = 10;
        title(ax3, sprintf('Peak ΔF/F — %s stimulation (baseline block)', stim_disp{s}), ...
              'Color','k','FontSize',11);
        xlabel(ax3,'x (px)'); ylabel(ax3,'y (px)');
        set(ax3,'XColor','k','YColor','k','FontSize',10);
    end
    set(fig_s1d,'Color','w');
    sgtitle('Spatial map: peak ΔF/F (baseline block)','Color','k','FontSize',13);
    if params.save_figures
        savefig(fig_s1d, fullfile(params.output_dir,'figS1d_spatial_magnitude.fig'));
        exportgraphics(fig_s1d, fullfile(params.output_dir,'figS1d_spatial_magnitude.pdf'),...
            'ContentType','image','Resolution',300);
        exportgraphics(fig_s1d, fullfile(params.output_dir,'figS1d_spatial_magnitude.png'),...
            'Resolution',300);
    end
end

%% ──────────────────────────────────────────────────────────
%  9.  TRACE PLOTS & HEATMAPS
%% ──────────────────────────────────────────────────────────
time_axis    = (0:n_frames_per_trial-1) / params.Fs;  % 0-indexed: frame 1 -> 0 s, frame 61 -> 60/30 = 2.000 s
block_colors = {[0.35 0.35 0.35],[0.85 0.10 0.85],[0.10 0.65 0.25]};  % grey / magenta / green
stim_colors  = {[0.20 0.50 0.90],[0.90 0.40 0.10]};

if params.plot_traces
    fprintf('\n=== Generating trace plots ===\n');

    %% Fig 1: Grand mean ΔF/F traces — all blocks overlaid
    % Frames to blank for optical stim (light artifact): frames 60 and 61
    % (0-indexed: stim_frame and stim_frame+1). Set to NaN before plotting
    % so the trace has a clean gap rather than a saturated artifact spike.
    opt_artifact_frames = [params.stim_frame, params.stim_frame+1];  % artifact appears in stim frame and next frame

    for s = 1:2
        sl = stim_labels{s};
        if s==1; resp_mask=is_resp_optical; else; resp_mask=is_resp_whisker; end
        if sum(resp_mask)==0; continue; end

        fig1 = figure('Name',sprintf('Mean traces — %s',sl),'Color','w',...
                      'Position',[100 100 900 420]);
        hold on;
        for b = 1:3
            mr  = mean_resp.(sl){b};
            sem = sem_resp.(sl){b};
            gm  = mean(mr(resp_mask,:), 1);
            gs  = mean(sem(resp_mask,:), 1);
            col = block_colors{b};
            if s == 1
                % Split fill into pre- and post-artifact segments —
                % fill() silently drops the entire patch if NaNs are present.
                pre_frames  = 1 : opt_artifact_frames(1) - 1;
                post_frames = opt_artifact_frames(end) + 1 : numel(time_axis);
                for seg = {pre_frames, post_frames}
                    f = seg{1};
                    if numel(f) < 2; continue; end
                    fill([time_axis(f), fliplr(time_axis(f))], ...
                         [gm(f)+gs(f), fliplr(gm(f)-gs(f))], col, ...
                         'FaceAlpha',0.15,'EdgeColor','none','HandleVisibility','off');
                end
                gm(opt_artifact_frames) = NaN;
            else
                fill([time_axis, fliplr(time_axis)], ...
                     [gm+gs, fliplr(gm-gs)], col, 'FaceAlpha',0.15,'EdgeColor','none', ...
                     'HandleVisibility','off');
            end
            plot(time_axis, gm, 'Color',col, 'LineWidth',2, ...
                 'DisplayName', params.block_names{b});
        end
        xline((params.stim_frame-1)/params.Fs,'--','Color',stim_colors{s},'LineWidth',1.5,...
              'Label','Stim onset','LabelVerticalAlignment','bottom');
        if s==1
            xline((params.stim_frame-1)/params.Fs + params.opt_pulse2_offset_s,'--',...
                  'Color',stim_colors{s},'LineWidth',1.5,'HandleVisibility','off');  % 2.000 + 0.050 = 2.050 s
        end
        xlabel('Time (s)'); ylabel('ΔF/F');
        title(sprintf('Grand mean ΔF/F — %s stim (n=%d ROIs)', sl, sum(resp_mask)));
        legend('Location','northeast'); box off;
        if params.save_figures
            savefig(fig1, fullfile(params.output_dir,sprintf('fig1_traces_%s.fig',sl)));
            exportgraphics(fig1, fullfile(params.output_dir,sprintf('fig1_traces_%s.pdf',sl)),...
                'ContentType','vector');
            exportgraphics(fig1, fullfile(params.output_dir,sprintf('fig1_traces_%s.png',sl)),...
                'Resolution',300);
        end
    end

    %% Fig 2: Peak ΔF/F across blocks — bar + individual ROIs
    fig2 = figure('Name','Mean peak amplitude','Color','w','Position',[150 150 700 500]);
    for s = 1:2
        sl = stim_labels{s};
        if s==1; resp_mask=is_resp_optical; else; resp_mask=is_resp_whisker; end
        if sum(resp_mask)==0; continue; end
        subplot(1,2,s); hold on;
        data_plot = modulation.(sl).peak_mean(resp_mask,:);
        bh = bar(1:3, mean(data_plot,1), 0.5, 'FaceColor','flat');
        for b=1:3; bh.CData(b,:) = block_colors{b}; end
        errorbar(1:3, mean(data_plot,1), std(data_plot,0,1)/sqrt(size(data_plot,1)),...
                 'k.','LineWidth',1.5);
        for r = 1:size(data_plot,1)
            plot(1:3, data_plot(r,:),'o-','Color',[0.6 0.6 0.6],...
                 'LineWidth',0.5,'MarkerSize',3);
        end
        set(gca,'XTick',1:3,'XTickLabel',params.block_names,'XTickLabelRotation',20);
        ylabel('Mean peak ΔF/F'); title(sprintf('%s stim (n=%d)',sl,sum(resp_mask)));
        box off;
    end
    sgtitle('Mean peak ΔF/F per block');
    if params.save_figures
        savefig(fig2, fullfile(params.output_dir,'fig2_mean_peak_amplitude.fig'));
        exportgraphics(fig2, fullfile(params.output_dir,'fig2_mean_peak_amplitude.pdf'),...
            'ContentType','vector');
        exportgraphics(fig2, fullfile(params.output_dir,'fig2_mean_peak_amplitude.png'),...
            'Resolution',300);
    end

    %% Fig 2b: Response probability across blocks
    fig2b = figure('Name','Response probability','Color','w','Position',[175 175 700 500]);
    for s = 1:2
        sl = stim_labels{s};
        if s==1; resp_mask=is_resp_optical; else; resp_mask=is_resp_whisker; end
        if sum(resp_mask)==0; continue; end
        subplot(1,2,s); hold on;
        data_pr = modulation.(sl).pr(resp_mask,:);
        bh = bar(1:3, mean(data_pr,1,'omitnan'), 0.5, 'FaceColor','flat');
        for b=1:3; bh.CData(b,:) = block_colors{b}; end
        errorbar(1:3, mean(data_pr,1,'omitnan'), ...
                 std(data_pr,0,1,'omitnan')/sqrt(size(data_pr,1)),...
                 'k.','LineWidth',1.5);
        for r = 1:size(data_pr,1)
            plot(1:3, data_pr(r,:),'o-','Color',[0.6 0.6 0.6],...
                 'LineWidth',0.5,'MarkerSize',3,'HandleVisibility','off');
        end
        ylim([0 1]);
        set(gca,'XTick',1:3,'XTickLabel',params.block_names,'XTickLabelRotation',20);
        ylabel('Response probability (Pr)'); title(sprintf('%s stim (n=%d)',sl,sum(resp_mask)));
        box off;
    end
    sgtitle('Response probability per block');
    if params.save_figures
        savefig(fig2b, fullfile(params.output_dir,'fig2b_response_probability.fig'));
        exportgraphics(fig2b, fullfile(params.output_dir,'fig2b_response_probability.pdf'),...
            'ContentType','vector');
        exportgraphics(fig2b, fullfile(params.output_dir,'fig2b_response_probability.png'),...
            'Resolution',300);
    end

    %% Fig 2c: Potency (peak ΔF/F of successful trials) across blocks
    fig2c = figure('Name','Potency — peak ΔF/F successful trials','Color','w','Position',[200 200 700 500]);
    for s = 1:2
        sl = stim_labels{s};
        if s==1; resp_mask=is_resp_optical; else; resp_mask=is_resp_whisker; end
        if sum(resp_mask)==0; continue; end
        subplot(1,2,s); hold on;
        data_pot = modulation.(sl).potency(resp_mask,:);
        bh = bar(1:3, mean(data_pot,1,'omitnan'), 0.5, 'FaceColor','flat');
        for b=1:3; bh.CData(b,:) = block_colors{b}; end
        errorbar(1:3, mean(data_pot,1,'omitnan'), ...
                 std(data_pot,0,1,'omitnan')/sqrt(sum(resp_mask)),...
                 'k.','LineWidth',1.5);
        for r = 1:size(data_pot,1)
            plot(1:3, data_pot(r,:),'o-','Color',[0.6 0.6 0.6],...
                 'LineWidth',0.5,'MarkerSize',3,'HandleVisibility','off');
        end
        set(gca,'XTick',1:3,'XTickLabel',params.block_names,'XTickLabelRotation',20);
        ylabel('Potency (peak ΔF/F)'); title(sprintf('%s stim (n=%d)',sl,sum(resp_mask)));
        box off;
    end
    sgtitle('Potency — peak ΔF/F of successful trials only');
    if params.save_figures
        savefig(fig2c, fullfile(params.output_dir,'fig2c_potency.fig'));
        exportgraphics(fig2c, fullfile(params.output_dir,'fig2c_potency.pdf'),...
            'ContentType','vector');
        exportgraphics(fig2c, fullfile(params.output_dir,'fig2c_potency.png'),...
            'Resolution',300);
    end

    %% Fig 2d: Potency traces — mean of successful trials, all blocks overlaid
    for s = 1:2
        sl = stim_labels{s};
        if s==1; resp_mask=is_resp_optical; stim_col=stim_colors{1};
        else;     resp_mask=is_resp_whisker; stim_col=stim_colors{2}; end
        if sum(resp_mask)==0; continue; end

        fig2d = figure('Name',sprintf('Potency traces — %s',sl),'Color','w',...
                       'Position',[225 225 900 420]);
        hold on;
        for b = 1:3
            pt  = potency_traces.(sl){b};
            if all(isnan(pt(:))); continue; end
            gm  = mean(pt(resp_mask,:), 1, 'omitnan');
            gs  = std(pt(resp_mask,:), 0, 1, 'omitnan') / sqrt(sum(resp_mask));
            col = block_colors{b};
            if s == 1
                pre_frames  = 1 : opt_artifact_frames(1) - 1;
                post_frames = opt_artifact_frames(end) + 1 : numel(time_axis);
                for seg = {pre_frames, post_frames}
                    f = seg{1};
                    if numel(f) < 2; continue; end
                    fill([time_axis(f), fliplr(time_axis(f))], ...
                         [gm(f)+gs(f), fliplr(gm(f)-gs(f))], col, ...
                         'FaceAlpha',0.15,'EdgeColor','none','HandleVisibility','off');
                end
                gm(opt_artifact_frames) = NaN;
            else
                fill([time_axis, fliplr(time_axis)], ...
                     [gm+gs, fliplr(gm-gs)], col, ...
                     'FaceAlpha',0.15,'EdgeColor','none','HandleVisibility','off');
            end
            plot(time_axis, gm, 'Color', col, 'LineWidth', 2, ...
                 'DisplayName', params.block_names{b});
        end
        xline((params.stim_frame-1)/params.Fs,'--','Color',stim_col,'LineWidth',1.5,...
              'Label','Stim onset','LabelVerticalAlignment','bottom','HandleVisibility','off');
        if s==1
            xline((params.stim_frame-1)/params.Fs + params.opt_pulse2_offset_s,'--',...
                  'Color',stim_col,'LineWidth',1.5,'HandleVisibility','off');
        end
        xlabel('Time (s)'); ylabel('ΔF/F');
        title(sprintf('Potency traces — %s stim (n=%d ROIs)', sl, sum(resp_mask)));
        legend('Location','northeast'); box off;
        if params.save_figures
            savefig(fig2d, fullfile(params.output_dir,...
                sprintf('fig2d_potency_traces_%s.fig',sl)));
            exportgraphics(fig2d, fullfile(params.output_dir,...
                sprintf('fig2d_potency_traces_%s.pdf',sl)),'ContentType','vector');
            exportgraphics(fig2d, fullfile(params.output_dir,...
                sprintf('fig2d_potency_traces_%s.png',sl)),'Resolution',300);
        end
    end
end

if params.plot_heatmaps
    fprintf('=== Generating heatmaps ===\n');

    %% Fig 3: ΔF/F heatmap — sorted by baseline response magnitude
    for s = 1:2
        sl = stim_labels{s};
        if s==1; resp_mask=is_resp_optical; else; resp_mask=is_resp_whisker; end
        if sum(resp_mask)==0; continue; end

        resp_roi_idx = find(resp_mask(:));                                   % column vector of absolute indices
        peak_vals    = modulation.(sl).peak_mean(resp_roi_idx, 1);
        [~, sort_idx] = sort(peak_vals, 'descend');
        sorted_rois  = resp_roi_idx(sort_idx);                              % column vector, sorted

        % Build shared colour scale across all 3 blocks (1st-99th percentile)
        % Extract each block separately to avoid any indexing ambiguity
        hm1 = mean_resp.(sl){1};  hm1 = hm1(sorted_rois, :);
        hm2 = mean_resp.(sl){2};  hm2 = hm2(sorted_rois, :);
        hm3 = mean_resp.(sl){3};  hm3 = hm3(sorted_rois, :);
        all_vals = [hm1(:); hm2(:); hm3(:)];
        clim_min = prctile(all_vals, 1);
        clim_max = prctile(all_vals, 99);
        hm = {hm1, hm2, hm3};   % pre-extracted for plotting loop

        fig3 = figure('Name',sprintf('Heatmap — %s',sl),'Color','w',...
                      'Position',[200 100 1100 650]);

        for b = 1:3
            subplot(1,3,b);
            imagesc(time_axis, 1:numel(sorted_rois), hm{b}, [clim_min clim_max]);
            colormap(gca, redwhiteblue_cmap(256)); colorbar; hold on;
            xline((params.stim_frame-1)/params.Fs,'w--','LineWidth',1.5,'HandleVisibility','off');
            xlabel('Time (s)'); ylabel('ROI (sorted)');
            title(params.block_names{b});
        end
        sgtitle(sprintf('ΔF/F heatmap — %s stim (n=%d ROIs)  |  colour scale: [%.2f  %.2f]', ...
                sl, sum(resp_mask), clim_min, clim_max));
        if params.save_figures
            savefig(fig3, fullfile(params.output_dir,sprintf('fig3_heatmap_%s.fig',sl)));
            exportgraphics(fig3, fullfile(params.output_dir,sprintf('fig3_heatmap_%s.pdf',sl)),...
                'ContentType','vector');
            exportgraphics(fig3, fullfile(params.output_dir,sprintf('fig3_heatmap_%s.png',sl)),...
                'Resolution',300);
        end
    end

    %% Fig 4: Normalised peak ΔF/F heatmap (PdCO effect visualisation)
    fig4 = figure('Name','Normalised PdCO effect heatmap','Color','w',...
                  'Position',[250 150 700 600]);
    for s = 1:2
        sl = stim_labels{s};
        if s==1; resp_mask=is_resp_optical; else; resp_mask=is_resp_whisker; end
        if sum(resp_mask)==0; continue; end
        subplot(1,2,s);
        norm_data = modulation.(sl).peak_norm(resp_mask,:);
        [~, sort_idx] = sort(norm_data(:,2),'ascend');   % sort by PdCO-on suppression
        imagesc(1:3, 1:size(norm_data,1), norm_data(sort_idx,:), [0 2]);
        colormap(gca, redwhiteblue_cmap(256)); colorbar;
        set(gca,'XTick',1:3,'XTickLabel',params.block_names,'XTickLabelRotation',20);
        ylabel('ROI (sorted by PdCO suppression)');
        title(sprintf('%s (n=%d)',sl,sum(resp_mask)));
    end
    sgtitle('Normalised peak ΔF/F (relative to baseline)');
    if params.save_figures
        savefig(fig4, fullfile(params.output_dir,'fig4_norm_heatmap.fig'));
        exportgraphics(fig4, fullfile(params.output_dir,'fig4_norm_heatmap.pdf'),...
            'ContentType','vector');
        exportgraphics(fig4, fullfile(params.output_dir,'fig4_norm_heatmap.png'),...
            'Resolution',300);
    end
end

%% Fig 5: ROI classification pie chart
fig5 = figure('Name','ROI classification','Color','w','Position',[300 200 620 450]);
counts = histcounts(roi_class, -0.5:3.5);
non_zero = counts > 0;
p5 = pie(counts(non_zero), zeros(1,sum(non_zero)));
% pie() always generates text objects — delete them all, use legend instead
delete(findobj(fig5, 'Type','text'));
colormap(fig5, class_colors(non_zero,:));
total_rois = sum(counts);
non_zero_labels = class_labels(non_zero);
non_zero_counts = counts(non_zero);
legend_labels = cell(1, sum(non_zero));
for li = 1:sum(non_zero)
    legend_labels{li} = sprintf('%s  (n=%d, %.1f%%)', ...
        non_zero_labels{li}, non_zero_counts(li), 100*non_zero_counts(li)/total_rois);
end
lgd5 = legend(legend_labels, 'Location','eastoutside', 'FontSize',9);
lgd5.EdgeColor = 'none';
title(sprintf('ROI response classification (n=%d total)', n_roi));
if params.save_figures
    savefig(fig5, fullfile(params.output_dir,'fig5_roi_classification.fig'));
    exportgraphics(fig5, fullfile(params.output_dir,'fig5_roi_classification.pdf'),...
        'ContentType','vector');
    exportgraphics(fig5, fullfile(params.output_dir,'fig5_roi_classification.png'),...
        'Resolution',300);
end

%% ──────────────────────────────────────────────────────────
%  10.  SAVE RESULTS
%% ──────────────────────────────────────────────────────────
fprintf('\n=== Saving results ===\n');

results = struct();
results.params             = params;
results.n_roi              = n_roi;
results.n_roi_total        = n_roi_total;
results.cell_idx           = cell_idx;
results.roi_yx             = roi_yx;          % centroid positions [y x] in pixels
results.roi_radius         = roi_radius;
results.img_size           = [img_Ly, img_Lx];
results.dFF                = dFF;             % [n_roi × n_frames × n_trials]
results.mean_resp          = mean_resp;
results.sem_resp           = sem_resp;
results.modulation         = modulation;
results.roi_class          = roi_class;       % 0–3
results.pdco_mod_category  = pdco_mod_category;
results.is_resp_optical    = is_resp_optical;
results.is_resp_whisker    = is_resp_whisker;
results.trial_meta         = trial_meta;
results.resp_stat_optical  = resp_stat_optical;
results.resp_stat_whisker  = resp_stat_whisker;
results.potency_traces     = potency_traces;
results.time_axis          = time_axis;

save_path = fullfile(params.output_dir, 'pdco_calcium_results.mat');
save(save_path, 'results', '-v7.3');
fprintf('  Saved: %s\n', save_path);
fprintf('\n=== Analysis complete. ===\n\n');

%% ══════════════════════════════════════════════════════════
%  LOCAL HELPER FUNCTIONS
%% ══════════════════════════════════════════════════════════

function dFF = compute_dFF(F_trials, baseline_frames, n_roi, n_frames, n_trials)
% ΔF/F  with F0 = median fluorescence across pre-stim baseline frames (per trial).
    dFF = zeros(n_roi, n_frames, n_trials);
    for t = 1:n_trials
        F_bl = F_trials(:, baseline_frames, t);
        F0   = median(F_bl, 2);        % [n_roi × 1]
        F0(F0 <= 0) = NaN;             % guard against zero / negative baseline
        dFF(:,:,t) = (F_trials(:,:,t) - F0) ./ F0;
    end
end

% ─────────────────────────────────────────────────────────
function [opt_trials, wh_trials] = get_trial_indices(trial_meta, block_num)
% Return trial indices belonging to block_num, split by stim type.
    opt_trials = find(arrayfun(@(x) x.block==block_num && x.stim_type==1, trial_meta));
    wh_trials  = find(arrayfun(@(x) x.block==block_num && x.stim_type==2, trial_meta));
end

% ─────────────────────────────────────────────────────────
function [is_resp, resp_stat] = detect_responsive_rois(...
        dFF, trial_idx, resp_window, base_window, params)
% Classify each ROI as responsive or not, based on baseline-block trials.
%
% Criteria (ALL must pass):
%   1. Per-trial: peak ΔF/F in resp_window > snr_threshold × SD of baseline
%      This must be true in at least min_responsive_trials out of all trials.
%   2. Mean peak ΔF/F across passing trials > min_peak_dff
%
% No Wilcoxon test — SNR + consistency is more appropriate for sparse
% dendritic/neuropil signals with low trial counts.

    n_roi    = size(dFF, 1);
    n_trials = numel(trial_idx);
    is_resp  = false(n_roi, 1);
    resp_stat(n_roi) = struct('n_passing_trials',NaN,'snr_per_trial',NaN,'peak_mean',NaN);

    for r = 1:n_roi
        % Peak ΔF/F in response window, per trial
        resp_peaks = squeeze(max(dFF(r, resp_window, trial_idx), [], 2));   % [n_trials x 1]
        % SD of baseline, per trial
        base_stds  = squeeze(std(dFF(r, base_window, trial_idx), 0, 2));    % [n_trials x 1]

        % Per-trial SNR: does peak exceed threshold x baseline SD?
        snr_per_trial  = resp_peaks ./ (base_stds + 1e-6);                  % [n_trials x 1]
        trials_passing = snr_per_trial >= params.snr_threshold;              % logical [n_trials x 1]
        n_passing      = sum(trials_passing);

        peak_mean = mean(resp_peaks(trials_passing), 'omitnan');
        if isnan(peak_mean); peak_mean = 0; end

        resp_stat(r).n_passing_trials = n_passing;
        resp_stat(r).snr_per_trial    = snr_per_trial;
        resp_stat(r).peak_mean        = peak_mean;

        is_resp(r) = (n_passing  >= params.min_responsive_trials) && ...
                     (peak_mean  >  params.min_peak_dff);
    end
end

% ─────────────────────────────────────────────────────────
function label = stim_type_label(stim_type)
    if stim_type == 1; label = 'optical'; else; label = 'whisker'; end
end

% ─────────────────────────────────────────────────────────
function print_trial_summary(trial_meta, params)
    fprintf('\n  Trial breakdown:\n');
    for b = 1:params.n_blocks
        opt_n = sum(arrayfun(@(x) x.block==b && x.stim_type==1, trial_meta));
        wh_n  = sum(arrayfun(@(x) x.block==b && x.stim_type==2, trial_meta));
        fprintf('    Block %d (%s):  %d optical  |  %d whisker\n',...
            b, params.block_names{b}, opt_n, wh_n);
    end
    fprintf('\n');
end

% ─────────────────────────────────────────────────────────
function draw_roi_outlines(ax, roi_idx, color, alpha, lw, label, boundaries)
% Draw Suite2p ROI outlines as filled patches on axes ax.
% First ROI of each class gets a legend entry; the rest are hidden.
    first = true;
    for ri = 1:numel(roi_idx)
        r = roi_idx(ri);
        B = boundaries{r};
        if isempty(B); continue; end
        if first && ~isempty(label)
            patch(ax, B(:,2), B(:,1), color, ...
                'EdgeColor', color, 'FaceAlpha', alpha, ...
                'EdgeAlpha', 1.0, 'LineWidth', lw, ...
                'DisplayName', label);
            first = false;
        else
            patch(ax, B(:,2), B(:,1), color, ...
                'EdgeColor', color, 'FaceAlpha', alpha, ...
                'EdgeAlpha', 1.0, 'LineWidth', lw, ...
                'HandleVisibility','off');
        end
    end
end

% ─────────────────────────────────────────────────────────
function cmap = redwhiteblue_cmap(n)
% Diverging colormap: blue → white → red (good for ΔF/F centred at zero).
    c1 = [0.10 0.30 0.80];
    c2 = [1.00 1.00 1.00];
    c3 = [0.80 0.10 0.10];
    half = floor(n/2);
    cmap = [interp1([0 1],[c1;c2],linspace(0,1,half));
            interp1([0 1],[c2;c3],linspace(0,1,n-half))];
end