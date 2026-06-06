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
params.suite2p_dir    = '\\sv-nas1.rcp.epfl.ch\Petersen-Lab\analysis\Mauro_Pulin\Data_all\Rig6\2026\20260520_GCaMP_PdCO\MP105\SI\FOV1\tiffs_to_analyse\suite2p\plane0';  % folder containing Fall.mat
params.wavesurfer_dir = '\\sv-nas1.rcp.epfl.ch\Petersen-Lab\analysis\Mauro_Pulin\Data_all\Rig6\2026\20260520_GCaMP_PdCO\MP105\SI\FOV1\wavesurfer';       % WaveSurfer .h5 folder (set '' to skip)
params.output_dir     = '\\sv-nas1.rcp.epfl.ch\Petersen-Lab\analysis\Mauro_Pulin\Data_all\Rig6\2026\20260520_GCaMP_PdCO\MP105\SI\FOV1\results';          % where figures & results are saved

% --- Acquisition structure ---
params.Fs                 = 30;    % imaging frame rate (Hz); overridden by ops.fs if present
params.n_trials_per_block = 20;    % trials per condition
params.n_blocks           = 3;     % baseline / PdCO on / PdCO off
params.block_names        = {'Baseline','PdCO on','PdCO off'};

% --- Stimulation ---
params.stim_frame         = 61;    % first stim frame (1-indexed)
params.opt_pulse2_offset  = 2;     % frame offset of 2nd optical pulse (50 ms @ 30 Hz ≈ 1.5 → 2)
% Trial type sequence within each block: 1 = optical, 2 = whisker
% Default: odd trials = optical, even = whisker
params.stim_sequence = repmat([1 2], 1, params.n_trials_per_block/2);

% --- Neuropil correction ---
params.neuropil_coeff = 0.7;       % standard Suite2p coefficient

% --- ΔF/F baseline ---
params.baseline_frames = 1:50;     % pre-stim frames for F0 (~1.67 s before stim)

% --- Response detection ---
params.response_window = [62 90];  % frames defining the response epoch (~0–1 s post-stim)
params.baseline_window = params.baseline_frames;
params.alpha           = 0.05;     % Wilcoxon p-value threshold
params.min_peak_dff    = 0.10;     % minimum peak ΔF/F (10 %)
params.min_snr         = 2.0;      % minimum SNR (peak / baseline SD)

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
%  1.  LOAD SUITE2P  Fall.mat
%% ──────────────────────────────────────────────────────────
fprintf('\n=== Loading Suite2p Fall.mat ===\n');

fall_path = fullfile(params.suite2p_dir, 'Fall.mat');
if ~isfile(fall_path)
    error('Fall.mat not found at:\n  %s\nCheck params.suite2p_dir.', fall_path);
end

% Use matfile() instead of load() — handles UNC network paths (\\server\...)
% more reliably than load() on Windows.
fprintf('  Reading: %s\n', fall_path);
try
    m = matfile(fall_path);
catch ME
    error('matfile() failed on Fall.mat:\n  %s\nTry mapping the network drive to a letter (e.g. Z:) and updating params.suite2p_dir.', ME.message);
end

% Validate required fields before loading into memory
required = {'F','Fneu','iscell','stat','ops'};
info = whos(m);
present = {info.name};
for r = 1:numel(required)
    if ~ismember(required{r}, present)
        error('Fall.mat is missing variable: %s\n  Found: %s', ...
              required{r}, strjoin(present, ', '));
    end
end

% Load each variable individually (more robust than s2p = load(fall_path))
fprintf('  Loading F      ...\n'); F_raw  = double(m.F);
fprintf('  Loading Fneu   ...\n'); Fneu   = double(m.Fneu);
fprintf('  Loading iscell ...\n'); iscell = m.iscell;
fprintf('  Loading stat   ...\n'); stat   = m.stat;
fprintf('  Loading ops    ...\n'); ops    = m.ops;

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
%      Criterion (all three must be met):
%        (1) Wilcoxon signed-rank: response peak > baseline, p < alpha
%        (2) Mean peak ΔF/F > min_peak_dff
%        (3) SNR > min_snr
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
fprintf('\n=== Quantifying PdCO modulation ===\n');

modulation = struct();
for s = 1:2
    sl = stim_labels{s};
    for b = 1:3
        mr = mean_resp.(sl){b};
        modulation.(sl).peak_mean(:,b) = max(mr(:, resp_window), [], 2);
        modulation.(sl).area_mean(:,b) = mean(mr(:, resp_window), 2);
    end
    bl_peak = modulation.(sl).peak_mean(:,1);
    bl_peak(bl_peak <= 0) = NaN;
    modulation.(sl).peak_norm = modulation.(sl).peak_mean ./ bl_peak;
end

% ── Statistical tests ────────────────────────────────────
fprintf('\n  PdCO modulation statistics (responsive ROIs):\n');
pair_labels = {'Baseline vs PdCO-on','PdCO-on vs PdCO-off','Baseline vs PdCO-off'};
pairs       = {[1 2],[2 3],[1 3]};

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
threshold_decrease = 0.20;   % ≥20 % decrease = suppressed
threshold_recovery = 0.80;   % ≥80 % of baseline = recovered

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
%  8.  SPATIAL ROI MAPS  (uses stat centroids from Fall.mat)
%% ──────────────────────────────────────────────────────────
if ~exist(params.output_dir,'dir'); mkdir(params.output_dir); end

if params.plot_spatial
    fprintf('\n=== Generating spatial maps ===\n');

    % ── Fig S1a: ROI classification map ──────────────────
    fig_s1a = figure('Name','Spatial map — ROI classification','Color','w',...
                     'Position',[50 50 700 700]);
    ax = axes('Parent',fig_s1a);
    hold(ax,'on');

    % Draw all ROI footprints as outlines on a mean-image background
    % (if ops.meanImg is available)
    if isfield(ops,'meanImg')
        img_bg = ops.meanImg;
        img_bg = (img_bg - min(img_bg(:))) / (max(img_bg(:)) - min(img_bg(:)) + eps);
        imagesc(ax, img_bg, [0 1]);
        colormap(ax, gray);
    else
        set(ax,'Color','k');
        xlim(ax,[0 img_Lx]); ylim(ax,[0 img_Ly]);
    end
    axis(ax,'image','ij');   % image convention: y down

    % Scatter centroids, coloured by classification
    for c = 0:3
        mask = roi_class == c;
        if sum(mask)==0; continue; end
        scatter(ax, roi_yx(mask,2), roi_yx(mask,1), ...
            params.spatial_dot_scale * (roi_radius(mask)/mean(roi_radius)).^2, ...
            'filled', 'MarkerFaceColor', class_colors(c+1,:), ...
            'MarkerEdgeColor','none','MarkerFaceAlpha',0.75,...
            'DisplayName', sprintf('%s (n=%d)',class_labels{c+1},sum(mask)));
    end
    legend(ax,'Location','southoutside','NumColumns',2,'TextColor','w',...
           'Color','none','EdgeColor','none');
    title(ax,'ROI classification'); xlabel(ax,'x (px)'); ylabel(ax,'y (px)');
    set(ax,'XColor','w','YColor','w','FontSize',10);

    if params.save_figures
        savefig(fig_s1a, fullfile(params.output_dir,'figS1a_spatial_classification.fig'));
        exportgraphics(fig_s1a, fullfile(params.output_dir,'figS1a_spatial_classification.pdf'),...
            'ContentType','vector');
    end

    % ── Fig S1b & S1c: PdCO modulation maps (one per stim type) ──
    pdco_cmap = [0.20 0.70 0.30;   % Suppressed + Recovered  → green
                 0.85 0.15 0.15;   % Suppressed + Not recovered → red
                 0.85 0.70 0.10;   % Not suppressed           → yellow
                 0.55 0.55 0.55];  % Non-responsive           → grey

    for s = 1:2
        sl = stim_labels{s};
        if s==1; resp_mask=is_resp_optical; else; resp_mask=is_resp_whisker; end

        fig_s1b = figure('Name',sprintf('Spatial map — PdCO effect [%s]',sl),...
                         'Color','w','Position',[100+s*20 100 700 700]);
        ax2 = axes('Parent',fig_s1b);
        hold(ax2,'on');

        if isfield(ops,'meanImg')
            img_bg = ops.meanImg;
            img_bg = (img_bg - min(img_bg(:))) / (max(img_bg(:)) - min(img_bg(:)) + eps);
            imagesc(ax2, img_bg, [0 1]);
            colormap(ax2, gray);
        else
            set(ax2,'Color','k');
            xlim(ax2,[0 img_Lx]); ylim(ax2,[0 img_Ly]);
        end
        axis(ax2,'image','ij');

        % Non-responsive ROIs (dim background)
        nr_mask = ~resp_mask;
        scatter(ax2, roi_yx(nr_mask,2), roi_yx(nr_mask,1), 15, ...
            'filled','MarkerFaceColor',pdco_cmap(4,:),'MarkerFaceAlpha',0.25,...
            'MarkerEdgeColor','none','DisplayName',sprintf('Non-responsive (n=%d)',sum(nr_mask)));

        % Responsive ROIs coloured by PdCO category
        cat_col = pdco_mod_category(:,s);
        for c = 1:3
            mask = resp_mask & (cat_col == c);
            if sum(mask)==0; continue; end
            scatter(ax2, roi_yx(mask,2), roi_yx(mask,1), ...
                params.spatial_dot_scale * (roi_radius(mask)/mean(roi_radius)).^2, ...
                'filled','MarkerFaceColor',pdco_cmap(c,:),'MarkerFaceAlpha',0.85,...
                'MarkerEdgeColor','none','DisplayName',...
                sprintf('%s (n=%d)',pdco_cat_labels{c},sum(mask)));
        end
        legend(ax2,'Location','southoutside','NumColumns',1,'TextColor','w',...
               'Color','none','EdgeColor','none');
        title(ax2, sprintf('PdCO modulation — %s stimulation', sl));
        xlabel(ax2,'x (px)'); ylabel(ax2,'y (px)');
        set(ax2,'XColor','w','YColor','w','FontSize',10);

        if params.save_figures
            savefig(fig_s1b, fullfile(params.output_dir,...
                sprintf('figS1b_spatial_pdco_%s.fig',sl)));
            exportgraphics(fig_s1b, fullfile(params.output_dir,...
                sprintf('figS1b_spatial_pdco_%s.pdf',sl)),'ContentType','vector');
        end
    end

    % ── Fig S1d: Peak ΔF/F magnitude map (baseline block) ──
    fig_s1d = figure('Name','Spatial map — Response magnitude','Color','w',...
                     'Position',[150 150 1200 550]);
    stim_disp = {'optical','whisker'};
    for s = 1:2
        sl = stim_labels{s};
        subplot(1,2,s);
        ax3 = gca; hold(ax3,'on');
        if isfield(ops,'meanImg')
            img_bg = ops.meanImg;
            img_bg = (img_bg - min(img_bg(:))) / (max(img_bg(:)) - min(img_bg(:)) + eps);
            imagesc(ax3, img_bg, [0 1]);
            colormap(ax3, gray);
        else
            set(ax3,'Color','k');
            xlim(ax3,[0 img_Lx]); ylim(ax3,[0 img_Ly]);
        end
        axis(ax3,'image','ij');

        peak_vals = modulation.(sl).peak_mean(:,1);  % baseline block peaks
        peak_vals(peak_vals < 0) = 0;

        sc = scatter(ax3, roi_yx(:,2), roi_yx(:,1), ...
            params.spatial_dot_scale * (roi_radius/mean(roi_radius)).^2, ...
            peak_vals, 'filled','MarkerEdgeColor','none','MarkerFaceAlpha',0.8);
        colormap(ax3, hot);
        cb = colorbar(ax3); cb.Color = 'w';
        cb.Label.String = 'Peak ΔF/F (baseline)';
        clim(ax3, [0, max(peak_vals(:))+eps]);
        title(ax3, sprintf('Response magnitude — %s', stim_disp{s}));
        xlabel(ax3,'x (px)'); ylabel(ax3,'y (px)');
        set(ax3,'XColor','w','YColor','w','FontSize',10);
    end
    set(fig_s1d,'Color','k');
    sgtitle('Spatial map: peak ΔF/F (baseline block)','Color','w');

    if params.save_figures
        savefig(fig_s1d, fullfile(params.output_dir,'figS1d_spatial_magnitude.fig'));
        exportgraphics(fig_s1d, fullfile(params.output_dir,'figS1d_spatial_magnitude.pdf'),...
            'ContentType','vector');
    end
end

%% ──────────────────────────────────────────────────────────
%  9.  TRACE PLOTS & HEATMAPS
%% ──────────────────────────────────────────────────────────
time_axis    = (0:n_frames_per_trial-1) / params.Fs;
block_colors = {[0.35 0.35 0.35],[0.85 0.15 0.15],[0.10 0.65 0.25]};
stim_colors  = {[0.20 0.50 0.90],[0.90 0.40 0.10]};

if params.plot_traces
    fprintf('\n=== Generating trace plots ===\n');

    %% Fig 1: Grand mean ΔF/F traces — all blocks overlaid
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
            fill([time_axis, fliplr(time_axis)], ...
                 [gm+gs, fliplr(gm-gs)], col, 'FaceAlpha',0.15,'EdgeColor','none');
            plot(time_axis, gm, 'Color',col, 'LineWidth',2, ...
                 'DisplayName', params.block_names{b});
        end
        xline(params.stim_frame/params.Fs,'--','Color',stim_colors{s},'LineWidth',1.5,...
              'Label','Stim onset','LabelVerticalAlignment','bottom');
        if s==1
            xline((params.stim_frame+params.opt_pulse2_offset)/params.Fs,'--',...
                  'Color',stim_colors{s},'LineWidth',1,'HandleVisibility','off');
        end
        xlabel('Time (s)'); ylabel('ΔF/F');
        title(sprintf('Grand mean ΔF/F — %s stim (n=%d ROIs)', sl, sum(resp_mask)));
        legend('Location','northeast'); box off;
        if params.save_figures
            savefig(fig1, fullfile(params.output_dir,sprintf('fig1_traces_%s.fig',sl)));
            exportgraphics(fig1, fullfile(params.output_dir,sprintf('fig1_traces_%s.pdf',sl)),...
                'ContentType','vector');
        end
    end

    %% Fig 2: Peak ΔF/F across blocks — bar + individual ROIs
    fig2 = figure('Name','PdCO modulation — peak ΔF/F','Color','w','Position',[150 150 700 500]);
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
        ylabel('Peak ΔF/F'); title(sprintf('%s stim (n=%d)',sl,sum(resp_mask)));
        box off;
    end
    sgtitle('PdCO modulation — peak ΔF/F per block');
    if params.save_figures
        savefig(fig2, fullfile(params.output_dir,'fig2_pdco_modulation.fig'));
        exportgraphics(fig2, fullfile(params.output_dir,'fig2_pdco_modulation.pdf'),...
            'ContentType','vector');
    end
end

if params.plot_heatmaps
    fprintf('=== Generating heatmaps ===\n');

    %% Fig 3: ΔF/F heatmap — sorted by baseline response magnitude
    for s = 1:2
        sl = stim_labels{s};
        if s==1; resp_mask=is_resp_optical; else; resp_mask=is_resp_whisker; end
        if sum(resp_mask)==0; continue; end

        resp_roi_idx = find(resp_mask);
        [~, sort_idx] = sort(modulation.(sl).peak_mean(resp_mask,1),'descend');
        sorted_rois  = resp_roi_idx(sort_idx);

        fig3 = figure('Name',sprintf('Heatmap — %s',sl),'Color','w',...
                      'Position',[200 100 1100 650]);
        for b = 1:3
            subplot(1,3,b);
            imagesc(time_axis, 1:numel(sorted_rois), ...
                    mean_resp.(sl){b}(sorted_rois,:), [-0.2 0.8]);
            colormap(gca, redwhiteblue_cmap(256)); colorbar; hold on;
            xline(params.stim_frame/params.Fs,'w--','LineWidth',1.5);
            xlabel('Time (s)'); ylabel('ROI (sorted)');
            title(params.block_names{b});
        end
        sgtitle(sprintf('ΔF/F heatmap — %s stim (n=%d ROIs)',sl,sum(resp_mask)));
        if params.save_figures
            savefig(fig3, fullfile(params.output_dir,sprintf('fig3_heatmap_%s.fig',sl)));
            exportgraphics(fig3, fullfile(params.output_dir,sprintf('fig3_heatmap_%s.pdf',sl)),...
                'ContentType','vector');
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
    end
end

%% Fig 5: ROI classification pie chart
fig5 = figure('Name','ROI classification','Color','w','Position',[300 200 500 450]);
counts = histcounts(roi_class, -0.5:3.5);
non_zero = counts > 0;
pie(counts(non_zero), class_labels(non_zero));
colormap(fig5, class_colors(non_zero,:));
title(sprintf('ROI response classification (n=%d total)', n_roi));
if params.save_figures
    savefig(fig5, fullfile(params.output_dir,'fig5_roi_classification.fig'));
    exportgraphics(fig5, fullfile(params.output_dir,'fig5_roi_classification.pdf'),...
        'ContentType','vector');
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
%   1. Wilcoxon signed-rank: per-trial peak in resp_window > mean in base_window, p < alpha
%   2. Mean peak ΔF/F  > params.min_peak_dff
%   3. SNR (peak / baseline SD) > params.min_snr

    n_roi    = size(dFF, 1);
    n_trials = numel(trial_idx);
    is_resp  = false(n_roi, 1);
    resp_stat(n_roi) = struct('p',NaN,'snr',NaN,'peak_mean',NaN);

    for r = 1:n_roi
        resp_peaks = squeeze(max( dFF(r, resp_window, trial_idx), [], 2));  % [n_trials]
        base_means = squeeze(mean(dFF(r, base_window, trial_idx),  2));     % [n_trials]
        base_stds  = squeeze(std( dFF(r, base_window, trial_idx),0,2));     % [n_trials]

        if n_trials < 5
            p = 1;
        else
            try
                p = signrank(resp_peaks(:), base_means(:));
            catch
                p = 1;
            end
        end

        peak_mean = mean(resp_peaks,  'omitnan');
        snr       = mean(resp_peaks ./ (base_stds + 1e-6), 'omitnan');

        resp_stat(r).p         = p;
        resp_stat(r).snr       = snr;
        resp_stat(r).peak_mean = peak_mean;

        is_resp(r) = (p         < params.alpha)        && ...
                     (peak_mean > params.min_peak_dff)  && ...
                     (snr       > params.min_snr);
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
function cmap = redwhiteblue_cmap(n)
% Diverging colormap: blue → white → red (good for ΔF/F centred at zero).
    c1 = [0.10 0.30 0.80];
    c2 = [1.00 1.00 1.00];
    c3 = [0.80 0.10 0.10];
    half = floor(n/2);
    cmap = [interp1([0 1],[c1;c2],linspace(0,1,half));
            interp1([0 1],[c2;c3],linspace(0,1,n-half))];
end
