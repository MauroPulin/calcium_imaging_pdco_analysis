%% ============================================================
%  TRIAL-BY-TRIAL TRACE PLOTS — Top 10 responsive ROIs
%  Loads from pdco_calcium_results.mat (output of main script)
%
%  For each ROI (top 10 optical + top 10 whisker, sorted by
%  baseline peak ΔF/F):
%    One figure with subplots arranged as:
%      Rows    = blocks (Baseline / PdCO on / PdCO off)
%      Columns = individual trials (10 per block)
%    Optical and whisker shown in separate figures.
%    Suite2p ROI ID shown in the figure title.
%% ============================================================

clear; clc; close all;

%% ── USER PARAMETERS ─────────────────────────────────────────
results_path = '\\sv-nas1.rcp.epfl.ch\Petersen-Lab\analysis\Mauro_Pulin\Data_all\Rig6\2026\20260324_GCaMP_PdCO\MP099\FOV2\results\pdco_calcium_results.mat';

n_rois_to_plot     = 2;       % top N ROIs per stim type
n_trials_to_plot   = Inf;      % trials per block to plot: Inf = all, or e.g. 3 for first 3
save_figures       = true;

% Artifact frames to blank for optical trials (0-indexed, Suite2p)
opt_artifact_frames = [61, 62, 63];   % artifact appears 1 frame after stim onset (ScanImage readout timing)

%% ── LOAD RESULTS ─────────────────────────────────────────────
fprintf('Loading results...\n');
load(results_path, 'results');

p          = results.params;
time_axis  = results.time_axis;
dFF        = results.dFF;        % [n_roi × n_frames × n_trials]
modulation = results.modulation;
trial_meta = results.trial_meta;
cell_idx   = results.cell_idx;   % Suite2p IDs
is_resp_opt = results.is_resp_optical;
is_resp_wh  = results.is_resp_whisker;

n_blocks   = p.n_blocks;
block_names = p.block_names;

% Colours
block_colors = {[0.35 0.35 0.35],[0.85 0.10 0.85],[0.10 0.65 0.25]};  % grey / magenta / green
stim_colors  = {[0.20 0.50 0.90],[0.90 0.40 0.10]};   % optical / whisker
stim_labels  = {'optical','whisker'};
resp_masks   = {is_resp_opt, is_resp_wh};

% Output subfolder
output_dir  = fileparts(results_path);
trial_fig_dir = fullfile(output_dir, 'trial_by_trial_traces');
if ~exist(trial_fig_dir,'dir'); mkdir(trial_fig_dir); end

%% ── GET TRIAL INDICES PER BLOCK & STIM TYPE ─────────────────
% trial_sets{s, b} = vector of trial indices into dFF dim 3
trial_sets = cell(2, n_blocks);
for s = 1:2
    for b = 1:n_blocks
        trial_sets{s,b} = find(arrayfun(@(x) x.stim_type==s && x.block==b, trial_meta));
    end
end

n_trials_per_block_total = p.n_trials_per_block / 2;   % trials of each stim type per block

% Apply user limit — cap at actual number of trials available
if isinf(n_trials_to_plot)
    n_trials_to_show = n_trials_per_block_total;
else
    n_trials_to_show = min(round(n_trials_to_plot), n_trials_per_block_total);
end
fprintf('Plotting %d / %d trials per block', n_trials_to_show, n_trials_per_block_total);

%% ── PLOT LOOP ────────────────────────────────────────────────
for s = 1:2
    sl        = stim_labels{s};
    resp_mask = resp_masks{s};

    if sum(resp_mask) == 0
        fprintf('No responsive ROIs for %s stimulation.\n', sl);
        continue;
    end

    % Sort by baseline peak ΔF/F descending
    resp_roi_idx     = find(resp_mask);
    [~, sort_order]  = sort(modulation.(sl).peak_mean(resp_mask,1), 'descend');
    sorted_local_idx = resp_roi_idx(sort_order);
    sorted_s2p_ids   = cell_idx(sorted_local_idx);

    n_plot = min(n_rois_to_plot, numel(sorted_local_idx));
    fprintf('\n[%s] Plotting trial-by-trial for top %d ROIs...\n', sl, n_plot);

    for k = 1:n_plot
        r      = sorted_local_idx(k);
        s2p_id = sorted_s2p_ids(k);

        % ── Layout: n_blocks rows × n_trials_per_block columns ──
        fig = figure('Name', sprintf('Trial-by-trial %s — Rank %d Suite2p #%d', sl, k, s2p_id), ...
                     'Color','w', ...
                     'Position', [50 50 180*n_trials_to_show 280*n_blocks]);

        % Shared y-axis limits across all subplots for this ROI
        % Use 1st–99th percentile of all trials, excluding artifact frames
        all_vals = squeeze(dFF(r, :, :));   % [n_frames × n_trials]
        if s == 1
            all_vals(opt_artifact_frames, :) = NaN;
        end
        ylo = prctile(all_vals(:), 1);
        yhi = prctile(all_vals(:), 99);
        ypad = (yhi - ylo) * 0.12;
        ylo = ylo - ypad;
        yhi = yhi + ypad;

        for b = 1:n_blocks
            tidx = trial_sets{s, b};   % trial indices for this block & stim type
            col  = block_colors{b};

            % Limit to first n_trials_to_show trials of this block/stim type
            tidx = tidx(1:min(n_trials_to_show, numel(tidx)));

            for t = 1:numel(tidx)
                sp_idx = (b-1)*n_trials_to_show + t;
                ax = subplot(n_blocks, n_trials_to_show, sp_idx);
                hold(ax, 'on');

                % Trial trace
                tr = squeeze(dFF(r, :, tidx(t)));
                if s == 1
                    tr(opt_artifact_frames) = NaN;
                end
                plot(ax, time_axis, tr, 'Color', col, 'LineWidth', 1.0);

                % Stim marker
                xline(ax, (p.stim_frame-1)/p.Fs, '--', 'Color', stim_colors{s}, ...
                      'LineWidth', 1.0, 'HandleVisibility','off');
                if s == 1
                    xline(ax, (p.stim_frame-1)/p.Fs + p.opt_pulse2_offset_s, '--', ...
                          'Color', stim_colors{s}, 'LineWidth', 1, ...
                          'HandleVisibility','off');
                end

                % Axes formatting
                ylim(ax, [ylo yhi]);
                xlim(ax, [time_axis(1) time_axis(end)]);
                yline(ax, 0, ':', 'Color',[0.7 0.7 0.7], 'LineWidth',0.5, ...
                      'HandleVisibility','off');

                % Only show axis labels on edges to reduce clutter
                if t == 1
                    ylabel(ax, 'ΔF/F', 'FontSize', 8);
                else
                    set(ax, 'YTickLabel', []);
                end
                if b == n_blocks
                    xlabel(ax, 'Time (s)', 'FontSize', 8);
                else
                    set(ax, 'XTickLabel', []);
                end

                % Trial number on top row
                if b == 1
                    title(ax, sprintf('Trial %d', t), 'FontSize', 8, 'FontWeight','normal');
                end

                % Block label on leftmost column
                if t == 1
                    text(ax, time_axis(1), yhi - 0.05*(yhi-ylo), block_names{b}, ...
                         'FontSize', 8, 'FontWeight','bold', 'Color', col, ...
                         'VerticalAlignment','top');
                end

                set(ax, 'FontSize', 7, 'TickDir','out', 'Box','off');
            end
        end

        % Figure title with Suite2p ID and rank
        sgtitle(sprintf('[%s stim]  Rank %d / %d  —  Suite2p ID: %d  —  Baseline peak ΔF/F: %.3f', ...
                sl, k, sum(resp_mask), s2p_id, modulation.(sl).peak_mean(r,1)), ...
                'FontSize', 10, 'FontWeight','bold');

        if save_figures
            fname = sprintf('trial_by_trial_%s_rank%02d_s2p%d', sl, k, s2p_id);
            savefig(fig, fullfile(trial_fig_dir, [fname '.fig']));
            exportgraphics(fig, fullfile(trial_fig_dir, [fname '.pdf']), 'ContentType','vector');
            exportgraphics(fig, fullfile(trial_fig_dir, [fname '.png']), 'Resolution',300);
            fprintf('  Saved: %s\n', fname);
        end
    end
end

fprintf('\nDone.\n');