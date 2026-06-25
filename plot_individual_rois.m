%% ============================================================
%  PLOT INDIVIDUAL ROI TRACES — Top N responsive ROIs
%  Loads from pdco_calcium_results.mat (output of main script)
%
%  For each stimulation type (optical / whisker):
%    - Takes the top N ROIs sorted by baseline peak ΔF/F
%    - Plots one figure per ROI showing:
%        * Mean ΔF/F trace ± SEM for each block (overlaid)
%        * Individual trial traces (faint, behind mean)
%        * Suite2p ROI ID in the title
%        * Stim onset marker(s)
%% ============================================================

clear; clc; close all;

%% ── USER PARAMETERS ─────────────────────────────────────────
results_path = '\\sv-nas1.rcp.epfl.ch\Petersen-Lab\analysis\Mauro_Pulin\Data_all\Rig6\2026\20260324_GCaMP_PdCO\MP099\FOV2\results\pdco_calcium_results.mat';

n_rois_to_plot = 30;        % how many top ROIs to plot per stim type
save_figures   = true;      % save as .pdf in same folder as results

% Artifact frames to blank for optical trials (0-indexed Suite2p frames)
opt_artifact_frames = [61, 62, 63];   % artifact appears 1 frame after stim onset (ScanImage readout timing)

%% ── LOAD RESULTS ─────────────────────────────────────────────
fprintf('Loading results...\n');
load(results_path, 'results');

p             = results.params;
time_axis     = results.time_axis;
dFF           = results.dFF;           % [n_roi × n_frames × n_trials]
mean_resp     = results.mean_resp;
sem_resp      = results.sem_resp;
modulation    = results.modulation;
trial_meta    = results.trial_meta;
cell_idx      = results.cell_idx;      % Suite2p IDs (1-indexed into full ROI list)
is_resp_opt   = results.is_resp_optical;
is_resp_wh    = results.is_resp_whisker;

n_frames      = size(dFF, 2);
block_colors  = {[0.35 0.35 0.35],[0.85 0.10 0.85],[0.10 0.65 0.25]};  % grey / magenta / green
stim_colors   = {[0.20 0.50 0.90],[0.90 0.40 0.10]};   % optical, whisker
stim_labels   = {'optical','whisker'};
resp_masks    = {is_resp_opt, is_resp_wh};

output_dir    = fileparts(results_path);
roi_fig_dir   = fullfile(output_dir, 'individual_roi_traces');
if ~exist(roi_fig_dir,'dir'); mkdir(roi_fig_dir); end

%% ── GET TRIAL INDICES PER BLOCK & STIM TYPE ─────────────────
trial_sets = cell(2,3);   % {stim_type, block}
for s = 1:2
    for b = 1:3
        trial_sets{s,b} = find(arrayfun(@(x) x.stim_type==s && x.block==b, trial_meta));
    end
end

%% ── PLOT LOOP ────────────────────────────────────────────────
for s = 1:2
    sl        = stim_labels{s};
    resp_mask = resp_masks{s};

    if sum(resp_mask) == 0
        fprintf('No responsive ROIs for %s stimulation.\n', sl);
        continue;
    end

    % Sort responsive ROIs by baseline peak ΔF/F (descending)
    resp_roi_idx      = find(resp_mask);                                    % indices into filtered ROI array
    [~, sort_order]   = sort(modulation.(sl).peak_mean(resp_mask, 1), 'descend');
    sorted_local_idx  = resp_roi_idx(sort_order);                          % local (filtered) indices
    sorted_s2p_ids    = cell_idx(sorted_local_idx);                        % Suite2p IDs (original full list)

    n_plot = min(n_rois_to_plot, numel(sorted_local_idx));
    fprintf('\n[%s] Plotting top %d ROIs (of %d responsive):\n', sl, n_plot, sum(resp_mask));
    fprintf('  Rank | Local idx | Suite2p ID | Baseline peak ΔF/F\n');
    fprintf('  -----|-----------|------------|-------------------\n');
    for k = 1:n_plot
        fprintf('  %4d | %9d | %10d | %.3f\n', k, sorted_local_idx(k), ...
            sorted_s2p_ids(k), modulation.(sl).peak_mean(sorted_local_idx(k),1));
    end

    % One figure per ROI
    for k = 1:n_plot
        r       = sorted_local_idx(k);   % local index into dFF
        s2p_id  = sorted_s2p_ids(k);     % Suite2p ID for title

        fig = figure('Name', sprintf('%s ROI rank %d — Suite2p #%d', sl, k, s2p_id), ...
                     'Color','w', 'Position', [100 100 950 420]);
        hold on;

        for b = 1:3
            tidx = trial_sets{s, b};
            if isempty(tidx); continue; end

            col = block_colors{b};

            % Mean ± SEM
            mr  = mean_resp.(sl){b};
            sem = sem_resp.(sl){b};
            gm  = mr(r, :);
            gs  = sem(r, :);

            if s == 1
                % For optical trials, split fill into pre- and post-artifact
                % segments — fill() silently drops the entire patch if NaNs
                % are present, so we plot two separate shaded regions instead.
                pre_frames  = 1 : opt_artifact_frames(1) - 1;
                post_frames = opt_artifact_frames(end) + 1 : numel(time_axis);
                for seg = {pre_frames, post_frames}
                    f = seg{1};
                    if numel(f) < 2; continue; end
                    fill([time_axis(f), fliplr(time_axis(f))], ...
                         [gm(f)+gs(f), fliplr(gm(f)-gs(f))], col, ...
                         'FaceAlpha',0.20, 'EdgeColor','none', 'HandleVisibility','off');
                end
                gm(opt_artifact_frames) = NaN;
            else
                fill([time_axis, fliplr(time_axis)], ...
                     [gm+gs, fliplr(gm-gs)], col, ...
                     'FaceAlpha',0.20, 'EdgeColor','none', 'HandleVisibility','off');
            end
            plot(time_axis, gm, 'Color', col, 'LineWidth', 2.5, ...
                 'DisplayName', p.block_names{b});
        end

        % Stim onset marker(s)
        xline((p.stim_frame-1)/p.Fs, '--', 'Color', stim_colors{s}, 'LineWidth', 1.5, ...
              'Label','Stim','LabelVerticalAlignment','bottom','HandleVisibility','off');
        if s == 1
            xline((p.stim_frame-1)/p.Fs + p.opt_pulse2_offset_s, '--', ...
                  'Color', stim_colors{s}, 'LineWidth', 1.5, 'HandleVisibility','off');
        end

        % Annotations
        xlabel('Time (s)');
        ylabel('ΔF/F');
        title(sprintf('[%s stim]  Rank %d / %d  —  Suite2p ID: %d  —  Baseline peak ΔF/F: %.3f', ...
              sl, k, sum(resp_mask), s2p_id, modulation.(sl).peak_mean(r,1)));
        legend('Location','northeast');
        box off;

        % Y-axis: auto-scale to the data, ignoring artifact frames
        all_vals = dFF(r, :, :);
        all_vals(1, opt_artifact_frames, :) = NaN;
        ylo = prctile(all_vals(:), 1);
        yhi = prctile(all_vals(:), 99);
        pad = (yhi - ylo) * 0.1;
        ylim([ylo - pad, yhi + pad]);

        if save_figures
            fname = sprintf('roi_traces_%s_rank%02d_s2p%d', sl, k, s2p_id);
            savefig(fig, fullfile(roi_fig_dir, [fname '.fig']));
            exportgraphics(fig, fullfile(roi_fig_dir, [fname '.pdf']), 'ContentType','vector');
            exportgraphics(fig, fullfile(roi_fig_dir, [fname '.png']), 'Resolution',300);
        end
    end
end

fprintf('\nDone.\n');