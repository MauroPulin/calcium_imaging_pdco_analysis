%% ============================================================
%  SINGLE-ROI INSPECTOR
%  Run after the main analysis to interactively browse ROIs.
%
%  Usage:
%    load('results/pdco_calcium_results.mat');
%    inspect_roi(results, roi_num);   % e.g. inspect_roi(results, 5)
%    inspect_roi(results);            % interactive: prompts for ROI number
%% ============================================================

function inspect_roi(results, roi_num)

    if nargin < 2
        roi_num = input('Enter ROI number to inspect: ');
    end

    if roi_num < 1 || roi_num > results.n_roi
        error('ROI %d out of range (1–%d)', roi_num, results.n_roi);
    end

    p       = results.params;
    ta      = results.time_axis;
    sl      = {'optical','whisker'};
    colors  = {[0.2 0.5 0.9],[0.9 0.4 0.1]};
    block_colors = {[0.3 0.3 0.3],[0.85 0.15 0.15],[0.15 0.65 0.25]};

    % ROI info
    is_opt = results.is_resp_optical(roi_num);
    is_wh  = results.is_resp_whisker(roi_num);
    cls    = results.roi_class(roi_num);
    cls_names = {'Non-responsive','Optical only','Whisker only','Both'};
    fprintf('\nROI %d: %s\n', roi_num, cls_names{cls+1});
    fprintf('  Optical resp:  %s\n', mat2str(is_opt));
    fprintf('  Whisker resp:  %s\n', mat2str(is_wh));

    fig = figure('Name',sprintf('ROI %d inspection',roi_num),'Color','w',...
                 'Position',[100 100 1200 700]);

    for s = 1:2
        % --- Row 1: trial-by-trial heatmap ---
        subplot(2, 4, (s-1)*4 + 1);
        stim_trials = arrayfun(@(x) x.stim_type==s, results.trial_meta);
        dff_stim = squeeze(results.dFF(roi_num, :, stim_trials));  % [frames × n_stim_trials]
        imagesc(ta, 1:sum(stim_trials), dff_stim', [-0.2 0.8]);
        colormap(gca, redwhiteblue_cmap(256));
        colorbar; hold on;
        xline(p.stim_frame/p.Fs,'w--','LineWidth',1.5);
        xlabel('Time (s)'); ylabel('Trial');
        title(sprintf('%s trials (all blocks)', sl{s}));

        % --- Row 2: mean per block ---
        subplot(2, 4, (s-1)*4 + [2 3]);
        hold on;
        for b = 1:3
            mr  = results.mean_resp.(sl{s}){b};
            sem = results.sem_resp.(sl{s}){b};
            col = block_colors{b};
            fill([ta, fliplr(ta)], ...
                 [mr(roi_num,:)+sem(roi_num,:), fliplr(mr(roi_num,:)-sem(roi_num,:))],...
                 col,'FaceAlpha',0.15,'EdgeColor','none');
            plot(ta, mr(roi_num,:),'Color',col,'LineWidth',2,'DisplayName',p.block_names{b});
        end
        xline(p.stim_frame/p.Fs,'--','Color',colors{s},'LineWidth',1.5);
        xlabel('Time (s)'); ylabel('ΔF/F');
        title(sprintf('ROI %d — %s mean ΔF/F',roi_num,sl{s}));
        legend('Location','northeast'); box off;

        % --- Row 3: peak ΔF/F across blocks ---
        subplot(2, 4, (s-1)*4 + 4);
        peaks = results.modulation.(sl{s}).peak_mean(roi_num,:);
        bh = bar(1:3, peaks, 0.6, 'FaceColor','flat');
        for b=1:3; bh.CData(b,:) = block_colors{b}; end
        set(gca,'XTick',1:3,'XTickLabel',p.block_names,'XTickLabelRotation',20);
        ylabel('Peak ΔF/F'); title('Block comparison'); box off;
        yline(0,'k:'); 
    end

    sgtitle(sprintf('ROI %d — %s', roi_num, cls_names{cls+1}));
end

% ─────────────────────────────────────────────
function cmap = redwhiteblue_cmap(n)
    c1 = [0.1 0.3 0.8]; c2 = [1 1 1]; c3 = [0.8 0.1 0.1];
    half = floor(n/2);
    cmap = [interp1([0 1],[c1;c2],linspace(0,1,half));
            interp1([0 1],[c2;c3],linspace(0,1,n-half))];
end
