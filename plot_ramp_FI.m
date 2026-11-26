function summary = plot_ramp_FI(pic, models)
% PLOT_RAMP_FI Measure firing rate as injected current rises and falls.
% main supplies the nominal PIC conductances and the two phenotype names.
% Columns show phenotypes; rows show PICs off and both PICs on.
% Output: one summary row per simulation, also saved alongside the figure.

%% Ramp protocol (all durations in ms)
branchDurationMs = 10000;   % 10 s from low to high, then 10 s back to low
labels = strrep(models,'_','-');
conditions = {'Both OFF','Both ON'};
restMs = 3500;
approachMs = 1000;
holdMs = 1200;
finalHoldMs = 500;
% Analyze only the two ramp branches after rest, approach, and low-current hold.
startMs = restMs + approachMs + holdMs;
turnMs = startMs + branchDurationMs;
endMs = turnMs + branchDurationMs;
rows = cell(4,16);
fig = figure('Name','Current ramp hysteresis','Color','w','WindowStyle','docked');
tiles = tiledlayout(fig,2,2,'TileSpacing','compact','Padding','compact');
title(tiles,sprintf('Firing on a triangular current ramp (%g s per branch)',branchDurationMs/1000));
axesByCase = gobjects(2,2);

%% Simulate both PIC conditions for each fitted phenotype
for i = 1:2
    % Load the fitted PIC-free baseline for the current phenotype.
    fitFile = fullfile(fileparts(mfilename('fullpath')), 'calibration', [models{i} '.mat']);
    fit = load(fitFile, 'p');
    base = fit.p;
    % Use the PIC-free rheobase to set identical limits for OFF and ON.
    low = -2*base.rheobase;
    high = 3*base.rheobase;
    displayLimits = [low high];
    if strcmp(models{i},'TA_like')
        displayLimits = [0 ceil(10*high)/10];
    end
    % Rows give [initial current, duration, final current]. First rest at
    % zero, approach low current, and hold there. Then sweep up and down
    % continuously and hold at low current to check if firing has stopped.
    protocol = [0 restMs 0; 0 approachMs low; low holdMs low; ...
                low branchDurationMs high; high branchDurationMs low; low finalHoldMs low];
    for condition = 1:2
        p = base;
        if condition == 2
            p.gNaP = pic.gNaP;
            p.gCAN = pic.gCAN;
        end
        % The protocol already includes its own zero-current rest.
        r = run_protocol(p,protocol,false);
        sp = r.spikes(:);
        up = sp(sp >= startMs & sp < turnMs);
        down = sp(sp >= turnMs & sp < endMs);
        % Map each peak time to injected current on its own linear branch.
        upI = low + (high-low)*(up-startMs)/branchDurationMs;
        downI = high - (high-low)*(down-turnMs)/branchDurationMs;
        % Recruitment and derecruitment are estimated at the first peak
        % on the ascent and the last peak on the descent, respectively.
        firstUp = NaN;
        lastDown = NaN;
        if ~isempty(up), firstUp = upI(1); end
        if ~isempty(down), lastDown = downI(end); end
        startHoldSpikes = nnz(sp >= startMs-holdMs & sp < startMs);
        endHoldSpikes = nnz(sp >= endMs);
        % Positive DeltaI means firing stopped below its recruitment current.
        deltaI = firstUp-lastDown;
        if startHoldSpikes > 0 || endHoldSpikes > 0
            % Positive DeltaI means firing stopped below its recruitment current.
        deltaI = NaN; % The low-current holds did not bracket recruitment.
        end

        tile = (condition-1)*2 + i;
        ax = nexttile(tiles,tile);
        axesByCase(condition,i) = ax;
        hold(ax,'on');
        xline(ax,0,':','HandleVisibility','off');
        % Compute intervals separately so no interval crosses the ramp peak.
        % Pair each rate with the mean injected current between its two spikes.
        upRate = 1000 ./ diff(up);
        downRate = 1000 ./ diff(down);
        upMidI = (upI(1:end-1) + upI(2:end)) / 2;
        downMidI = (downI(1:end-1) + downI(2:end)) / 2;

        % Draw the full curves with up to 20 markers per branch.
        upStride = max(1, ceil(numel(upRate)/20));
        downStride = max(1, ceil(numel(downRate)/20));
        plot(ax, upMidI, upRate, '-o', 'Color', [0.08 0.36 0.55], ...
            'LineWidth', 1.3, 'MarkerSize', 3, 'MarkerIndices', 1:upStride:numel(upRate));
        plot(ax, downMidI, downRate, '--s', 'Color', [0.70 0.28 0.12], ...
            'LineWidth', 1.3, 'MarkerSize', 3, 'MarkerIndices', 1:downStride:numel(downRate));
        % This rate describes the descent after recruitment. A missing
        % estimate is stored as NaN, so it stays distinct from 0 Hz.
        rateAtZero = NaN;
        % Interpolate only if the descending rate samples bracket zero current.
        if numel(downMidI) >= 2 && downMidI(end) <= 0 && downMidI(1) >= 0
            rateAtZero = interp1(flipud(downMidI),flipud(downRate),0);
            plot(ax,0,rateAtZero,'o','MarkerFaceColor',[0.70 0.28 0.12], ...
                'MarkerEdgeColor','none','HandleVisibility','off');
            text(ax,0,rateAtZero,sprintf('%.0f Hz  ',rateAtZero), ...
                'HorizontalAlignment','right','VerticalAlignment','bottom');
        end
        % Include every spike if a custom TA configuration fires below zero.
        displayLimits(1) = min([displayLimits(1); upI; downI]);
        grid(ax,'on');
        title(ax,[labels{i} ' | ' conditions{condition}]);
        if condition == 2, xlabel(ax,'Injected current (\muA/cm^2)'); end
        if i == 1, ylabel(ax,'Instantaneous rate (Hz)'); end
        if tile == 1
            key = legend(ax,{'Increasing current','Decreasing current'},'Orientation','horizontal');
            key.Layout.Tile = 'south';
        end
        rows(tile,:) = {labels{i},conditions{condition},p.gNaP,p.gCAN,branchDurationMs, ...
            low,high,nnz(sp < startMs),startHoldSpikes,numel(up),numel(down), ...
            endHoldSpikes,firstUp,lastDown,deltaI,rateAtZero};
    end
    set(axesByCase(:,i),'XLim',displayLimits);
    linkaxes(axesByCase(:,i),'y');
end
%% Export the four conditions and the corresponding figure
summary = cell2table(rows,'VariableNames',{'Model','Condition','gNaP','gCAN', ...
    'Leg_ms','I_min_uA_cm2','I_max_uA_cm2','Spikes_pre','Spikes_start_hold', ...
    'Spikes_up','Spikes_down','Spikes_end_hold','I_first_up_uA_cm2', ...
    'I_last_down_uA_cm2','DeltaI_uA_cm2','Down_rate_at_zero_Hz'});
outdir = fullfile(fileparts(mfilename('fullpath')),'results');
if ~exist(outdir,'dir'), mkdir(outdir); end
stem = sprintf('PIC_ramp_FI_%gms',branchDurationMs);
writetable(summary,fullfile(outdir,[stem '.csv']));
exportgraphics(fig,fullfile(outdir,[stem '.png']),'Resolution',200);
end
