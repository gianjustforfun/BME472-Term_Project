function compare_PIC(pic, models)
% COMPARE_PIC Compare four PIC conditions within each fitted phenotype.
% pic contains the nominal NaP and CAN conductances in mS/cm^2.
% models contains the calibration names supplied by main.
% Each simulation starts from the same phenotype-specific PIC-free fit.

root=fileparts(mfilename('fullpath'));
outdir=fullfile(root,'results');
if ~exist(outdir,'dir'), mkdir(outdir); end

%% Pulse protocol and conductance settings
labels = strrep(models, '_', '-');
% Each column switches NaP and CAN on or off for one condition.
conditions={'Both OFF','NaP ON','CAN ON','Both ON'};
useNaP=[0 1 0 1];
useCAN=[0 0 1 1];
pre=1500; pulse=500; post=1800;
rows=cell(8,20);
traces=cell(2,4);

%% Simulate one phenotype at a time
for i=1:2
    fitFile = fullfile(root, 'calibration', [models{i} '.mat']);
    fit = load(fitFile, 'p');
    base = fit.p;
    % Use the same current density in all four conditions of this phenotype.
    I=3*base.rheobase;
    for j=1:4
        p=base;
        p.gNaP=pic.gNaP*useNaP(j);
        p.gCAN=pic.gCAN*useCAN(j);

        % With either PIC enabled, allow a zero-current settling period
        % before recording. Its spikes are counted separately from pre.
        settleAtZero = logical(useNaP(j) || useCAN(j));
        [r,settlingSpikes]=run_protocol(p,[0 pre; I pulse; 0 post],settleAtZero);
        m=measure_response(r,pre,pulse,post);
        idx=(i-1)*4+j;
        rows(idx,:)={labels{i},conditions{j},p.gNaP,p.gCAN, ...
            base.rheobase,I,r.V(1),settlingSpikes, ...
            m.FIF,m.SSF,m.ratio,m.spikesPre,m.spikesDuring, ...
            m.spikesPost,m.spikesPost100,m.spikesPost500, ...
            m.spikesLast100,m.lastPostMs,m.voltageChange,m.afterdischarge};
        traces{i,j}=struct('r',r,'m',m);
        fprintf('%s | %-8s | FIF %.2f | SSF %.2f | spikes %d/%d/%d | ', ...
            labels{i},conditions{j},m.FIF,m.SSF, ...
            m.spikesPre,m.spikesDuring,m.spikesPost);
        fprintf('post >=500 ms: %d\n', m.spikesPost500);
    end
end

%% Export one row per phenotype and condition
% V_start is the voltage at the beginning of the recorded pre window.
names={'Model','Condition','gNaP','gCAN','OFF_rheobase', ...
    'Applied_current','V_start_mV','Spikes_settling', ...
    'FIF_Hz','SSF_Hz','FIF_over_SSF','Spikes_pre','Spikes_during', ...
    'Spikes_post','Spikes_post_after100ms','Spikes_post_after500ms', ...
    'Spikes_last100ms','Last_post_spike_ms','Late_post_voltage_change_mV', ...
    'Afterdischarge_screen'};
T=cell2table(rows,'VariableNames',names);
writetable(T,fullfile(outdir,'PIC_addition_summary.csv'));

%% Membrane potential around the pulse
% Time zero is pulse onset. Titles count peaks across the entire post window.
figure('Name','PIC addition - voltage','WindowStyle','docked');
for i=1:2
    for j=1:4
        subplot(2,4,(i-1)*4+j);
        r=traces{i,j}.r;
        plot(r.t-pre,r.V,'k','LineWidth',0.65);
        xline(0,':'); xline(pulse,':');
        xlim([-100 1000]); xticks(0:250:1000); ylim([-100 65]); grid on;
        title(sprintf('%s | %s | post %d',labels{i},conditions{j}, ...
            traces{i,j}.m.spikesPost));
        xlabel('Time from pulse onset (ms)');
        ylabel('Membrane potential (mV)');
    end
end
sgtitle(sprintf('Membrane potential (post counts over %.1f s after pulse offset)',post/1000));
exportgraphics(gcf,fullfile(outdir,'PIC_addition_voltage.png'),'Resolution',160);

%% Instantaneous firing rate during stimulation
% Each interval contributes one rate at the midpoint between its two peaks.
figure('Name','PIC addition - firing rate','WindowStyle','docked');
for i=1:2
    for j=1:4
        subplot(2,4,(i-1)*4+j);
        r=traces{i,j}.r;
        sp=r.spikes(r.spikes>=pre & r.spikes<pre+pulse);
        if numel(sp)>=2
            plot((sp(1:end-1)+sp(2:end))/2-pre,1000./diff(sp),'.-');
        end
        xlim([0 pulse]); grid on;
        title(sprintf('%s | %s',labels{i},conditions{j}));
        xlabel('Time from pulse onset (ms)');
        ylabel('Instantaneous rate (Hz)');
    end
end
sgtitle('Gain of function: firing-rate adaptation');
exportgraphics(gcf,fullfile(outdir,'PIC_addition_frequency.png'),'Resolution',160);

%% Poststimulus spike raster
% Here time zero is pulse offset. Each mark represents one spike peak.
figure('Name','PIC addition - poststimulus spike raster','WindowStyle','docked'); hold on;
tick=0;
rasterLabels = cell(1,8);
for i=1:2
    for j=1:4
        tick=tick+1;
        rasterLabels{tick} = sprintf('%s %s', strrep(models{i},'_like',''), conditions{j});
        sp=traces{i,j}.r.spikes;
        late=sp(sp>=pre+pulse)-(pre+pulse);
        if ~isempty(late), plot(late,tick*ones(size(late)),'k|','MarkerSize',12); end
    end
end
xlim([0 post]); ylim([0.5 8.5]); grid on;
set(gca,'YTick',1:8,'YTickLabel',rasterLabels);
xlabel('Time after stimulus offset (ms)');
title('Poststimulus spike peaks (empty row = no poststimulus spikes)');
exportgraphics(gcf,fullfile(outdir,'PIC_addition_postspikes.png'),'Resolution',160);
end
