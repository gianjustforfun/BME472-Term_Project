% MAIN Run the PIC-free baselines and evaluate the effects of adding PICs.
%
% Run this script from the project folder after saving both PIC-free fits.
% The fitting routines are in fitting_SOL/ and fitting_TA/.
%
% The script first evaluates the fitted SOL-like and TA-like models with
% NaP and CAN disabled. It then adds these conductances to the fitted
% models and compares firing during and after stimulation.

clear;
clc;
close all;

%% Project folders
% Build paths relative to this script so the results are always saved
% in the results folder of the current project.
root = fileparts(mfilename('fullpath'));
addpath(root);

outdir = fullfile(root, 'results');
if ~exist(outdir, 'dir')
    mkdir(outdir);
end

%% Models, nominal PIC conductances, and pulse timing
models = {'SOL_like', 'TA_like'};
nModels = numel(models);

% Conductances used in the nominal gain-of-function experiment.
% Defining them here does not activate them in the PIC-free models.
pic.gNaP = 0.01;   % Persistent sodium conductance (mS/cm^2)
pic.gCAN = 1.05;   % Ca-activated nonselective cation conductance (mS/cm^2)

% Each row passed to run_protocol is [current density, duration in ms].
% The recorded protocol starts with the prestimulus window.
pre   = 1500;   % Zero injected current before pulse onset (ms)
pulse = 500;    % Duration of the depolarizing current pulse (ms)
post  = 1800;   % Zero injected current after pulse offset (ms)

%% PIC-free baseline simulations
fprintf('================================================================\n')
fprintf('PIC-free baseline simulations\n');
fprintf('================================================================\n')

% One row per model. Column names are assigned when the table is created.
rows = cell(nModels, 12);

for k = 1:nModels
    % Load the fitted PIC-free parameters. Each phenotype receives a
    % pulse at three times its own PIC-free rheobase.
    model = models{k};
    fitFile = fullfile(root, 'calibration', [model '.mat']);
    fit = load(fitFile, 'p');
    p = fit.p;    
    pulseCurrent = 3 * p.rheobase;

    % Start from the fitted resting state. The third argument, false,
    % skips the optional settling period. The recorded pre window is
    % still simulated in full.
    segments = [0,            pre;
                pulseCurrent, pulse;
                0,            post];

    r = run_protocol(p, segments, false);
    m = measure_response(r, pre, pulse, post);

    % Estimate passive membrane properties using a separate small pulse.
    % Convert test current density to total current in nA:
    % (uA/cm^2) * (cm^2) * 1000 = nA. Then |dV| / |I| gives MOhm.
    [tau, dV] = passive_response(p);
    testCurrent_nA = 0.05 * p.area * 1000;
    Rin = abs(dV) / testCurrent_nA;

    % FIF and SSF come from the first and last complete interspike
    % intervals during the pulse. Spike counts use the full recording.
    fprintf('\n%s | Vrest %.2f mV | Rin %.2f MOhm | tau %.2f ms\n', ...
        models{k}, p.yRest(1), Rin, tau);
    fprintf('FIF %.2f Hz | SSF %.2f Hz | ratio %.2f | spikes pre/during/post: %d/%d/%d\n', ...
        m.FIF, m.SSF, m.ratio, m.spikesPre, m.spikesDuring, m.spikesPost);

    rows(k,:) = {models{k}, p.hRate, p.nRate, p.gKCa, p.gL, ...
        p.yRest(1), Rin, tau, p.rheobase, m.FIF, m.SSF, m.spikesDuring};

    % Shift the plot time axis so that 0 ms marks pulse onset.
    % The voltage and current panels show 50 ms on either side of the
    % pulse. This display window does not affect the spike counts above.
    timeFromOnset = r.t - pre;
    pulseView = [-50, pulse + 50];

    figure('Name', [models{k} ' PIC-free'], 'WindowStyle', 'docked');

    % Membrane voltage
    subplot(3, 1, 1);
    plot(timeFromOnset, r.V, 'k');
    xline(0, ':');
    xline(pulse, ':');
    xlim(pulseView);
    ylim([-100 65]);
    ylabel('Membrane potential (mV)');
    title([models{k} ' | PIC-free baseline'], 'Interpreter', 'none');
    grid on;

    % Instantaneous firing rate. Each point is placed halfway between
    % the two spike peaks used to calculate that rate.
    subplot(3, 1, 2);
    pulseSpikes = r.spikes(r.spikes >= pre & r.spikes < pre + pulse);
    if numel(pulseSpikes) >= 2
        intervalMidpoints = (pulseSpikes(1:end-1) + pulseSpikes(2:end)) / 2;
        rateHz = 1000 ./ diff(pulseSpikes);
        plot(intervalMidpoints - pre, rateHz, 'k.-');
    end
    xlim([0 pulse]);
    ylabel('Instantaneous rate (Hz)');
    grid on;

    % Injected current density
    subplot(3, 1, 3);
    plot(timeFromOnset, r.I, 'k');
    xlim(pulseView);
    xlabel('Time from pulse onset (ms)');
    ylabel('Current (\muA/cm^2)');
    grid on;

    exportgraphics(gcf, fullfile(outdir, [models{k} '_PICfree.png']), ...
        'Resolution', 160);
end

% Save the fitted parameters and the corresponding baseline responses.
T = cell2table(rows, 'VariableNames', ...
    {'Model', 'hRate', 'nRate', 'gKCa', 'gL', 'Vrest_mV', ...
     'Rin_MOhm', 'tau_ms', 'OFF_rheobase', 'FIF_Hz', 'SSF_Hz', ...
     'Spikes_during'});

T.FIF_over_SSF = T.FIF_Hz ./ T.SSF_Hz;
writetable(T, fullfile(outdir, 'PICfree_baseline_summary.csv'));

%% Pulse comparisons and triangular current ramp
% Compare Both OFF, NaP ON, CAN ON, and Both ON for each phenotype.
fprintf('\n');
fprintf('================================================================\n')
fprintf('Compare PIC addition with the same model and no PIC addition.\n');
fprintf('================================================================\n')

compare_PIC(pic, models);

% Compare firing rates on the ascending and descending ramp branches.
plot_ramp_FI(pic, models);

%% Joint NaP and CAN gain sweep
fprintf('================================================================\n')
fprintf('Joint NaP and CAN gain sweep\n');
fprintf('================================================================\n')

% Both conductances are multiplied by the same scale factor.
% Scale 0 gives the PIC-free baseline and scale 1 the nominal condition.
scales = [0 0.25 0.5 0.75 1 1.5 2 4 6 8 10];
nScales = numel(scales);
sweepRows = cell(nModels * nScales, 10);

for i = 1:nModels
    % Load the fitted PIC-free baseline for the current phenotype.
    fitFile = fullfile(root, 'calibration', [models{i} '.mat']);
    fit = load(fitFile, 'p');
    base = fit.p;

    % Use the PIC-free rheobase for every gain tested in this phenotype.
    % This keeps the injected pulse fixed while the conductances change.
    pulseCurrent = 3 * base.rheobase;
    segments = [0,            pre;
                pulseCurrent, pulse;
                0,            post];

    for j = 1:nScales
        scale = scales(j);

        % Build each condition from the same fitted baseline so changes
        % in conductance do not accumulate between simulations.
        testModel = base;
        testModel.gNaP = scale * pic.gNaP;
        testModel.gCAN = scale * pic.gCAN;

        % With PICs enabled, allow 2 s at zero injected current before
        % recording. Spikes during settling are counted separately from
        % those in the 1500 ms prestimulus window.
        settleAtZero = scale > 0;
        [trace, settlingSpikes] = run_protocol(testModel, segments, settleAtZero);
        response = measure_response(trace, pre, pulse, post);

        row = (i - 1) * nScales + j;
        sweepRows(row,:) = {models{i}, scale, testModel.gNaP, testModel.gCAN, ...
            settlingSpikes, response.spikesPre, response.spikesDuring, ...
            response.spikesPost, response.spikesPost500, response.afterdischarge};

        % The final count is a subset of the poststimulus spikes:
        % it includes peaks at least 500 ms after pulse offset.
        fprintf('%s gain %.2f | spikes pre/during/post: %d/%d/%d | post >=500 ms: %d\n', ...
            models{i}, scale, response.spikesPre, response.spikesDuring, ...
            response.spikesPost, response.spikesPost500);
    end

    fprintf('\n');
end

sweepSummary = cell2table(sweepRows, 'VariableNames', ...
    {'Model', 'PIC_gain', 'gNaP', 'gCAN', 'Spikes_settling', ...
     'Spikes_pre', 'Spikes_during', 'Spikes_post', ...
     'Spikes_post_after500ms', 'Afterdischarge_screen'});

writetable(sweepSummary, fullfile(outdir, 'PIC_gain_sweep.csv'));

%% Plot spike counts across PIC gains
% Use the same summary table for the figure and the CSV so each curve
% can be traced directly to its corresponding output column.
figure('Name', 'PIC gain sweep', 'WindowStyle', 'docked');

for i = 1:nModels
    modelData = sweepSummary(strcmp(sweepSummary.Model, models{i}), :);

    subplot(1, nModels, i);
    plot(modelData.PIC_gain, modelData.Spikes_during, 'o-', 'LineWidth', 1.2);
    hold on;
    plot(modelData.PIC_gain, modelData.Spikes_post, 's-', 'LineWidth', 1.2);
    plot(modelData.PIC_gain, modelData.Spikes_pre, 'x-', 'LineWidth', 1.2);

    xlabel('Scale relative to exploratory PIC conductances');
    ylabel('Spike count');
    title(models{i}, 'Interpreter', 'none');
    legend('During pulse', 'After pulse', 'Before pulse', 'Location', 'best');
    grid on;
end

sgtitle('PIC gain sweep (not a bistability test)');
exportgraphics(gcf, fullfile(outdir, 'PIC_gain_sweep.png'), 'Resolution', 160);