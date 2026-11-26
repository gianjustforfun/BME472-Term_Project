function m = measure_response(r, pre, pulse, post)
% MEASURE_RESPONSE Summarize the response to a single current pulse.
%
% Inputs
%   r      Recorded trace from run_protocol. The fields used here are
%          time r.t (ms), membrane voltage r.V (mV), and spike peak
%          times r.spikes (ms). Any optional settling period is excluded.
%   pre    Duration before pulse onset (ms).
%   pulse  Duration of the current pulse (ms).
%   post   Duration of the recording after pulse offset (ms).
%
% Output
%   m      Structure containing firing rates, spike counts, spike timing,
%          mean membrane voltages, and the afterdischarge screening flag.

%% 1. Assign spike peaks to the stimulus windows
% All times are measured from the start of the recorded protocol.
% A peak exactly at pulse onset belongs to the pulse. A peak exactly
% at pulse offset belongs to the poststimulus period.
spikeTimes = r.spikes;
onset  = pre;
offset = pre + pulse;

duringSpikes = spikeTimes(spikeTimes >= onset & spikeTimes < offset);
postSpikes   = spikeTimes(spikeTimes >= offset);

%% 2. Measure firing-rate adaptation during the pulse
% diff gives the intervals between consecutive spike peaks in ms.
% Dividing 1000 by each interval gives the instantaneous rate in Hz.
% Both peaks must fall within the pulse for the interval to be included.
rates = 1000 ./ diff(duringSpikes);

% At least two peaks are needed to calculate one firing rate.
% With fewer peaks, the frequencies and their ratio are undefined.
m.FIF   = NaN;
m.SSF   = NaN;
m.ratio = NaN;

if ~isempty(rates)
    m.FIF   = rates(1);       % Rate from the first complete interval (Hz)
    m.SSF   = rates(end);     % Rate from the last complete interval (Hz)
    m.ratio = m.FIF / m.SSF;  % Above 1 when firing ends slower than it began
end

%% 3. Count spikes before, during, and after the pulse
m.spikesPre    = sum(spikeTimes < onset);
m.spikesDuring = numel(duringSpikes);
m.spikesPost   = numel(postSpikes);

% These are cumulative counts from each cutoff to the end of recording.
% A peak 600 ms after offset contributes to both counts.
m.spikesPost100 = sum(postSpikes >= offset + 100);
m.spikesPost500 = sum(postSpikes >= offset + 500);

% Count peaks in the final 100 ms while the pulse is still on.
m.spikesLast100 = sum(duringSpikes >= offset - 100);

%% 4. Report the timing of the last peak in each active window
% During-pulse timing is relative to onset. Poststimulus timing is
% relative to offset, so lastPostMs can be read directly from the raster.
% NaN means that no peak was detected in that window.
m.lastDuringMs = NaN;
if ~isempty(duringSpikes)
    m.lastDuringMs = duringSpikes(end) - onset;
end

m.lastPostMs = NaN;
if ~isempty(postSpikes)
    m.lastPostMs = postSpikes(end) - offset;
end

%% 5. Compare mean voltage before the pulse and late in recovery
% Each window covers the final 500 ms of its respective period.
recordingEnd = offset + post;
windows = [onset - 500,        onset;          % Before pulse onset
    recordingEnd - 500, recordingEnd];  % At the end of recovery

meanVoltage = zeros(2, 1);
for k = 1:2
    first = windows(k, 1);
    last  = windows(k, 2);

    % Include the exact window boundaries, even when they fall between
    % solver samples. Keep the original voltage samples in between.
    inside = r.t > first & r.t < last;
    tWindow = [first; r.t(inside); last];
    vWindow = interp1(r.t, r.V, tWindow);

    % ode15s uses variable time steps, so average voltage over time.
    meanVoltage(k) = trapz(tWindow, vWindow) / (last - first);
end

m.restPre       = meanVoltage(1);
m.restLatePost  = meanVoltage(2);
m.voltageChange = m.restLatePost - m.restPre;   % mV

%% 6. Screen for prolonged poststimulus firing
% Flag a response when all three conditions hold:
%   1. No peak occurred in the recorded prestimulus window.
%   2. At least three peaks occurred after pulse offset.
%   3. At least one of those peaks occurred 500 ms or more after offset.
m.afterdischarge = (m.spikesPre == 0 && ...
                    m.spikesPost >= 3 && ...
                    m.spikesPost500 >= 1);
end
