function [r, settlingSpikes] = run_protocol(p, segments, settleAtZero)
% RUN_PROTOCOL Simulate the motoneuron response to a current protocol.
%
% Inputs
%   p             Model parameters and initial state p.yRest.
%   segments      One row per stimulus segment, in chronological order.
%                 For a constant-current protocol, each row contains
%                     [current, duration]
%                 For a ramp protocol, each row contains
%                     [startCurrent, duration, endCurrent]
%                 A row with equal start and end currents gives a constant
%                 segment within a ramp protocol.
%                 Currents are in uA/cm^2 and durations are in ms.
%   settleAtZero  If true, simulate 2000 ms at zero injected current
%                 before starting the protocol. If false, start directly
%                 from p.yRest.
%
% Outputs
%   r               Recorded protocol with time (r.t), voltage (r.V),
%                   all six states (r.y), injected current (r.I), and
%                   spike peak times (r.spikes).
%   settlingSpikes  Number of spikes during the optional settling period.
%                   This count is zero when settling is skipped.
%
% Example: a 500 ms pulse preceded and followed by zero injected current.
%   segments = [0 1500; pulseCurrent 500; 0 1800];

%% Prepare the initial state
% Enabling PICs changes the model currents, so the resting state obtained
% from the PIC-free fit may no longer be an equilibrium. When requested,
% let the model evolve for 2 s with the new conductances and Iapp = 0.
settlingSpikes = 0;

if settleAtZero
    rest = integrate_segments(p, [0 2000]);

    % Carry the final voltage, calcium concentration, and all four gates
    % into the protocol. Count any spikes during preparation separately.
    p.yRest = rest.y(end,:)';
    settlingSpikes = numel(rest.spikes);
end

%% Run the recorded protocol
% Time starts at zero at the beginning of the first requested segment.
% For [0 pre; I pulse; 0 post], the pulse therefore begins at t = pre.
r = integrate_segments(p, segments);
end


function r = integrate_segments(p, segments)
% INTEGRATE_SEGMENTS Solve the model one current segment at a time.
% Each segment starts from the final state of the preceding segment.
% This preserves the voltage, calcium, and gate history across changes
% in injected current, including the turning point of a triangular ramp.

%% Initialize the solver and the first sample
% MaxStep is in ms. It limits the largest internal step ode15s can take
% while following a spike. The solver can take smaller steps as needed.
opts = odeset('RelTol', 1e-8, 'AbsTol', 1e-10, 'MaxStep', 0.1);

t = 0;
y = p.yRest';        % One row per time point, one column per state
I = segments(1,1);   % Injected current at the start of the protocol

%% Integrate each segment
for k = 1:size(segments,1)
    current   = segments(k,1);
    duration  = segments(k,2);
    startTime = t(end);
    stopTime  = startTime + duration;

    % With two columns, the current stays constant throughout the segment.
    % A third column gives the final current and defines a linear ramp.
    slope = 0;
    if size(segments,2) == 3
        slope = (segments(k,3) - current) / duration;
    end

    % rhs supplies dyn with the injected current at the solver's time.
    % On a ramp, time - startTime is the elapsed time within this segment.
    if slope == 0
        rhs = @(time, state) dyn(time, state, p, current);
    else
        rhs = @(time, state) dyn(time, state, p, ...
            current + slope * (time - startTime));
    end

    % ode15s expects the initial state as a column vector. The last row
    % of y contains the most recent values of all six state variables.
    [tk, yk] = ode15s(rhs, [startTime, stopTime], y(end,:)', opts);

    if tk(end) < stopTime
        error('Integration stopped before the end of segment %d.', k);
    end

    % tk(1) is the boundary time already stored in t. Append samples
    % from index 2 onward so each time point appears only once.
    t = [t; tk(2:end)];
    y = [y; yk(2:end,:)];
    I = [I; current + slope * (tk(2:end) - startTime)];
end

%% Detect spike peaks and return the trace
% Voltage is the first state returned by dyn. Passing t to findpeaks
% gives peak times in ms, which the caller can assign to the pre-pulse,
% pulse, and post-pulse windows. Requires the Signal Processing Toolbox.
V = y(:,1);
if any(V > 0)
    [~, spikeTimes] = findpeaks(V, t, 'MinPeakHeight', 0);
else
    spikeTimes = [];
end

r.t      = t;
r.V      = V;
r.y      = y;
r.I      = I;
r.spikes = spikeTimes;
end