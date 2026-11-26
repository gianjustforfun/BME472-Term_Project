function [tau, dV] = passive_response(p)
% PASSIVE_RESPONSE Measure the response to a small hyperpolarizing step.
% tau is the time constant in ms. dV is the signed voltage change in mV.
% Start directly from the fitted resting state (settleAtZero = false).
r = run_protocol(p, [-0.05 300], false);

% Use the voltage at the end of the 300 ms step as the steady-state estimate.
Vrest = p.yRest(1);
dV = r.V(end) - Vrest;

% For an exponential response, one time constant corresponds to 63.2%
% of the final change. Hyperpolarization makes dV negative, so look for
% the first sample at or below the target voltage.
level = Vrest + (1 - exp(-1)) * dV;
i = find(r.V <= level, 1, 'first');

% Interpolate between the samples bracketing the crossing. The current
% starts at t = 0, so the crossing time is also the elapsed time in ms.
fraction = (level - r.V(i-1)) / (r.V(i) - r.V(i-1));
tau = r.t(i-1) + fraction * (r.t(i) - r.t(i-1));
end
