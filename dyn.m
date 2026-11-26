function dx = dyn(~, x, p, Iapp)
% DYN Compute the derivatives of the six-state motoneuron model.
% Adapted from Molkov (2025).
%
% The ODE solver supplies the current state x. The first input is time,
% which is unused because Iapp is supplied directly for each protocol segment.
%
% Inputs
%   x     State vector [V; Ca; mCa; hCa; hNa; mK].
%   p     Model parameters for the selected motoneuron and PIC condition.
%   Iapp  Applied current density (uA/cm^2). Positive current depolarizes V.
%
% Output
%   dx    Column vector of time derivatives in the same order as x.
%
% Time is in ms, voltage in mV, and intracellular calcium in mM.
% Conductances are in mS/cm^2 and membrane capacitance is in uF/cm^2.

%% 1. Read the current state
V   = x(1);   % Membrane potential (mV)
Ca  = x(2);   % Intracellular calcium concentration (mM)
mCa = x(3);   % L-type calcium channel activation
hCa = x(4);   % L-type calcium channel inactivation
hNa = x(5);   % Fast sodium channel inactivation
mK  = x(6);   % Delayed-rectifier potassium channel activation

%% 2. Compute instantaneous sodium activation
% Both sodium activation gates are assumed to equilibrate immediately
% at the current voltage. They can therefore be calculated directly from V.
% Fast sodium inactivation (hNa) evolves over time and is a separate state.
mNaF = 1 / (1 + exp(-(V + 35) / 7.8));
mNaP = 1 / (1 + exp(-(V + 53) / 3));

%% 3. Compute ionic current densities (uA/cm^2)
% Each current equals its open conductance times its driving force (V - E).
% Under this convention, outward current is positive and inward current
% is negative. Setting gNaP or gCAN to zero switches off that current.

% Voltage-gated currents
INaF = p.gNaF * mNaF^3 * hNa * (V - p.ENa);   % Fast sodium
INaP = p.gNaP * mNaP         * (V - p.ENa);   % Persistent sodium
IKdr = p.gKdr * mK^4         * (V - p.EK);    % Delayed-rectifier potassium
ICa  = p.gCaL * mCa * hCa    * (V - p.ECa);   % L-type calcium

% Calcium-activated currents. The fraction Ca/(Ca + K) rises from zero
% toward one and reaches half activation at Ca = K. Each channel has
% its own calcium sensitivity and reversal potential.
IKCa = p.gKCa * Ca / (Ca + p.Kd)   * (V - p.EK);     % Potassium
ICAN = p.gCAN * Ca / (Ca + p.KCAN) * (V - p.ECAN);   % Nonselective cation

% Passive leak current
IL = p.gL * (V - p.EL);

%% 4. Update membrane voltage and intracellular calcium
% The membrane capacitance converts net current density into dV/dt.
% Subtracting a negative (inward) ionic current depolarizes the membrane.
dV = (Iapp - INaF - INaP - IKdr - ICa - IKCa - ICAN - IL) / p.C;

% Inward ICa is negative, so -alphaCa*ICa increases intracellular Ca.
% The second term removes Ca with time constant tauCa. In this model,
% ICa supplies the calcium that activates both IKCa and ICAN.
dCa = -p.alphaCa * ICa - Ca / p.tauCa;

%% 5. Compute the targets and time constants of the dynamic gates
% The suffix Inf denotes the value a gate approaches if V is held fixed.
% These targets are recalculated at each evaluation as V changes.
mCaInf = 1 / (1 + exp(-(V + 27.5) / 5.7));
hCaInf = 1 / (1 + exp( (V + 52.4) / 5.2));
hNaInf = 1 / (1 + exp( (V + 55)   / 7));
mKInf  = 1 / (1 + exp(-(V + 28)   / 15));

% Voltage-dependent time constants (ms) for fast sodium inactivation
% and delayed-rectifier potassium activation.
tauNa = 30 / (exp((V + 50) / 15) + exp(-(V + 50) / 16));
tauK  =  7 / (exp((V + 40) / 40) + exp(-(V + 40) / 50));

%% 6. Return the six derivatives in state-vector order
% Each dynamic gate follows first-order kinetics toward its target.
% Calcium activation and inactivation have fixed time constants of
% 0.5 and 18 ms, respectively. hRate and nRate scale the other two
% gate speeds: a larger multiplier gives a faster response to voltage.
dx = [dV; ...
    dCa; ...
    (mCaInf - mCa) / 0.5; ...
    (hCaInf - hCa) / 18; ...
    p.hRate * (hNaInf - hNa) / tauNa; ...
    p.nRate * (mKInf - mK) / tauK];
end