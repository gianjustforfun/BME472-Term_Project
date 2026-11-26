% MAIN_FITTING Calibrate the PIC-free SOL-like motoneuron.
clear; clc;
root = fileparts(fileparts(mfilename('fullpath')));
addpath(root);
model = 'SOL_like';

%% Independent starts for [hRate, nRate, gKCa] and calibration targets
% Diverse initial guesses, including the region of the previous fit.
starts = [0.35 0.30 0.40;
          0.65 1.80 1.00;
          0.85 0.70 0.65;
          1.20 1.40 0.58;
          1.70 0.40 1.40;
          2.50 3.00 0.30;
          4.00 0.80 1.80;
          8.00 8.00 2.50];
target.V = -70.3;
target.tau = 8.9;
target.Rin = 95.4;
target.FIF = 45.9;
target.SSF = 31.9;
target.ratio = target.FIF/target.SSF;

% Convergence settings, not physiological parameter limits.
% Multi-start costs more simulations than the original two-start fitting.
options = optimset('Display','off', ...
    'MaxFunEvals',220,'MaxIter',150, ...
    'TolX',1e-5,'TolFun',1e-6);

nStarts = size(starts,1);
allTheta = NaN(nStarts,3);
allLoss = Inf(nStarts,1);
allFIF = NaN(nStarts,1);
allSSF = NaN(nStarts,1);
exitFlags = NaN(nStarts,1);
funcCounts = NaN(nStarts,1);

bestLoss = Inf;
best = [];
bestTheta = [];
bestIdx = NaN;

for k = 1:nStarts
    fprintf('\n%s: start %d/%d | initial theta=[%.4g %.4g %.4g]\n', ...
        model,k,nStarts,starts(k,:));

    % Optimize the LOG of each parameter. exp(u) is strictly positive.
    u0 = log(starts(k,:));
    [u,~,exitFlags(k),output] = fminsearch( ...
        @(u) objective(u,target),u0,options);

    theta = exp(u);
    % Re-evaluate the final point to record its measurements alongside the loss.
    [loss,candidate] = objective(u,target);
    allTheta(k,:) = theta;
    allLoss(k) = loss;
    funcCounts(k) = output.funcCount;

    if isempty(candidate)
        fprintf('  Invalid candidate | exitflag=%d | evaluations=%d\n', ...
            exitFlags(k),funcCounts(k));
        continue;
    end

    allFIF(k) = candidate.fif;
    allSSF(k) = candidate.ssf;
    fprintf('  Loss %.7g | FIF %.2f Hz | SSF %.2f Hz | ', ...
        loss,candidate.fif,candidate.ssf);
    fprintf('exitflag %d | evaluations %d\n', ...
        exitFlags(k),funcCounts(k));

    if loss < bestLoss
        bestLoss = loss;
        best = candidate;
        bestTheta = theta;
        bestIdx = k;
    end
end

if isempty(best)
    error('No valid PIC-free fit found for %s. Inspect initial guesses and model simulations.',model);
end

p = best.p;
p.rheobase = best.rh;

% Keep all previously used result fields for compatibility with main_fitting.m.
% Add diagnostics so different local optima can be compared later.
result = struct('p',p,'bestTheta',bestTheta,'bestLoss',bestLoss, ...
    'bestIdx',bestIdx,'allTheta',allTheta,'allLoss',allLoss, ...
    'exitFlags',exitFlags,'target',target,'info',best, ...
    'starts',starts,'allFIF',allFIF,'allSSF',allSSF, ...
    'funcCounts',funcCounts);

fprintf('\n=== BEST %s PIC-FREE FIT (start %d/%d) ===\n', ...
    model,bestIdx,nStarts);
fprintf('hRate %.8g | nRate %.8g | gKCa %.8g mS/cm^2\n',bestTheta);
fprintf('Loss %.8g | exitflag %d\n',bestLoss,exitFlags(bestIdx));
fprintf('gL %.7g | EL %.4f mV | effective area %.8g cm^2\n', ...
    p.gL,p.EL,p.area);
fprintf('Vrest %.2f mV | Rin %.2f MOhm | tau %.3f ms\n', ...
    p.yRest(1),best.Rin,best.tau);
fprintf('FIF %.2f Hz (target %.2f) | SSF %.2f Hz (target %.2f)\n', ...
    best.fif,target.FIF,best.ssf,target.SSF);
fprintf('FIF/SSF %.3f | spikes %d | pre/post %d/%d\n', ...
    best.ratio,best.nSpikes,best.nPre,best.nPost);

if exitFlags(bestIdx) ~= 1
    warning('Best candidate did not meet fminsearch convergence criteria.');
end

%% Save the selected fit and diagnostics
calibrationDir = fullfile(root, 'calibration');
if ~exist(calibrationDir, 'dir')
    mkdir(calibrationDir);
end
fitFile = fullfile(calibrationDir, [model '.mat']);
save(fitFile, 'p', 'result');
fprintf('Saved calibration to %s\n', fitFile);

function [loss,info] = objective(u,target)
% Squared logarithmic errors in first and last interspike frequencies.
% No hand-chosen parameter bounds or parameter-regularization penalties.
loss = 1e6;
info = [];

if any(~isfinite(u))
    return;
end

theta = exp(u);
if any(~isfinite(theta)) || any(theta <= 0)
    return;
end

try
    p = make_params(theta,target.V,1/target.tau);

    % Calibrate leak conductance using the membrane time constant.
    for j = 1:3
        [tau,~] = passive_response(p);
        if ~isfinite(tau) || tau <= 0
            return;
        end
        % Adjust leak using the difference between target and measured inverse tau.
        gL = p.gL + p.C*(1/target.tau - 1/tau);
        if ~isfinite(gL) || gL <= 0
            return;
        end
        p = make_params(theta,target.V,gL);
    end

    [tau,dV] = passive_response(p);
    if ~isfinite(tau) || tau <= 0 || ~isfinite(dV) || dV == 0
        return;
    end

    % Effective electrical area derived from experimental input resistance.
    % Current density times area gives uA; multiply by 1000 to obtain nA.
    p.area = abs(dV)/(0.05*1000*target.Rin);
    if ~isfinite(p.area) || p.area <= 0 || ~isfinite(p.EL)
        return;
    end
    Rin = abs(dV)/(0.05*1000*p.area);

    rh = find_rheobase(p);
    if ~isfinite(rh) || rh <= 0
        return;
    end

    % Keep the pulse at three times this candidate's own 500 ms spike threshold.
    pre = 1500;
    pulse = 500;
    post = 1800;
    r = run_protocol(p,[0 pre; 3*rh pulse; 0 post],false);
    sp = r.spikes(r.spikes >= pre & r.spikes < pre+pulse);
    nPre = sum(r.spikes < pre);
    nPost = sum(r.spikes >= pre+pulse);

    % Require two complete intervals and a silent prestimulus window.
    % Poststimulus peaks are recorded separately and do not enter the loss.
    if numel(sp) < 3 || nPre > 0
        return;
    end

    rates = 1000./diff(sp);
    if any(~isfinite(rates)) || any(rates <= 0)
        return;
    end
    fif = rates(1);
    ssf = rates(end);

    % Equal relative deviations above and below target on the log scale
    % contribute equally when the frequency ratios are reciprocals.
    loss = log(fif/target.FIF)^2 + log(ssf/target.SSF)^2;
    if ~isfinite(loss)
        loss = 1e6;
        return;
    end

    info = struct('p',p,'tau',tau,'Rin',Rin,'rh',rh, ...
        'fif',fif,'ssf',ssf,'ratio',fif/ssf, ...
        'nSpikes',numel(sp),'nPre',nPre,'nPost',nPost);
catch
    % Some guesses cannot be integrated. They receive a large loss.
    % Other starting points can still yield valid solutions.
end
end

function p = make_params(theta,Vtarget,gL)
% Build a PIC-free candidate at the target resting voltage.
p.C=1; p.gNaF=120; p.gCaL=0.01; p.gKdr=100;
p.ENa=55; p.ECa=80; p.ECAN=0;
p.EK=26.54*log(4/140);
p.Kd=0.2e-3; p.KCAN=0.74e-3;
p.alphaCa=5e-6; p.tauCa=250;

% Fit with NaP and CAN switched off.
p.gNaP=0;
p.gCAN=0;

p.Vtarget=Vtarget;
p.hRate=theta(1); p.nRate=theta(2); p.gKCa=theta(3);
p.gL=gL; p.area=NaN; p.rheobase=NaN;

% Construct zero-current equilibrium of the PIC-free model.
V=Vtarget;
mCa=1/(1+exp(-(V+27.5)/5.7));
hCa=1/(1+exp((V+52.4)/5.2));
hNa=1/(1+exp((V+55)/7));
mK=1/(1+exp(-(V+28)/15));
% From dCa/dt = 0, calcium influx balances removal at the target voltage.
Ca=p.tauCa*p.alphaCa*p.gCaL*mCa*hCa*(p.ECa-V);
mNaF=1/(1+exp(-(V+35)/7.8));

Iother=p.gNaF*mNaF^3*hNa*(V-p.ENa) ...
    +p.gKdr*mK^4*(V-p.EK) ...
    +p.gCaL*mCa*hCa*(V-p.ECa) ...
    +p.gKCa*Ca/(Ca+p.Kd)*(V-p.EK);
% Choose the leak reversal so leak cancels all other currents at Vtarget.
p.EL=V+Iother/p.gL;
p.yRest=[V;Ca;mCa;hCa;hNa;mK];
end

function rh = find_rheobase(p)
% FIND_RHEOBASE 500-ms one-spike threshold, in uA/cm^2.
lo=0; hi=1;
% Double the test current until at least one spike appears.
for k=1:9
    r=run_protocol(p,[hi 500],false);
    if ~isempty(r.spikes), break; end
    hi=2*hi;
end
if isempty(r.spikes)
    error('No spike detected up to the tested upper rheobase current.');
end
% Bisect the bracket and return its spiking upper endpoint.
for k=1:11
    mid=(lo+hi)/2;
    r=run_protocol(p,[mid 500],false);
    if isempty(r.spikes), lo=mid; else, hi=mid; end
end
rh=hi;
end
