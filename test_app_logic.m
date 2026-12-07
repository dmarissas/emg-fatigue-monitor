% test_app_logic.m  (Step 4)
% Headless checks of the EMG Fatigue Monitor logic (app/fm_*.m) without the
% App Designer window. Stops with an error at the first failed check.
%   A  The app reproduces the analysis: on six trials (all six movement
%      types, right and left arm, one trial with a flat-sensor window) the
%      'heldout' mode gives the same smoothed fatigue score and the same
%      alarm lead as the final test (results/final_warning.mat).
%   B  Live = offline: preparing only the first 60% of a recording gives the
%      same values for every window that ends at least 3 s before the cut.
%   C  fm_step uses windows 1..i only and its status follows the rules
%      (baseline before 20 s, alarm latched from the first ps >= 0.5).
%   D  'full' mode runs and differs from 'heldout' (it has seen the data).
% Output: results/test_app_logic.txt

here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, 'app'));
P = fm_params();
L = load(P.app.modelFile); model = L.model;
FW = load(fullfile(P.resDir, 'final_warning.mat'), 'RES', 'key', 't', 'trials');
RES = FW.RES(1);
fid = fopen(fullfile(P.resDir, 'test_app_logic.txt'), 'w');
out = @(varargin) [fprintf(varargin{:}), fprintf(fid, varargin{:})];
out('test_app_logic  %s\n', char(datetime('now', 'Format', 'yyyy-MM-dd HH:mm')));

%% A: same numbers as the final test
cases = [1 1; 4 4; 13 5; 7 8; 9 9; 12 12];   % subject, trial (types 1..6; S13 T5 has a flat window)
for c = 1:size(cases, 1)
    s = cases(c, 1); tr = cases(c, 2); kk = s*100 + tr;
    assert(any(FW.trials == kk), 'S%d T%d is not in the main set', s, tr);
    D = fm_load_trial(s, tr, P);
    R = fm_prepare(D, model, 'heldout', P);
    r = FW.key == kk; tRef = FW.t(r); psRef = RES.PS(r, 1);
    tApp = R.tc(R.ready); psApp = R.ps(R.ready);
    [ok, loc] = ismember(round(tRef, 6), round(tApp, 6));
    assert(all(ok), 'S%d T%d: %d analysis windows missing in the app', s, tr, nnz(~ok));
    d = max(abs(psApp(loc) - psRef));
    assert(d < 1e-9, 'S%d T%d: smoothed score differs from the final test by %.2g', s, tr, d);
    leadRef = RES.lead(FW.trials == kk, 1);
    assert(isequaln(round(R.lead, 6), round(leadRef, 6)), 'S%d T%d: lead %.1f vs final test %.1f', s, tr, R.lead, leadRef);
    out('A  S%-2d T%-2d %-34s %s arm: %4d windows (%d extra in app), max |d score| = %.1e, lead %s s  OK\n', ...
        s, tr, D.typeName, D.side, numel(tRef), numel(tApp) - numel(tRef), d, num2str(R.lead, '%.0f'));
end

%% B: live = offline (truncated recording)
D = fm_load_trial(9, 9, P);
Rf = fm_prepare(D, model, 'heldout', P);
cut = round(0.6*numel(D.t)); Dc = D; Dc.t = D.t(1:cut); Dc.emg = D.emg(1:cut, :);
Rc = fm_prepare(Dc, model, 'heldout', P);
w = find(Rc.tc + P.winSec/2 <= Dc.t(end) - 3 & Rc.ready);
assert(isequal(Rc.tc(w), Rf.tc(w)), 'B: window times differ');
dP = max(abs(Rc.ps(w) - Rf.ps(w))); dT = max(abs(Rc.trend(w, :) - Rf.trend(w, :)), [], 'all');
assert(dP < 1e-6 && dT < 1e-6, 'B: truncated recording changes earlier windows (dP %.2g, dTrend %.2g)', dP, dT);
out('B  S9 T9 cut at %.0f of %.0f s: %d earlier windows, max |dP| = %.1e, max |dTrend| = %.1e  OK\n', ...
    Dc.t(end), D.t(end), numel(w), dP, dT);

%% C: fm_step
n = numel(Rf.tc); i20 = find(Rf.ready, 1);
for i = [1, i20 - 1, i20, round(n/2), n]
    S = fm_step(Rf, i, P);
    assert(numel(S.tc) == i && size(S.trend, 1) == i && numel(S.ps) == i, 'C: fm_step uses more than windows 1..%d', i);
    assert(all(S.emgT <= S.t + 1e-9) && all(S.emgT >= S.t - P.app.emgShowSec - 1e-9), 'C: EMG panel outside its window');
    if i < i20
        assert(strcmp(S.status, 'baseline') && isnan(S.pNow), 'C: window %d should be baseline', i);
    else
        assert(strcmp(S.status, ternary(~isempty(Rf.alarmIdx) && i >= Rf.alarmIdx, 'warning', 'ok')), 'C: status at %d', i);
    end
    assert(S.done == (i == n), 'C: done flag');
end
if ~isempty(Rf.alarmIdx)   % latched: once on, every later window is 'warning'
    st = arrayfun(@(i) string(fm_step(Rf, i, P).status), Rf.alarmIdx:n);
    assert(all(st == "warning"), 'C: alarm not latched');
end
S = fm_step(Rf, n, P);
out('C  fm_step: baseline until %.0f s, alarm %s, last message: "%s"  OK\n', Rf.tc(i20), ...
    ternary(isempty(Rf.alarmIdx), 'none', sprintf('at %.0f s', Rf.alarmT)), S.message);

%% D: full model
Rfull = fm_prepare(D, model, 'full', P);
assert(isequal(Rfull.tc, Rf.tc) && any(abs(Rfull.ps(Rf.ready) - Rf.ps(Rf.ready)) > 1e-6), 'D: full mode');
out('D  full model runs; mean score full %.3f vs held-out %.3f  OK\n', mean(Rfull.ps, 'omitnan'), mean(Rf.ps, 'omitnan'));
out('All app logic checks passed.\n');
fclose(fid);

function s = ternary(c, a, b)
    if c, s = a; else, s = b; end
end
