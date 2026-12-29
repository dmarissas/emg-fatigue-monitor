function R = fm_prepare(D, model, mode, P)
%FM_PREPARE  Everything the app shows for one recording, window by window.
%   R = fm_prepare(D, model, mode) takes a recording from FM_LOAD_TRIAL and
%   the struct saved in app/exhaustion_model.mat and computes, for every
%   1 s step (2 s windows, 50% overlap), the fatigue trend and the
%   exhaustion warning, with the same code as the analysis:
%     lib/trial_features.m -> lib/clf_inputs.m (model.setName) ->
%     lib/kmeans_score.m (fresh vs fatigued state) -> 15 s trailing mean ->
%     alarm at 0.5 (latched)
%
%   mode  'heldout' (default for Cerqueira trials): the model trained
%                   without this subject and without this movement type
%                   (model.heldOut{subject, type}), i.e. a new person doing
%                   a new exercise, as in classify_unsupervised_warning.m. Use this for demos.
%         'full'    the model trained on all 13 subjects (members{1}); for
%                   new recordings. On Cerqueira trials it has seen the
%                   data, so its output there is optimistic.
%
%   Every value at window i depends only on the EMG up to the end of
%   window i (plus the first 20 s as the personal baseline), so stepping
%   through R with FM_STEP is the same as computing it live. Zero-phase
%   filtering only touches a few samples at the very end; this was
%   checked against the analysis code.
%
%   R fields (one row per kept window, sensor-flat windows dropped):
%     tc        window centre (s);  ET  end of the recording (s)
%     ready     true once t >= 20 s (baseline done; the warning starts)
%     trend     n x 4 smoothed % of start (NaN before 20 s): target MNF, target MDF, helper
%               MNF (mean of the 3 other muscles), target RMS (as % of start)
%     p, ps     fatigue score d_fresh/(d_fresh+d_fatigued), raw and 15 s
%               trailing mean (NaN before 20 s)
%     alarmIdx, alarmT  first window with ps >= 0.5 (empty if none)
%     lead      ET - alarmT (s), NaN if no alarm; only known after the end
%     emgT, emg, env   filtered target EMG and its envelope for display
%     info      text: subject, trial, exercise, model used

    if nargin < 3 || isempty(mode), mode = 'heldout'; end
    if nargin < 4, P = fm_params(); end

    W = trial_features(D, D.mvc, P, false);   % no extra (v2) features
    k = ~W.flat;
    tc = W.tc(k); n = numel(tc);
    tgt = D.target*ones(n, 1);
    [IN, names] = clf_inputs(W.X(k, :), tgt, tc, ones(n, 1), model.setName, P);
    assert(isequal(names, model.inputNames), 'fm_prepare: inputs do not match the saved model');

    switch mode
        case 'heldout'
            mdl = model.heldOut{D.subject, D.type};
            used = sprintf('held-out model (states found without subject %d and without this exercise)', D.subject);
        case 'full'
            mdl = model.members{1};
            used = 'full model (states found on all 13 subjects; optimistic on Cerqueira trials)';
        otherwise
            error('fm_prepare: mode must be ''heldout'' or ''full''');
    end
    p = kmeans_score(mdl, IN);

    R.tc = tc; R.ET = D.t(end);
    R.ready = tc >= model.minTimeSec;
    R.p = p; R.p(~R.ready) = NaN;
    kv = round(model.clf.voteSec/(model.winSec*(1 - model.overlap)));
    R.ps = nan(n, 1); R.ps(R.ready) = movmean(R.p(R.ready), [kv-1 0]);
    R.alarmIdx = find(R.ps >= model.alarmThreshold, 1);
    R.alarmT = tc(R.alarmIdx);
    if isempty(R.alarmIdx), R.lead = NaN; else, R.lead = R.ET - R.alarmT; end
    R.threshold = model.alarmThreshold; R.horizonSec = model.horizonSec; R.minTimeSec = model.minTimeSec;

    col = @(name) find(strcmp(names, name));
    R.trend = [IN(:, col('T_MNFrel')), IN(:, col('T_MDFrel')), IN(:, col('H_MNFrel')), ...
        100*exp(IN(:, col('T_logRMSrel')))];
    R.trend(~R.ready, :) = NaN;   % the baseline (median of the first 20 s) is only known at 20 s
    R.trendNames = {'target MNF', 'target MDF', 'other muscles MNF', 'target RMS'};

    y = bandfilt(D.emg(:, D.target), D.fs, P.band, P.notch);
    R.emgT = D.t; R.emg = y;
    R.env = emg_envelope(y, D.fs, 'LE', P.app.envFc);
    R.info = sprintf('Subject %d, trial %d: %s, %s arm | %s', D.subject, D.trial, D.typeName, ...
        ternary(D.si == 1, 'right', 'left'), used);
    R.mode = mode;
end

function s = ternary(c, a, b)
    if c, s = a; else, s = b; end
end
