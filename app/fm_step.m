function S = fm_step(R, i, P)
%FM_STEP  What the app shows at window i of a prepared recording.
%   S = fm_step(R, i) uses only windows 1..i of R (from FM_PREPARE) and
%   returns the values for the three panels plus the status line:
%     S.t            current time (end of window i, s)
%     S.emgT, S.emg, S.env   last P.app.emgShowSec seconds of target EMG
%     S.tc, S.trend  trend so far (windows 1..i), % of start
%     S.ps           smoothed warning score (model output for "ends within 60 s") so far
%     S.pNow         current smoothed P (NaN during the baseline)
%     S.alarm        true from the first window with ps >= threshold on
%     S.status       'baseline' | 'ok' | 'warning'
%     S.message      text for the status lamp
%     S.done         true at the last window (then S.message adds the lead)
%   The app calls this from a timer, one window per tick.

    if nargin < 3, P = fm_params(); end
    n = numel(R.tc); i = max(1, min(i, n));
    S.i = i; S.t = R.tc(i) + P.winSec/2;
    e = R.emgT >= S.t - P.app.emgShowSec & R.emgT <= S.t;
    S.emgT = R.emgT(e); S.emg = R.emg(e); S.env = R.env(e);
    S.tc = R.tc(1:i); S.trend = R.trend(1:i, :); S.ps = R.ps(1:i);
    S.pNow = R.ps(i);
    S.alarm = ~isempty(R.alarmIdx) && R.alarmIdx <= i;
    if ~R.ready(i)
        S.status = 'baseline';
        S.message = sprintf('Measuring personal baseline (%.0f of %d s)', S.t, R.minTimeSec);
    elseif S.alarm
        S.status = 'warning';
        % the score ranks windows (balanced class weights); it is not a calibrated probability.
        % The alarm fires a median of about 2 minutes before the end (Step N6b), hence 'few minutes'.
        S.message = sprintf('WARNING: exhaustion likely within the next few minutes (warning score %.2f, alarm since %.0f s)', ...
            S.pNow, R.alarmT);
    else
        S.status = 'ok';
        S.message = sprintf('OK: warning score %.2f (alarm at %.2f)', S.pNow, R.threshold);
    end
    S.done = i == n;
    if S.done
        if isnan(R.lead)
            S.message = sprintf('%s | Recording ended at %.0f s: no alarm (missed)', S.message, R.ET);
        else
            S.message = sprintf('%s | Recording ended at %.0f s: alarm came %.0f s before the end', ...
                S.message, R.ET, R.lead);
        end
    end
end
