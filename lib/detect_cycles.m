function [tPk, period, periodicity, env, tEnv] = detect_cycles(y, fs, P)
%DETECT_CYCLES  Burst (repetition) times of a dynamic EMG recording.
%   [tPk, period, periodicity] = detect_cycles(y, fs, P) takes the filtered
%   EMG of the trial's target muscle and returns:
%     tPk          time (s, from the first sample) of the envelope peak of
%                  every burst, i.e. one value per movement repetition
%     period       movement period of the trial (s), from the envelope
%                  autocorrelation, limited to P.cyc.periodLim
%     periodicity  height of that autocorrelation peak (0..1). Low values
%                  (< about 0.3) mean the movement was not clearly periodic.
%
%   Steps:
%     1. Envelope: rectified EMG, 4th-order Butterworth low-pass at
%        P.cyc.envLP Hz (zero phase), resampled to P.cyc.envFs Hz.
%     2. Period: highest autocorrelation peak inside P.cyc.periodLim.
%     3. Normalise the envelope by its running median (P.cyc.normSec), so
%        bursts are found the same way when the amplitude grows with fatigue.
%     4. Bursts: peaks at least P.cyc.minDist * period apart with a
%        prominence of at least P.cyc.minProm on the normalised envelope.

    y = y(:);
    [b, a] = butter(4, P.cyc.envLP/(fs/2));
    e = filtfilt(b, a, abs(y));
    efs = P.cyc.envFs;
    tEnv = (0:1/efs:(numel(y)-1)/fs)';
    env = interp1((0:numel(y)-1)'/fs, e, tEnv);

    % period from the autocorrelation of the mean-removed envelope
    lagMax = round(P.cyc.periodLim(2)*efs);
    [r, lags] = xcorr(env - mean(env), lagMax, 'coeff');
    keep = lags >= P.cyc.periodLim(1)*efs;
    r = r(keep); L = lags(keep)/efs;
    [pk, lc] = findpeaks(r, L);
    if isempty(pk)
        period = 4; periodicity = 0;            % fall back to the metronome cycle
    else
        [periodicity, i] = max(pk); period = lc(i);
    end

    % bursts on the normalised envelope
    en = env ./ max(movmedian(env, round(P.cyc.normSec*efs)), eps);
    [~, tPk] = findpeaks(en, tEnv, 'MinPeakDistance', P.cyc.minDist*period, ...
                         'MinPeakProminence', P.cyc.minProm);
    tPk = tPk(:);
end
