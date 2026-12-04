function [env, tEnv, rect] = emg_envelope(x, fs, method, param)
%EMG_ENVELOPE  EMG envelope by moving average (MA) or linear envelope (LE).
%   [env, tEnv, rect] = emg_envelope(x, fs, 'MA', winMs)
%       Moving average of the rectified EMG with a window of winMs
%       milliseconds.  Uses MA.m (for-loop moving average from HW2).  Each
%       output sample is placed at the centre of its window, so tEnv is
%       shifted by (n-1)/2 samples and env lines up with the raw signal.
%
%   [env, tEnv, rect] = emg_envelope(x, fs, 'LE', fc)
%       Linear envelope: rectified EMG through a 4th-order Butterworth
%       low-pass filter with cut-off fc (Hz), applied with filtfilt
%       (zero phase, so no time lag).
%
%   Inputs : x      - raw EMG vector
%            fs     - sampling rate (Hz)
%            method - 'MA' or 'LE'
%            param  - MA window (ms) or LE cut-off (Hz)
%   Outputs: env    - envelope
%            tEnv   - time axis of env (s)
%            rect   - full-wave rectified, detrended EMG (same length as x)
%
%   Written for the course homework (HW3, Problem 3a).

    x    = x(:);
    rect = abs(detrend(x));            % remove offset first, then rectify
    t    = (0:numel(x)-1).' / fs;

    switch upper(method)
        case 'MA'
            n = round(param / 1000 * fs);          % window in samples
            n = max(1, min(n, numel(x)));
            env  = MA(rect, n);
            tEnv = t(1:numel(env)) + (n-1)/2/fs;    % centre of each window
        case 'LE'
            fc = param;
            if fc <= 0 || fc >= fs/2
                error('emg_envelope:cutoff', ...
                      'Cut-off must be between 0 and fs/2 = %g Hz.', fs/2);
            end
            [b, a] = butter(4, fc / (fs/2), 'low');
            env  = filtfilt(b, a, rect);
            tEnv = t;
        otherwise
            error('emg_envelope:method', 'METHOD must be ''MA'' or ''LE''.');
    end
end
