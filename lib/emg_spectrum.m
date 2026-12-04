function [f, P] = emg_spectrum(x, fs)
%EMG_SPECTRUM  Single-sided power spectrum of an EMG segment.
%   [f, P] = emg_spectrum(x, fs) removes the linear trend, applies a Hann
%   window, and returns the single-sided power spectrum P = |X(f)|^2
%   (scaled as a periodogram, units^2/Hz) on f = 0 ... fs/2.
%
%   P is a POWER spectrum, which is what MEAN_FREQ and MEDIAN_FREQ need.
%   Written for the course homework (HW3, Problems 2 and 3b).

    x = detrend(x(:));                 % remove offset and linear drift
    N = numel(x);
    w = hann(N, 'periodic');
    X = fft(x .* w);

    nHalf = floor(N/2) + 1;            % bins 0 ... fs/2
    P = abs(X(1:nHalf)).^2 / (fs * sum(w.^2));
    P(2:end-1+mod(N,2)) = 2 * P(2:end-1+mod(N,2));   % fold negative freqs
    f = (0:nHalf-1).' * fs / N;
end
