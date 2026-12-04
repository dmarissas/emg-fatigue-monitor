function [tc, mnf, mdf, r] = window_features(y, fs, P)
%WINDOW_FEATURES  MNF, MDF and RMS of a filtered EMG signal in sliding windows.
%   [tc, mnf, mdf, r] = window_features(y, fs, P) cuts the filtered signal y
%   into windows of P.winSec seconds with P.overlap overlap and returns, per
%   window, the centre time tc (s, from the first sample), the mean and
%   median frequency (Hz) of the power spectrum inside P.band, and the RMS.
%
%   The spectrum comes from EMG_SPECTRUM and the frequencies from MEAN_FREQ
%   and MEDIAN_FREQ (HW3 functions), so the project uses the course's own
%   methods.

    y = y(:);
    win = round(P.winSec*fs);
    hop = round(win*(1 - P.overlap));
    n = floor((numel(y) - win)/hop) + 1;
    tc = ((0:n-1)'*hop + win/2)/fs;
    mnf = zeros(n, 1); mdf = mnf; r = mnf;
    for k = 1:n
        seg = y((k-1)*hop + (1:win));
        [f, Pw] = emg_spectrum(seg, fs);
        b = f >= P.band(1) & f <= P.band(2);
        mnf(k) = mean_freq(f(b), Pw(b));
        mdf(k) = median_freq(f(b), Pw(b));
        r(k) = sqrt(mean(seg.^2));
    end
end
