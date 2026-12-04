function y = bandfilt(x, fs, band, notch)
%BANDFILT  Zero-phase EMG filter: band-pass plus mains band-stop.
%   y = bandfilt(x, fs, band, notch) applies a 4th-order Butterworth
%   band-pass (band = [low high] Hz) and a 2nd-order Butterworth band-stop
%   (notch = [low high] Hz), both with filtfilt so the signal is not shifted
%   in time.

    [b, a]   = butter(4, band/(fs/2), 'bandpass');
    [bn, an] = butter(2, notch/(fs/2), 'stop');
    y = filtfilt(bn, an, filtfilt(b, a, x(:)));
end
