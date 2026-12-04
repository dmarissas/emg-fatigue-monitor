function F = window_features2(y, fs, P)
%WINDOW_FEATURES2  Extra fatigue features of a filtered EMG signal, per window.
%   F = window_features2(y, fs, P) uses the same windows as WINDOW_FEATURES
%   (P.winSec long, P.overlap overlap) and returns an n x 7 matrix, columns
%   in the order of P.feat2Names:
%
%     MNFw   mean frequency (Hz) of a Welch spectrum: the 2 s window is split
%            into 0.5 s Hann segments with 50% overlap and their spectra are
%            averaged. This is less noisy than one periodogram of the whole
%            window, at a coarser resolution (2 Hz instead of 0.5 Hz).
%     MDFw   median frequency (Hz) of the same Welch spectrum
%     FI5    Dimitrov spectral fatigue index FInsm5 = M(-1) / M(5), with
%            M(k) = sum f^k P(f) over P.band. Rises with fatigue, and is
%            reported to be more sensitive than MNF (Dimitrov et al., 2006).
%     BR     band power ratio: power 20-46 Hz / power 100-450 Hz (rises with fatigue)
%     SpEnt  spectral entropy of the Welch spectrum in P.band, 0..1
%     WL     waveform length per second: sum |x(k+1) - x(k)| * fs / N
%            (grows with amplitude and frequency)
%     ZC     zero crossings per second (falls when the signal slows down)

    y = y(:);
    win = round(P.winSec*fs);
    hop = round(win*(1 - P.overlap));
    n = floor((numel(y) - win)/hop) + 1;
    L = round(P.welchSec*fs);
    w = hann(L, 'periodic');
    F = zeros(n, 7);
    for k = 1:n
        seg = y((k-1)*hop + (1:win));
        [Pw, f] = pwelch(seg, w, floor(L/2), L, fs);
        b = f >= P.band(1) & f <= P.band(2);
        fb = f(b); pb = Pw(b); tot = sum(pb);
        mnf = sum(fb.*pb)/tot;
        c = cumsum(pb); j = find(c >= tot/2, 1);
        if j == 1, mdf = fb(1); else, mdf = fb(j-1) + (tot/2 - c(j-1))/(c(j) - c(j-1))*(fb(j) - fb(j-1)); end
        fi5 = sum(fb.^-1.*pb)/sum(fb.^5.*pb);
        br = sum(pb(fb <= 46))/sum(pb(fb >= 100));
        p = pb/tot; p = p(p > 0);
        ent = -sum(p.*log(p))/log(numel(pb));
        wl = sum(abs(diff(seg)))*fs/win;
        zc = sum(seg(1:end-1).*seg(2:end) < 0)*fs/win;
        F(k, :) = [mnf, mdf, fi5, br, ent, wl, zc];
    end
end
