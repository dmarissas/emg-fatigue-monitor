function v = spec_indices(seg, fs, P)
%SPEC_INDICES  Fatigue indices of one filtered EMG segment.
%   v = spec_indices(seg, fs, P) returns [MNF MDF FI5 RMS]:
%     MNF, MDF  mean and median frequency (Hz) of a Welch spectrum
%               (P.welchSec Hann segments, 50% overlap) inside P.band
%     FI5       Dimitrov spectral index FInsm5 = M(-1)/M(5), M(k) = sum f^k P(f)
%     RMS       root mean square of the segment (V)
%   Same spectral method as lib/window_features2.m.

    seg = seg(:);
    L = min(round(P.welchSec*fs), numel(seg));
    [Pw, f] = pwelch(seg, hann(L, 'periodic'), floor(L/2), L, fs);
    b = f >= P.band(1) & f <= P.band(2);
    fb = f(b); pb = Pw(b); tot = sum(pb);
    mnf = sum(fb.*pb)/tot;
    c = cumsum(pb); j = find(c >= tot/2, 1);
    if j == 1, mdf = fb(1); else, mdf = fb(j-1) + (tot/2 - c(j-1))/(c(j) - c(j-1))*(fb(j) - fb(j-1)); end
    fi5 = sum(fb.^-1.*pb)/sum(fb.^5.*pb);
    v = [mnf, mdf, fi5, sqrt(mean(seg.^2))];
end
