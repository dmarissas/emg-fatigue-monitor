function C = cycle_features(D, P)
%CYCLE_FEATURES  Burst-locked and sliding-window fatigue indices of one trial.
%   C = cycle_features(D, P) takes a trial from LOAD_TRIAL and returns:
%     C.period, C.periodicity  movement period (s) and its autocorrelation
%                              peak, from DETECT_CYCLES on the target muscle
%     C.burst.t    burst peak times (s, trial clock), one per repetition
%     C.burst.V    nBurst x 4 muscles x 4 indices (P.cyc.idxNames: MNF, MDF,
%                  FI5, RMS), each from a P.cyc.winSec window centred on the
%                  burst peak of the TARGET muscle (all muscles use the same
%                  window, so they describe the same phase of the movement)
%     C.slide{k}.t, C.slide{k}.V  the same indices in sliding windows of
%                  P.cyc.slideSec(k) seconds with 50% overlap, for comparison
%     C.flatBurst, C.slide{k}.flat  windows where a sensor is flat
%
%   All indices are raw values; relative values are made by the analysis.

    fs = D.fs; n = size(D.emg, 1);
    Y = zeros(size(D.emg));
    for m = 1:4, Y(:, m) = bandfilt(D.emg(:, m), fs, P.band, P.notch); end

    [tPk, C.period, C.periodicity] = detect_cycles(Y(:, D.target), fs, P);
    half = round(P.cyc.winSec*fs/2);
    ctr = round(tPk*fs) + 1;
    ok = ctr - half >= 1 & ctr + half - 1 <= n;
    ctr = ctr(ok);
    C.burst.t = D.t(ctr);
    C.burst.V = segment_indices(Y, fs, P, ctr - half, 2*half);
    C.flatBurst = any(C.burst.V(:, :, 4) <= P.flatRMS, 2);

    for k = 1:numel(P.cyc.slideSec)
        win = round(P.cyc.slideSec(k)*fs); hop = round(win/2);
        st = (0:floor((n - win)/hop))'*hop + 1;
        C.slide{k}.t = D.t(st + floor(win/2));
        C.slide{k}.V = segment_indices(Y, fs, P, st, win);
        C.slide{k}.flat = any(C.slide{k}.V(:, :, 4) <= P.flatRMS, 2);
    end
end

function V = segment_indices(Y, fs, P, st, len)
    nW = numel(st);
    V = zeros(nW, 4, numel(P.cyc.idxNames));
    for w = 1:nW
        for m = 1:4
            V(w, m, :) = spec_indices(Y(st(w) + (0:len-1), m), fs, P);
        end
    end
end
