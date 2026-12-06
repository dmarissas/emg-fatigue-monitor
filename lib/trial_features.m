function W = trial_features(D, mvc, P, ~)   % 4th argument (extra features) accepted and ignored
%TRIAL_FEATURES  Window-level features of one trial, all four muscles.
%   W = trial_features(D, mvc, P) takes a trial from LOAD_TRIAL and the MVC
%   matrix from LOAD_MVC and returns a struct:
%     W.tc        window centre times (s)
%     W.lab       reported fatigue level at each window centre (not used by the model)
%     W.X         n x 28 features, 7 per muscle in the order of P.featNames
%                 (MNF, MDF, RMS, RMSmvc, MNFrel, MDFrel, RMSrel) for
%                 BB, DA, DM, DP
%     W.keep      windows inside the labelled time and with no flat sensor
%     W.flat      windows where a sensor is flat
%     W.duration  EMG duration (s);  W.coverage = EMG duration / label duration
%
%   Used by build_features.m and by the app, so both compute identical features.

    nF = numel(P.featNames);
    for m = 1:4
        y = bandfilt(D.emg(:, m), D.fs, P.band, P.notch);
        [tc, mnf, mdf, r] = window_features(y, D.fs, P);
        if m == 1, n = numel(tc); F = zeros(n, 4, 3); end
        F(:, m, :) = [mnf, mdf, r];
    end
    tc = tc + D.t(1);

    % fatigue label at each window centre (held until the next change)
    lab = interp1(D.labT, D.lab, tc, 'previous');
    lab(tc < D.labT(1)) = D.lab(1);

    base = tc <= P.baseSec;
    X = zeros(n, 4*nF);
    for m = 1:4
        mnf = F(:,m,1); mdf = F(:,m,2); r = F(:,m,3);
        X(:, (m-1)*nF + (1:nF)) = [mnf, mdf, r, 100*r/mvc(D.si, m), ...
            100*mnf/median(mnf(base)), 100*mdf/median(mdf(base)), r/median(r(base))];
    end

    W.tc = tc;
    W.lab = lab;
    W.X = X;
    W.flat = ~all(squeeze(F(:,:,3)) > P.flatRMS, 2);
    W.keep = tc <= D.labT(end) & ~W.flat;
    W.duration = D.t(end);
    W.coverage = D.t(end)/D.labT(end);
end
