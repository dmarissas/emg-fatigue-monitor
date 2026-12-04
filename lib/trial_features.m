function W = trial_features(D, mvc, P, withV2)
%TRIAL_FEATURES  Window-level features of one trial, all four muscles.
%   W = trial_features(D, mvc, P) takes a trial from LOAD_TRIAL and the MVC
%   matrix from LOAD_MVC and returns a struct:
%     W.tc        window centre times (s)
%     W.lab       reported fatigue level at each window centre
%     W.X         n x 28 features, 7 per muscle in the order of P.featNames
%                 (MNF, MDF, RMS, RMSmvc, MNFrel, MDFrel, RMSrel) for
%                 BB, DA, DM, DP
%     W.X2        n x 56 extra features (only if withV2 is true or omitted):
%                 per muscle 7 raw values in the order of P.feat2Names,
%                 then the same 7 relative to the first P.baseSec seconds
%                 (see P.feat2Rel), for BB, DA, DM, DP
%     W.keep      windows inside the labelled time and with no flat sensor
%     W.flat      windows where a sensor is flat
%     W.duration  EMG duration (s);  W.coverage = EMG duration / label duration
%
%   Used by build_features.m and by the app, so both compute identical features.

    nF = numel(P.featNames);
    Yf = zeros(size(D.emg));
    for m = 1:4
        y = bandfilt(D.emg(:, m), D.fs, P.band, P.notch);
        Yf(:, m) = y;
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

    % extra features (window_features2): 7 raw + 7 relative per muscle
    if nargin < 4 || withV2
        n2 = numel(P.feat2Names);
        X2 = zeros(n, 4*2*n2);
        for m = 1:4
            R = window_features2(Yf(:, m), D.fs, P);
            B = median(R(base, :), 1);
            Rel = zeros(size(R));
            for j = 1:n2
                switch P.feat2Rel{j}
                    case 'pct',  Rel(:, j) = 100*R(:, j)/B(j);
                    case 'log',  Rel(:, j) = log(R(:, j)/B(j));
                    case 'diff', Rel(:, j) = R(:, j) - B(j);
                end
            end
            X2(:, (m-1)*2*n2 + (1:2*n2)) = [R, Rel];
        end
        W.X2 = X2;
    end

    W.tc = tc;
    W.lab = lab;
    W.X = X;
    W.flat = ~all(squeeze(F(:,:,3)) > P.flatRMS, 2);
    W.keep = tc <= D.labT(end) & ~W.flat;
    W.duration = D.t(end);
    W.coverage = D.t(end)/D.labT(end);
end
