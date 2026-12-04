function A = aim1_prepare(TR, P)
%AIM1_PREPARE  Per-trial EMG clock for the new objective (analysis_plan_v2.md).
%   A = aim1_prepare(TR, P) takes the trial structs of features_v3/cycles_all.mat
%   and returns, for the primary set only (technical exclusions removed), a
%   struct array with:
%     subject, trial, type (movement type = ceil(trial/2)), ET (EMG end, s)
%     tw   window centre times (s) of the 2 s sliding windows (flat removed)
%     x    target MNF in % of the median of the first 15 s
%     c    EMG clock: 100 - mean of x over the trailing 20 s; NaN before 20 s
%     rmsMVC  target RMS in % of the subject's MVC for that muscle and side
%     t1   first label time with level >= 1 (NaN if never)
%     t2   first label time with level 2 (NaN if never)

    techEx = [TR.coverage] < P.minCoverage | ([TR.subject] == 5 & [TR.trial] == 10);
    TR = TR(~techEx);
    A = struct([]);
    for i = 1:numel(TR)
        R = TR(i);
        S = R.slide{1};                       % 2 s windows (P.cyc.slideSec(1))
        ok = ~S.flat;
        tw = S.t(ok); mnf = S.V(ok, R.target, 1); rms = S.V(ok, R.target, 4);
        b = tw <= 15;
        x = 100*mnf/median(mnf(b));
        c = 100 - movmean(x, [20 0], 'SamplePoints', tw);
        c(tw < 20) = NaN;
        a.subject = R.subject; a.trial = R.trial; a.type = ceil(R.trial/2);
        a.ET = R.emgEnd; a.tw = tw; a.x = x; a.c = c;
        a.rmsMVC = 100*rms/R.mvc(R.target);
        a.t1 = first_time(R.labT, R.lab, 1);
        a.t2 = first_time(R.labT, R.lab, 2);
        if isempty(A), A = a; else, A(end+1) = a; end %#ok<AGROW>
    end
end

function t = first_time(labT, lab, level)
    k = find(lab >= level, 1);
    if isempty(k), t = NaN; else, t = labT(k); end
end
