function B = muscle_blocks(TR, P)
%MUSCLE_BLOCKS  10 s block means of all four muscles, per trial (Steps N3, N4).
%   B = muscle_blocks(TR, P) takes features_v3 trials and returns, for the
%   primary set (technical exclusions removed), a struct array with:
%     subject, trial, type, target, ET
%     tb       block centre times (s); blocks of 10 s with >= 5 windows
%     dMNF, dMDF, dRMS   nBlock x 4 (BB DA DM DP): 100*(value/baseline - 1),
%                        baseline = median of the windows within the first 15 s
%     L        nBlock x 4: log(RMS_m / RMS_target) minus its first-15 s median
%                        (column of the target is 0)
%     tw, J    window times and the JASA index of the target muscle per window,
%              J = dRMS/sigRMS - dMNF/sigMNF (analysis_plan_v2.md, Step N4)
%   Rules: analysis_plan_v2.md (exploratory extension).

    % Fixed by analysis_plan_v2.md (Steps N0, N4), not read from fatigue_params:
    % baseline = first 15 s (P.baseSec = 20 s is the older feature baseline);
    % sigMNF, sigRMS = per-window noise SDs measured in Step N0.
    sigMNF = 6.71; sigRMS = 100*(exp(0.38) - 1);
    techEx = [TR.coverage] < P.minCoverage | ([TR.subject] == 5 & [TR.trial] == 10);
    TR = TR(~techEx);
    B = struct([]);
    for i = 1:numel(TR)
        R = TR(i); S = R.slide{1}; ok = ~S.flat;
        tw = S.t(ok); V = S.V(ok, :, :);
        base = tw <= 15;
        rel = @(v) 100*(v./median(v(base, :), 1) - 1);
        mnf = rel(V(:, :, 1)); mdf = rel(V(:, :, 2)); rms = rel(V(:, :, 4));
        lr = log(V(:, :, 4)./V(:, R.target, 4));
        lr = lr - median(lr(base, :), 1);
        blk = floor(tw/10) + 1;
        nb = max(blk); cnt = accumarray(blk, 1, [nb 1]);
        keep = find(cnt >= 5);
        bm = @(v) cell2mat(arrayfun(@(k) mean(v(blk == k, :), 1), keep, 'UniformOutput', false));
        b.subject = R.subject; b.trial = R.trial; b.type = ceil(R.trial/2);
        b.target = R.target; b.ET = R.emgEnd;
        b.tb = (keep - 0.5)*10;
        b.dMNF = bm(mnf); b.dMDF = bm(mdf); b.dRMS = bm(rms); b.L = bm(lr);
        b.tw = tw;
        b.J = rms(:, R.target)/sigRMS - mnf(:, R.target)/sigMNF;
        if isempty(B), B = b; else, B(end+1) = b; end %#ok<AGROW>
    end
end
