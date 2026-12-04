function R = subject_test(errA, errB, subj, nBoot)
%SUBJECT_TEST  Paired per-subject comparison of two models (analysis_plan_v2.md).
%   R = subject_test(errA, errB, subj) takes absolute errors per trial of model
%   A and model B (NaN = trial not analysed) and the subject of each trial.
%   Per subject: median absolute error of each model; D_s = errB - errA.
%   Returns R.medA, R.medB (per subject), R.D, R.meanD, R.p (exact two-sided
%   sign-flip test on mean D over all 2^n sign patterns), R.ci (95% subject-
%   bootstrap percentile CI of mean D, nBoot resamples, default 10000).
%   Negative mean D means model B has the smaller error.

    if nargin < 4, nBoot = 10000; end
    us = unique(subj(~isnan(errA) & ~isnan(errB)));
    ns = numel(us);
    R.medA = zeros(ns, 1); R.medB = zeros(ns, 1);
    for k = 1:ns
        m = subj == us(k) & ~isnan(errA) & ~isnan(errB);
        R.medA(k) = median(errA(m)); R.medB(k) = median(errB(m));
    end
    R.subjects = us;
    R.D = R.medB - R.medA;
    R.meanD = mean(R.D);
    signs = 1 - 2*(dec2bin(0:2^ns - 1, ns) == '1');     % all sign patterns
    null = abs(signs*R.D/ns);
    R.p = mean(null >= abs(R.meanD) - 1e-12);
    bs = R.D(randi(ns, ns, nBoot));
    R.ci = prctile(mean(bs, 1), [2.5 97.5]);
end
