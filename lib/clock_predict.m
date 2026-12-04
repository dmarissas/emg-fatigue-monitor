function [predE, predT, use] = clock_predict(A, t1, mode)
%CLOCK_PREDICT  EMG-clock and time-clock predictions of a report time.
%   [predE, predT, use] = clock_predict(A, t1, mode) follows the fixed rules in
%   analysis_plan_v2.md (Aim 1). A comes from AIM1_PREPARE; t1 holds the report
%   time of every trial (real or simulated). mode:
%     'loso'  thresholds per movement type, fitted on the other 12 subjects
%     'lomo'  one global threshold, fitted on other subjects AND other types
%   predE, predT are predictions (s) for each trial, NaN where use is false.
%   use = trials analysed: 20 s <= t1 <= ET.

    n = numel(A);
    ET = [A.ET]'; subj = [A.subject]'; type = [A.type]';
    t1 = t1(:);
    use = t1 >= 20 & t1 <= ET;

    cAt = nan(n, 1);                          % EMG clock at the report
    for i = find(use)'
        k = find(A(i).tw <= t1(i), 1, 'last');
        cAt(i) = A(i).c(k);
    end

    predE = nan(n, 1); predT = nan(n, 1);
    for i = find(use)'
        if strcmp(mode, 'loso')
            tr = use & subj ~= subj(i) & type == type(i);
        else
            tr = use & subj ~= subj(i) & type ~= type(i);
        end
        theta = median(cAt(tr), 'omitnan');
        tau = median(t1(tr));
        k = find(A(i).tw >= 20 & A(i).c >= theta, 1);
        if isempty(k), predE(i) = ET(i); else, predE(i) = A(i).tw(k); end
        predT(i) = min(tau, ET(i));
    end
end
