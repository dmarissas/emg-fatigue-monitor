% analysis_stepN1_aim1.m
% New objective, Step N1b, Aim 1: does an EMG clock predict WHEN people first
% report fatigue (level >= 1) better than an exercise-specific time clock?
% All rules are fixed in analysis_plan_v2.md (written before this script ran).
%
%   Primary   EMG clock vs time clock, thresholds per movement type, LOSO;
%             exact sign-flip test on the mean per-subject difference in median
%             absolute error (D = EMG - time; negative = EMG better)
%   Secondary leave-one-movement-out (global thresholds, new exercise)
%   Oracle    fraction-of-ET clock and EMG-progress clock (use the trial end)
%   Level 2   descriptive only (tied to the trial end by the protocol)
%
% Output: results/stepN1_aim1.txt, results/stepN1_aim1.mat,
%         results/figures/F23_aim1_report_time.png

addpath(fullfile(fileparts(mfilename('fullpath')), 'lib'));
P = fatigue_params();
load(fullfile(P.proj, P.cyc.dir, 'cycles_all.mat'), 'TR');
A = aim1_prepare(TR, P);
n = numel(A); ET = [A.ET]'; type = [A.type]'; subj = [A.subject]';
t1 = [A.t1]'; t2 = [A.t2]';
comp = type >= 5;
rng(20261202);

fid = fopen(fullfile(P.resDir, 'stepN1_aim1.txt'), 'w');
out = @(varargin) [fprintf(varargin{:}), fprintf(fid, varargin{:})];
out('Step N1b, Aim 1: predicting the time of the first fatigue report (level >= 1)\n');
out('Primary set %d trials; no level-1 report %d; report before 20 s %d\n', n, nnz(isnan(t1)), nnz(t1 < 20));

% ---- primary: LOSO, per-type thresholds ----
[pE, pT, use] = clock_predict(A, t1, 'loso');
eE = abs(pE - t1); eT = abs(pT - t1);
R1 = subject_test(eT, eE, subj);
out('\nPRIMARY (LOSO, per-type thresholds), %d trials analysed\n', nnz(use));
out('  median abs error over trials: EMG %.1f s, time %.1f s\n', median(eE(use)), median(eT(use)));
out('  as %% of ET: EMG %.1f%%, time %.1f%%\n', 100*median(eE(use)./ET(use)), 100*median(eT(use)./ET(use)));
out('  per-subject median error, mean over subjects: EMG %.1f s, time %.1f s\n', mean(R1.medB), mean(R1.medA));
out('  mean D (EMG - time) = %+.1f s, 95%% CI [%+.1f, %+.1f], exact sign-flip p = %.4f\n', R1.meanD, R1.ci, R1.p);
out('  EMG better in %d of %d subjects\n', nnz(R1.D < 0), numel(R1.D));
out('  per subject (S: EMG / time / D):');
for k = 1:numel(R1.D), out(' S%d %.0f/%.0f/%+.0f;', R1.subjects(k), R1.medB(k), R1.medA(k), R1.D(k)); end
out('\n');
for g = 0:1
    m = use & comp == g;
    out('  %s: median error EMG %.1f s, time %.1f s (%d trials)\n', ...
        ternary(g == 0, 'single-joint', 'compound   '), median(eE(m)), median(eT(m)), nnz(m));
end
crossE = arrayfun(@(i) pE(i) < ET(i), (1:n)');
out('  EMG clock never crossed its threshold in %d of %d trials (predicted at ET)\n', nnz(use & ~crossE), nnz(use));

% ---- secondary: leave one movement out ----
[pE2, pT2] = clock_predict(A, t1, 'lomo');
eE2 = abs(pE2 - t1); eT2 = abs(pT2 - t1);
R2 = subject_test(eT2, eE2, subj);
out('\nSECONDARY (leave one movement out, global thresholds)\n');
out('  median abs error: EMG %.1f s, time %.1f s; as %% of ET: EMG %.1f%%, time %.1f%%\n', ...
    median(eE2(use)), median(eT2(use)), 100*median(eE2(use)./ET(use)), 100*median(eT2(use)./ET(use)));
out('  mean D (EMG - time) = %+.1f s, 95%% CI [%+.1f, %+.1f] (descriptive)\n', R2.meanD, R2.ci);
out('  EMG better in %d of %d subjects\n', nnz(R2.D < 0), numel(R2.D));
for m = 1:6
    k = use & type == m;
    out('  type %d held out: EMG %.1f s, time %.1f s\n', m, median(eE2(k)), median(eT2(k)));
end

% ---- oracle tier (uses the trial end; not deployable) ----
fr = t1./ET;
pAt = nan(n, 1); pmax = arrayfun(@(a) max(a.c), A)';
for i = find(use)'
    k = find(A(i).tw <= t1(i), 1, 'last'); pAt(i) = A(i).c(k)/pmax(i);
end
pF = nan(n, 1); pP = nan(n, 1);
for i = find(use)'
    tr = use & subj ~= subj(i) & type == type(i);
    pF(i) = median(fr(tr))*ET(i);
    th = median(pAt(tr), 'omitnan');
    k = find(A(i).tw >= 20 & A(i).c/pmax(i) >= th, 1);
    if isempty(k) || pmax(i) <= 0, pP(i) = ET(i); else, pP(i) = A(i).tw(k); end
end
eF = abs(pF - t1); eP = abs(pP - t1);
R3 = subject_test(eF, eP, subj);
out('\nORACLE TIER (uses each trial''s end; per-type thresholds, LOSO)\n');
out('  median abs error: fraction-of-ET %.1f s, EMG-progress %.1f s\n', median(eF(use)), median(eP(use)));
out('  mean D (EMG-progress - fraction) = %+.1f s, 95%% CI [%+.1f, %+.1f] (descriptive)\n', R3.meanD, R3.ci);

% ---- level 2, descriptive ----
k2 = ~isnan(t2);
q = prctile(ET(k2) - t2(k2), [25 50 75]);
out('\nLEVEL 2 (descriptive): Spearman(t2, ET) = %.2f; ET - t2 median %.0f s (IQR %.0f-%.0f), %.0f%% of ET\n', ...
    corr(t2(k2), ET(k2), 'Type', 'Spearman'), q(2), q(1), q(3), 100*median((ET(k2) - t2(k2))./ET(k2)));
out('Level 1: Spearman(t1, ET) = %.2f; t1 at median %.0f%% of ET\n', ...
    corr(t1(use), ET(use), 'Type', 'Spearman'), 100*median(fr(use)));
fclose(fid);

save(fullfile(P.resDir, 'stepN1_aim1.mat'), 'pE', 'pT', 'use', 'eE', 'eT', 'R1', 'pE2', 'pT2', ...
    'eE2', 'eT2', 'R2', 'eF', 'eP', 'R3', 't1', 't2', 'ET', 'type', 'subj');

% ---- figure F23 ----
fig = figure('Visible', 'off', 'Position', [0 0 1300 850]);
subplot(2, 3, 1); paired_plot(R1, 'Known exercise (LOSO)');
subplot(2, 3, 2); paired_plot(R2, 'New exercise (leave one movement out)');
subplot(2, 3, 3);
loglog(t1(use), pT(use), 'o', 'Color', [0.85 0.33 0.1], 'MarkerSize', 4); hold on;
loglog(t1(use), pE(use), '.', 'Color', [0 0.45 0.74], 'MarkerSize', 10);
lim = [15 1500]; plot(lim, lim, 'k--'); xlim(lim); ylim(lim);
xlabel('reported t_1 (s)'); ylabel('predicted t_1 (s)'); legend('time clock', 'EMG clock', 'Location', 'northwest');
title('(c) Predicted vs reported, LOSO');
subplot(2, 3, [4 5]);
M = [arrayfun(@(m) median(eT(use & type == m)), 1:6); arrayfun(@(m) median(eE(use & type == m)), 1:6); ...
     arrayfun(@(m) median(eT2(use & type == m)), 1:6); arrayfun(@(m) median(eE2(use & type == m)), 1:6)]';
bar(M); set(gca, 'XTickLabel', {'flex DA', 'ext DP', 'curl BB', 'abd DM', 'comp DA', 'comp DP'});
ylabel('median abs error (s)'); legend('time, known', 'EMG, known', 'time, new exercise', 'EMG, new exercise', ...
    'Location', 'northwest');
title('(d) Error by movement type');
subplot(2, 3, 6);
k2 = ~isnan(t2) & use;
loglog(ET(k2), t2(k2), '.', 'Color', [0.5 0.5 0.5]); hold on; loglog(ET(use), t1(use), '.', 'Color', [0.47 0.67 0.19]);
plot(lim, lim, 'k--'); xlim([50 1600]); ylim([10 1600]);
xlabel('endurance time ET (s)'); ylabel('report time (s)'); legend('level 2', 'level 1', 'Location', 'northwest');
title('(e) Reports vs endurance time');
exportgraphics(fig, fullfile(P.figDir, 'F23_aim1_report_time.png'), 'Resolution', 120);
fprintf('figure saved\n');

function paired_plot(R, ttl)
    ns = numel(R.D);
    for k = 1:ns
        c = [0 0.45 0.74]; if R.D(k) > 0, c = [0.85 0.33 0.1]; end
        plot([1 2], [R.medA(k) R.medB(k)], '-o', 'Color', c, 'MarkerFaceColor', c); hold on;
    end
    xlim([0.6 2.4]); set(gca, 'XTick', [1 2], 'XTickLabel', {'time clock', 'EMG clock'});
    ylabel('per-subject median abs error (s)');
    title(sprintf('%s\nmean D %+.1f s [%+.1f, %+.1f], p = %.3f', ttl, R.meanD, R.ci, R.p));
end

function s = ternary(c, a, b)
    if c, s = a; else, s = b; end
end
