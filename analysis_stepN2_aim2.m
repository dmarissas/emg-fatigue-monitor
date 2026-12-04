% analysis_stepN2_aim2.m
% New objective, Step N2, Aim 2: does the EMG of the first 30 s predict how long
% a person will still last (remaining endurance), beyond the movement type and
% the starting intensity? All rules are fixed in analysis_plan_v2.md.
%
%   Target   y = log(ET - 30), ET = end of the EMG
%   Inputs   movement type (6 levels); intensity = log mean target RMS %MVC over
%            the first 15 s; fatigue rate = Theil-Sen slope of target MNF (% of
%            start) over the first 30 s, in % per s
%   Models   (a) intercept, (b) type, (c) type + intensity, (d) (c) + rate; OLS, LOSO
%   Primary  (c) vs (d): mean per-subject difference in median abs error of the
%            remaining time (s), exact sign-flip test, Holm with Aim 1
%
% Output: results/stepN2_aim2.txt, results/stepN2_aim2.mat,
%         results/figures/F24_aim2_endurance.png

addpath(fullfile(fileparts(mfilename('fullpath')), 'lib'));
P = fatigue_params();
load(fullfile(P.proj, P.cyc.dir, 'cycles_all.mat'), 'TR');
A = aim1_prepare(TR, P);
n = numel(A); ET = [A.ET]'; type = [A.type]'; subj = [A.subject]'; trial = [A.trial]';
rng(20261202);
aim1 = load(fullfile(P.resDir, 'stepN1_aim1.mat'), 'R1');

fid = fopen(fullfile(P.resDir, 'stepN2_aim2.txt'), 'w');
out = @(varargin) [fprintf(varargin{:}), fprintf(fid, varargin{:})];
out('Step N2, Aim 2: remaining endurance from the first 30 s (%d trials)\n', n);

[y, inten, rate] = landmark_inputs(A, 30);
[pred, R2] = loso_models(y, type, inten, rate, subj);
rem = ET - 30; err = abs(exp(pred) - rem);
names = {'(a) intercept', '(b) type', '(c) type + intensity', '(d) type + intensity + rate'};
out('\nLOSO results (remaining time ET - 30 s, median %.0f s, IQR %.0f-%.0f)\n', median(rem), prctile(rem, 25), prctile(rem, 75));
for m = 1:4
    out('  %-30s R2(log) %5.2f   median abs error %6.1f s (%4.1f%% of remaining)\n', names{m}, R2(m), ...
        median(err(:, m)), 100*median(err(:, m)./rem));
end
Rp = subject_test(err(:, 3), err(:, 4), subj);
out('\nPRIMARY (d) vs (c): mean D = %+.1f s, 95%% CI [%+.1f, %+.1f], exact sign-flip p = %.4f; (d) better in %d of %d subjects\n', ...
    Rp.meanD, Rp.ci, Rp.p, nnz(Rp.D < 0), numel(Rp.D));
ps = [aim1.R1.p, Rp.p]; [~, o] = sort(ps); lev = [0.025 0.05]; sig = false(1, 2);
for k = 1:2, if ps(o(k)) <= lev(k), sig(o(k)) = true; else, break; end, end
out('Holm over the two primary tests (Aim 1 p = %.4f, Aim 2 p = %.4f): Aim 1 %s, Aim 2 %s\n', ps, ...
    ternary(sig(1), 'significant', 'not significant'), ternary(sig(2), 'significant', 'not significant'));
Rbc = subject_test(err(:, 2), err(:, 3), subj);
out('Descriptive (c) vs (b), intensity added: mean D = %+.1f s [%+.1f, %+.1f]\n', Rbc.meanD, Rbc.ci);
Rab = subject_test(err(:, 1), err(:, 2), subj);
out('Descriptive (b) vs (a), movement type added: mean D = %+.1f s [%+.1f, %+.1f]\n', Rab.meanD, Rab.ci);
for g = 0:1
    k = (type >= 5) == g;
    out('  %s: median error (c) %.1f s, (d) %.1f s (%d trials)\n', ternary(g == 0, 'single-joint', 'compound   '), ...
        median(err(k, 3)), median(err(k, 4)), nnz(k));
end

% ---- mixed model, within / between split (descriptive) ----
T = table(y, categorical(type), categorical(subj), 'VariableNames', {'y', 'type', 'subject'});
[T.int_w, T.int_b] = wb(inten, subj); [T.rate_w, T.rate_b] = wb(rate, subj);
lme = fitlme(T, 'y ~ type + int_w + int_b + rate_w + rate_b + (1|subject)', 'FitMethod', 'REML');
[~, ~, st] = fixedEffects(lme, 'DFMethod', 'satterthwaite');
out('\nMixed model y ~ type + int_w + int_b + rate_w + rate_b + (1|subject), REML, Satterthwaite\n');
for nm = {'int_w', 'int_b', 'rate_w', 'rate_b'}
    r = strcmp(st.Name, nm{1});
    out('  %-7s %+8.4f  95%% CI [%+.4f, %+.4f]  df %.1f  p %.4f\n', nm{1}, st.Estimate(r), st.Lower(r), st.Upper(r), st.DF(r), st.pValue(r));
end
cp = covarianceParameters(lme);
out('  subject SD %.3f, residual SD %.3f (log units)\n', sqrt(cp{1}), lme.MSE^0.5);
out('  inputs: rate median %.3f %%/s (IQR %.3f to %.3f), negative = MNF falling; corr(rate, intensity) %.2f\n', ...
    median(rate), prctile(rate, 25), prctile(rate, 75), corr(rate, inten));

% ---- sensitivity (descriptive) ----
out('\nSENSITIVITY\n');
k60 = ET >= 120;
[y60, i60, r60] = landmark_inputs(A, 60);
[p60] = loso_models(y60(k60), type(k60), i60(k60), r60(k60), subj(k60));
e60 = abs(exp(p60) - (ET(k60) - 60));
R60 = subject_test(e60(:, 3), e60(:, 4), subj(k60));
out('  T = 60 s (%d trials, ET >= 120 s): median error (c) %.1f s, (d) %.1f s; mean D %+.1f s [%+.1f, %+.1f]\n', ...
    nnz(k60), median(e60(:, 3)), median(e60(:, 4)), R60.meanD, R60.ci);
flag = [11 4; 8 9; 9 9; 3 1; 7 5; 11 5; 12 4; 9 6];
kf = ~ismember([subj trial], flag, 'rows');
pf = loso_models(y(kf), type(kf), inten(kf), rate(kf), subj(kf));
ef = abs(exp(pf) - rem(kf));
Rf = subject_test(ef(:, 3), ef(:, 4), subj(kf));
out('  without the paper''s MNF-flagged trials (%d trials): median error (c) %.1f s, (d) %.1f s; mean D %+.1f s [%+.1f, %+.1f]\n', ...
    nnz(kf), median(ef(:, 3)), median(ef(:, 4)), Rf.meanD, Rf.ci);
fclose(fid);
save(fullfile(P.resDir, 'stepN2_aim2.mat'), 'y', 'inten', 'rate', 'pred', 'R2', 'err', 'Rp', 'Rbc', 'Rab', ...
    'st', 'R60', 'Rf', 'type', 'subj', 'ET', 'sig');

% ---- figure F24 ----
fig = figure('Visible', 'off', 'Position', [0 0 1300 850]);
subplot(2, 3, 1);
for k = 1:numel(Rp.D)
    c = [0 0.45 0.74]; if Rp.D(k) > 0, c = [0.85 0.33 0.1]; end
    plot([1 2], [Rp.medA(k) Rp.medB(k)], '-o', 'Color', c, 'MarkerFaceColor', c); hold on;
end
xlim([0.6 2.4]); set(gca, 'XTick', [1 2], 'XTickLabel', {'(c) type+intensity', '(d) + MNF rate'});
ylabel('per-subject median abs error (s)');
title(sprintf('(a) Primary: mean D %+.1f s [%+.1f, %+.1f], p = %.3f', Rp.meanD, Rp.ci, Rp.p));
subplot(2, 3, 2);
bar(R2); set(gca, 'XTickLabel', {'a', 'b', 'c', 'd'}); ylabel('LOSO R^2 on log remaining time');
title('(b) Variance explained, models (a)-(d)');
subplot(2, 3, 3);
loglog(rem, exp(pred(:, 2)), 'o', 'Color', [0.6 0.6 0.6], 'MarkerSize', 4); hold on;
loglog(rem, exp(pred(:, 4)), '.', 'Color', [0 0.45 0.74], 'MarkerSize', 10);
lim = [20 2000]; plot(lim, lim, 'k--'); xlim(lim); ylim(lim);
xlabel('actual remaining time (s)'); ylabel('predicted (s)'); legend('(b) type only', '(d) full', 'Location', 'northwest');
title('(c) Predicted vs actual, LOSO');
subplot(2, 3, 4);
mBA = (exp(pred(:, 4)) + rem)/2; dBA = exp(pred(:, 4)) - rem;
semilogx(mBA, dBA, '.', 'MarkerSize', 10); hold on;
yline(median(dBA), 'k-'); yline(prctile(dBA, 2.5), 'k--'); yline(prctile(dBA, 97.5), 'k--');
xlabel('mean of predicted and actual (s)'); ylabel('predicted - actual (s)');
title('(d) Bland-Altman, model (d) (median, 2.5-97.5%)');
subplot(2, 3, 5);
rr = resid_on(y, type, inten); rx = resid_on(rate, type, inten);
plot(rx, rr, '.', 'MarkerSize', 10); lsline;
xlabel('MNF rate, adjusted for type + intensity'); ylabel('log remaining, adjusted');
title(sprintf('(e) Partial relation, r = %.2f', corr(rx, rr)));
subplot(2, 3, 6);
ii = resid_on(inten, type, zeros(n, 1)); yy = resid_on(y, type, zeros(n, 1));
plot(ii, yy, '.', 'MarkerSize', 10); lsline;
xlabel('log RMS %MVC (first 15 s), adjusted for type'); ylabel('log remaining, adjusted');
title(sprintf('(f) Starting intensity, r = %.2f', corr(ii, yy)));
exportgraphics(fig, fullfile(P.figDir, 'F24_aim2_endurance.png'), 'Resolution', 120);
fprintf('figure saved\n');

% ================= helpers =================
function [y, inten, rate] = landmark_inputs(A, T)
    n = numel(A); y = nan(n, 1); inten = y; rate = y;
    for i = 1:n
        y(i) = log(A(i).ET - T);
        b = A(i).tw <= 15; inten(i) = log(mean(A(i).rmsMVC(b)));
        k = find(A(i).tw <= T); t = A(i).tw(k); x = A(i).x(k);
        [I, J] = find(triu(true(numel(t)), 1));
        rate(i) = median((x(J) - x(I))./(t(J) - t(I)));
    end
end

function [pred, R2] = loso_models(y, type, inten, rate, subj)
    n = numel(y); D = dummyvar(categorical(type)); D = D(:, 2:end);
    X = {ones(n, 1), [ones(n, 1) D], [ones(n, 1) D inten], [ones(n, 1) D inten rate]};
    pred = nan(n, 4);
    for s = unique(subj)'
        te = subj == s; tr = ~te;
        for m = 1:4
            b = X{m}(tr, :) \ y(tr);
            pred(te, m) = X{m}(te, :)*b;
        end
    end
    R2 = 1 - sum((y - pred).^2, 1)/sum((y - mean(y)).^2);
end

function [w, b] = wb(v, subj)
    b = zeros(size(v));
    for s = unique(subj)', k = subj == s; b(k) = mean(v(k)); end
    w = v - b;
end

function r = resid_on(v, type, inten)
    D = dummyvar(categorical(type)); X = [D inten];
    r = v - X*(X\v);
end

function s = ternary(c, a, b)
    if c, s = a; else, s = b; end
end
