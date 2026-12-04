% classify_exhaustion.m  (Step N6, MAIN GOAL)
% Warn before exhaustion (task failure) from EMG. Rules fixed in
% analysis_plan_v2.md ("MAIN GOAL ... Step N6") before this run.
%
%   Target   y = 1 if the trial ends (EMG end) within the next 60 s
%   Models   ridge logistic (LogisticL2, lambda 1e-4, balanced weights), every
%            3rd window, leave one subject out, no tuning
%            M1 EMG (E3, 22) + movement type   <- deployable EMG model
%            R1 log time + movement type       <- strongest non-EMG reference
%            M0 EMG only, R0 time only, M2 EMG + type + time (descriptive)
%   Output   class-1 probability, trailing 15 s mean within the trial
%   Primary  per-subject AUC, D = AUC(M1) - AUC(R1), exact sign-flip test
%   Alarm    first smoothed probability >= 0.5 (latched); lead = ET - t_alarm
%
% Output: results/stepN6_exhaustion.txt, results/stepN6_exhaustion.mat,
%         results/figures/F28_exhaustion_warning.png

addpath(fullfile(fileparts(mfilename('fullpath')), 'lib'));
P = fatigue_params(); rng(20261202);

S = load(fullfile(P.featDir, 'features_all.mat')); F = S.features;
S2 = load(fullfile(P.proj, P.feat2Dir, 'features_v2.mat')); F2 = S2.features2;
keep = F.coverage >= P.minCoverage & ~(F.subject == 5 & F.trial == 10);
F = F(keep, :); F2 = F2(keep, :);
[~, o] = sortrows([F.subject, F.trial, F.t]); F = F(o, :); F2 = F2(o, :);
Xfeat = F{:, 10:37}; X2 = F2{:, 5:end};
subj = F.subject; key = F.subject*100 + F.trial; t = F.t; ET = F.duration;
type = ceil(F.trial/2);
% inputs are computed on the whole trial (causal trailing means), then t < 20 s is dropped
IN = clf_inputs(Xfeat, F.target, t, key, 'all+v2', P, X2);
INt = clf_inputs(Xfeat, F.target, t, key, 'time', P);
D6 = dummyvar(categorical(type)); D6 = D6(:, 2:end);
an = t >= 20;
IN = IN(an, :); INt = INt(an, :); D6 = D6(an, :);
subj = subj(an); key = key(an); t = t(an); ET = ET(an); type = type(an);
n = numel(t); subjects = unique(subj); nS = numel(subjects);
trials = unique(key); nT = numel(trials);

spec = struct('family', 'LogisticL2', 'name', 'ridge logistic', 'opt', struct('lambda', 1e-4));
M = struct('name', {'M1 EMG + type', 'R1 time + type', 'M0 EMG only', 'R0 time only', 'M2 EMG + type + time'}, ...
    'X', {[IN D6], [INt D6], IN, INt, [IN D6 INt]});
nM = numel(M);
H = [60 120];

fid = fopen(fullfile(P.resDir, 'stepN6_exhaustion.txt'), 'w');
out = @(varargin) [fprintf(varargin{:}), fprintf(fid, varargin{:})];
out('Step N6 (MAIN GOAL): warning of exhaustion from EMG. %d windows (t >= 20 s), %d trials, %d subjects\n', n, nT, nS);

RES = struct();
for h = 1:numel(H)
    y = double(ET - t <= H(h));
    out('\n===== Horizon %d s: positives %.1f%% of windows =====\n', H(h), 100*mean(y));
    PR = nan(n, nM);
    for f = 1:nS
        te = subj == subjects(f); idx = find(~te); idx = idx(1:P.clf.knnStep:end);
        for m = 1:nM
            mdl = fit_model(spec, M(m).X(idx, :), y(idx), [0 1]);
            [~, post] = predict_model(mdl, M(m).X(te, :));
            PR(te, m) = post(:, 2);
        end
    end
    % 15 s trailing mean within each trial (windows are 1 s apart)
    k = round(P.clf.voteSec/(P.winSec*(1 - P.overlap)));
    PS = PR;
    for i = 1:nT, r = key == trials(i); PS(r, :) = movmean(PR(r, :), [k-1 0], 1); end

    aucP = zeros(1, nM); aucS = zeros(nS, nM);
    for m = 1:nM
        aucP(m) = auc(PS(:, m), y);
        aucS(:, m) = arrayfun(@(s) auc(PS(subj == s, m), y(subj == s)), subjects);
    end
    out('%-22s | pooled AUC | per-subject AUC mean (min-max)\n', 'Model');
    for m = 1:nM
        out('%-22s | %.3f      | %.3f (%.2f-%.2f)\n', M(m).name, aucP(m), mean(aucS(:, m)), min(aucS(:, m)), max(aucS(:, m)));
    end
    R = signflip(aucS(:, 1) - aucS(:, 2));
    out('%s M1 - R1: D = %+.3f, 95%% CI [%+.3f, %+.3f], exact sign-flip p = %.4f, M1 better in %d of %d subjects\n', ...
        ternary(h == 1, 'PRIMARY', 'secondary'), R.mean, R.ci, R.p, nnz(aucS(:, 1) > aucS(:, 2)), nS);
    R0 = signflip(aucS(:, 3) - aucS(:, 4)); R2 = signflip(aucS(:, 5) - aucS(:, 2));
    out('  M0 - R0 (EMG only vs time only): D = %+.3f [%+.3f, %+.3f]\n', R0.mean, R0.ci);
    out('  M2 - R1 (EMG added to time + type): D = %+.3f [%+.3f, %+.3f]\n', R2.mean, R2.ci);
    comp = type >= 5;
    out('  single-joint AUC: M1 %.3f, R1 %.3f; compound: M1 %.3f, R1 %.3f\n', auc(PS(~comp, 1), y(~comp)), ...
        auc(PS(~comp, 2), y(~comp)), auc(PS(comp, 1), y(comp)), auc(PS(comp, 2), y(comp)));

    % alarm per trial
    lead = nan(nT, nM);
    for i = 1:nT
        r = find(key == trials(i));
        for m = 1:nM
            j = find(PS(r, m) >= 0.5, 1);
            if ~isempty(j), lead(i, m) = ET(r(1)) - t(r(j)); end
        end
    end
    out('  Alarm (smoothed P >= 0.5, latched), %d trials:\n', nT);
    for m = 1:nM
        L = lead(:, m);
        useful = L >= 20 & L <= 180; early = L > 180; late = isnan(L) | L < 20;
        out('    %-22s useful %3.0f%%, too early %3.0f%%, late/missed %3.0f%%, median lead %.0f s\n', M(m).name, ...
            100*mean(useful), 100*mean(early), 100*mean(late), median(L, 'omitnan'));
    end
    RES(h).H = H(h); RES(h).aucP = aucP; RES(h).aucS = aucS; RES(h).R = R; RES(h).R0 = R0; RES(h).R2 = R2;
    RES(h).lead = lead; RES(h).PS = PS; RES(h).y = y;
end
fclose(fid);
save(fullfile(P.resDir, 'stepN6_exhaustion.mat'), 'RES', 'M', 'subjects', 'trials', 'key', 't', 'ET', 'subj', 'type');

% ---- figure F28 (60 s horizon) ----
r1 = RES(1); cols = lines(5);
fig = figure('Visible', 'off', 'Position', [0 0 1300 820]);
subplot(2, 3, 1);
for s = 1:nS
    c = [0 0.45 0.74]; if r1.aucS(s, 1) < r1.aucS(s, 2), c = [0.85 0.33 0.1]; end
    plot([1 2], r1.aucS(s, [2 1]), '-o', 'Color', c, 'MarkerFaceColor', c); hold on;
end
yline(0.5, 'k:'); xlim([0.6 2.4]); set(gca, 'XTick', [1 2], 'XTickLabel', {'time + exercise', 'EMG + exercise'});
ylabel('per-subject AUC'); title(sprintf('(a) Primary: D %+.3f [%+.3f, %+.3f], p = %.3f', r1.R.mean, r1.R.ci, r1.R.p));
subplot(2, 3, 2);
bar([RES(1).aucP; RES(2).aucP]'); set(gca, 'XTickLabel', {'M1', 'R1', 'M0', 'R0', 'M2'});
yline(0.5, 'k:'); ylim([0.3 1]); ylabel('pooled AUC'); legend('60 s', '120 s', 'Location', 'northwest');
title('(b) M1 EMG+type, R1 time+type, M0 EMG, R0 time, M2 all');
subplot(2, 3, 3);
L1 = r1.lead(:, 1); L2 = r1.lead(:, 2);
cat3 = @(L) [mean(L >= 20 & L <= 180), mean(L > 180), mean(isnan(L) | L < 20)]*100;
bar([cat3(L1); cat3(L2)], 'stacked'); set(gca, 'XTickLabel', {'EMG+exercise', 'time+exercise'});
ylabel('% of trials'); legend('useful (20-180 s)', 'too early', 'late / missed', 'Location', 'southoutside');
title('(c) Alarm outcome per trial');
for e = 1:3
    subplot(2, 3, 3 + e);
    ex = [1 5; 1 3; 7 9]; i = find(trials == ex(e, 1)*100 + ex(e, 2));
    if isempty(i), continue; end
    r = key == trials(i);
    plot(t(r), r1.PS(r, 1), '-', 'Color', cols(1, :), 'LineWidth', 1.5); hold on;
    plot(t(r), r1.PS(r, 2), '-', 'Color', cols(2, :), 'LineWidth', 1.5);
    xline(ET(find(r, 1)) - 60, 'k--'); yline(0.5, 'k:'); ylim([0 1]);
    xlabel('time (s)'); ylabel('P(exhaustion within 60 s)');
    title(sprintf('(%s) S%d T%d (ET %.0f s)', char('c' + e), ex(e, 1), ex(e, 2), ET(find(r, 1))));
    if e == 1, legend('EMG + exercise', 'time + exercise', '60 s before end', 'Location', 'northwest'); end
end
exportgraphics(fig, fullfile(P.figDir, 'F28_exhaustion_warning.png'), 'Resolution', 120);
fprintf('figure saved\n');

function a = auc(score, y)
    y = y(:) == 1; npos = nnz(y); nneg = nnz(~y);
    if npos == 0 || nneg == 0, a = NaN; return; end
    r = tiedrank(score(:));
    a = (sum(r(y)) - npos*(npos + 1)/2)/(npos*nneg);
end

function R = signflip(v)
    v = v(:); v = v(~isnan(v)); n = numel(v);
    signs = 1 - 2*(dec2bin(0:2^n - 1, n) == '1');
    R.mean = mean(v); R.p = mean(abs(signs*v/n) >= abs(R.mean) - 1e-12);
    R.ci = prctile(mean(v(randi(n, n, 10000)), 1), [2.5 97.5]);
end

function s = ternary(c, a, b)
    if c, s = a; else, s = b; end
end
