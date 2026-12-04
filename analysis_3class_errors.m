% analysis_3class_errors.m  (Step 3i)
% Why are balanced accuracy (0.543) and macro-F1 (0.541) of the 3-level
% model low? Error analysis of the Step 3h app model (E3, ordinal
% logistic, soft vote + never step down; leave-one-subject-out predictions
% from results/step3h_results.mat). Plan: PLAN.md, Step 3i.
%
%   A  per-class precision / recall / F1; how far off the errors are
%      (off by one level vs 0 <-> 2); effect of the output stage
%   B  where the errors are: distance to the nearest reported change of
%      level; scores without the windows close to a change
%   C  ceiling set by the label: a model that knows how far through the
%      trial the person is (t / trial length; impossible live) and how
%      consistently each person reports
%   D  how well the EMG separates each pair of levels (AUC of the model's
%      expected level), across people, within a person, within a trial
%   E  differences between people: a per-person model (train and test on
%      the same subject's other trials) vs the cross-person model; MNF at
%      the moment of each report, per subject
%   F  delay: score against labels shifted in time
%   G  per target muscle and per subject
%
% Outputs: results/step3i_stats.txt, results/step3i_results.mat,
%          results/figures/F21_3class_errors.png

addpath(fullfile(fileparts(mfilename('fullpath')), 'lib'));
P = fatigue_params(); lv = [0 1 2];
logFile = fullfile(P.resDir, 'step3i_stats.txt');
if exist(logFile, 'file'), delete(logFile); end
diary(logFile);
tStart = tic;

%% ---------- data (same rows and order as Step 3h) ----------
S = load(fullfile(P.featDir, 'features_all.mat')); F = S.features;
S2 = load(fullfile(P.proj, P.feat2Dir, 'features_v2.mat')); F2 = S2.features2;
keep = F.coverage >= P.minCoverage;
F = F(keep, :); F2 = F2(keep, :);
[~, o] = sortrows([F.subject, F.trial, F.t]); F = F(o, :); F2 = F2(o, :);
Xfeat = F{:, 10:37}; X2 = F2{:, 5:end};
y = F.label; subj = F.subject; key = F.subject*100 + F.trial; t = F.t; tgt = F.target;
subjects = unique(subj); nS = numel(subjects); n = height(F);
trials = unique(key); nT = numel(trials); subjOfT = floor(trials/100);
[IN, INn] = clf_inputs(Xfeat, tgt, t, key, 'all+v2', P, X2);
R = load(fullfile(P.resDir, 'step3h_results.mat'), 'POST', 'pred', 'SB');
post = R.POST(:, :, 1); yhat = R.pred(:, 1); sbLOSO = R.SB(:, 1);
m0 = class_metrics(y, yhat, lv);
assert(abs(m0.BA - 0.543) < 0.001, 'Step 3h predictions do not match (BA %.3f)', m0.BA);
fprintf('Main set: %d windows, %d trials, %d subjects. Model: Step 3h logistic, BA %.3f, macro-F1 %.3f\n', n, nT, nS, m0.BA, m0.F1);
fprintf('Windows per level: 0 = %.1f%%, 1 = %.1f%%, 2 = %.1f%%\n\n', 100*mean(y == 0), 100*mean(y == 1), 100*mean(y == 2));

% per trial: reported change times and length
o1 = nan(nT, 1); o2 = o1; dur = o1; tStartT = o1;
for i = 1:nT
    r = key == trials(i); tt = t(r); yy = y(r);
    o1(i) = tt(find(yy >= 1, 1)); o2(i) = tt(find(yy >= 2, 1)); dur(i) = tt(end); tStartT(i) = tt(1);
end
rowT = zeros(n, 1); for i = 1:nT, rowT(key == trials(i)) = i; end
dist = min(abs(t - o1(rowT)), abs(t - o2(rowT)));         % s to the nearest reported change

%% ---------- A. per class, size of errors, output stage ----------
fprintf('=== A. Per class (Step 3h logistic, final output) ===\n');
fprintf('level | windows | recall | precision | F1\n');
for k = 1:3, fprintf('  %d   | %6d  | %.3f  | %.3f     | %.3f\n', lv(k), sum(y == lv(k)), m0.recall(k), m0.prec(k), m0.f1(k)); end
fprintf('Macro-F1 = mean of the three F1 = %.3f; BA = mean recall = %.3f\n', m0.F1, m0.BA);
err = yhat ~= y;
fprintf('Errors: %.1f%% of windows. Off by one level: %.1f%% of errors; 0 <-> 2: %.1f%%\n', 100*mean(err), ...
    100*mean(abs(yhat(err) - y(err)) == 1), 100*mean(abs(yhat(err) - y(err)) == 2));
fprintf('Predicted too high: %.1f%% of errors, too low: %.1f%%\n', 100*mean(yhat(err) > y(err)), 100*mean(yhat(err) < y(err)));
fprintf('Mean absolute level error %.3f; quadratic weighted kappa %.3f (0 = chance, 1 = perfect)\n', mean(abs(yhat - y)), qwk(m0.C));
Cn = m0.C./sum(m0.C, 2);
fprintf('Confusion, %% of each reported level (rows 0/1/2, columns predicted 0/1/2):\n');
for k = 1:3, fprintf('  %5.1f %5.1f %5.1f\n', 100*Cn(k, :)); end
[~, cw] = max(post, [], 2); yWin = lv(cw)'; [~, ySoft] = soft_vote(post, key, P);
mw = class_metrics(y, yWin, lv); ms = class_metrics(y, ySoft, lv);
fprintf('Output stage: window BA %.3f F1 %.3f | soft vote BA %.3f F1 %.3f | soft vote + never step down BA %.3f F1 %.3f\n', ...
    mw.BA, mw.F1, ms.BA, ms.F1, m0.BA, m0.F1);
fprintf('Recall by stage (L0/L1/L2): window %.2f/%.2f/%.2f, soft %.2f/%.2f/%.2f, final %.2f/%.2f/%.2f\n', ...
    mw.recall, ms.recall, m0.recall);

%% ---------- B. where the errors are ----------
fprintf('\n=== B. Errors by distance to the nearest reported change of level ===\n');
dEdges = [0 15 30 60 120 Inf]; dLab = {'0-15 s', '15-30 s', '30-60 s', '60-120 s', '> 120 s'};
db = discretize(dist, dEdges);
fprintf('distance  | share of windows | error rate | share of all errors\n');
Bshare = zeros(numel(dLab), 3);
for j = 1:numel(dLab)
    r = db == j;
    Bshare(j, :) = [mean(r), mean(err(r)), sum(err(r))/sum(err)];
    fprintf('%-9s | %5.1f%%           | %5.1f%%     | %5.1f%%\n', dLab{j}, 100*Bshare(j, :));
end
tolBA = zeros(1, 3); tolF1 = tolBA; tolW = [0 30 60];
for j = 1:3
    r = dist > tolW(j); mt = class_metrics(y(r), yhat(r), lv);
    tolBA(j) = mt.BA; tolF1(j) = mt.F1;
end
fprintf('Leaving out windows within 30 s of a change: BA %.3f, F1 %.3f (%.0f%% of windows kept); within 60 s: BA %.3f, F1 %.3f (%.0f%% kept)\n', ...
    tolBA(2), tolF1(2), 100*mean(dist > 30), tolBA(3), tolF1(3), 100*mean(dist > 60));
r = y == 1; fprintf('Level 1 windows: %.0f%% lie within 30 s of a change (level 0 %.0f%%, level 2 %.0f%%)\n', ...
    100*mean(dist(r) <= 30), 100*mean(dist(y == 0) <= 30), 100*mean(dist(y == 2) <= 30));

%% ---------- C. ceiling set by the label ----------
fprintf('\n=== C. Ceiling set by the label ===\n');
frac = (t - tStartT(rowT))./(dur(rowT) - tStartT(rowT));
cutGrid = 0:0.01:1; predO = zeros(n, 1); thrO = zeros(nS, 2);
for f = 1:nS
    tr = subj ~= subjects(f); best = -Inf;
    for a = 1:numel(cutGrid)
        for b = a+1:numel(cutGrid)
            p = (frac(tr) >= cutGrid(a)) + (frac(tr) >= cutGrid(b));
            ba = class_metrics(y(tr), p, lv).BA;
            if ba > best, best = ba; thrO(f, :) = cutGrid([a b]); end
        end
    end
    te = ~tr; predO(te) = (frac(te) >= thrO(f, 1)) + (frac(te) >= thrO(f, 2));
end
mO = class_metrics(y, predO, lv);
sbO = arrayfun(@(s) class_metrics(y(subj == s), predO(subj == s), lv).BA, subjects);
fprintf('Trial-progress oracle (knows t / trial length, two cut points fitted on the other subjects): BA %.3f, F1 %.3f, recall %.2f/%.2f/%.2f\n', ...
    mO.BA, mO.F1, mO.recall);
fprintf('  cut points (median over folds): %.2f and %.2f of the trial\n', median(thrO));
f1 = (o1 - tStartT)./(dur - tStartT); f2 = (o2 - tStartT)./(dur - tStartT);
fprintf('Reported change, as a fraction of the trial: level 1 median %.2f (IQR %.2f-%.2f), level 2 median %.2f (IQR %.2f-%.2f)\n', ...
    median(f1), prctile_s(f1, [25 75]), median(f2), prctile_s(f2, [25 75]));
sd1 = arrayfun(@(s) std(f1(subjOfT == s)), subjects); sd2 = arrayfun(@(s) std(f2(subjOfT == s)), subjects);
fprintf('Same person, different trials: SD of the level 1 fraction %.2f, level 2 fraction %.2f (median over subjects)\n', median(sd1), median(sd2));
lenL1 = o2 - o1;
fprintf('Level 1 lasts %.0f s median (IQR %.0f-%.0f); %.0f%% of trials have a level 1 stage shorter than 30 s\n', ...
    median(lenL1), prctile_s(lenL1, [25 75]), 100*mean(lenL1 < 30));

%% ---------- D. separability of each pair of levels ----------
fprintf('\n=== D. How well the model''s expected level (P1 + 2*P2, 15 s mean) separates each pair: AUC ===\n');
k15 = round(P.clf.voteSec/(P.winSec*(1 - P.overlap)));
sc = post*lv'; sc = movmean_trial(sc, key, k15);
pairs = [0 1; 1 2; 0 2]; pairName = {'0 vs 1', '1 vs 2', '0 vs 2'};
AUC = nan(3, 3);   % pair x (across people, within person, within trial)
for p = 1:3
    a = y == pairs(p, 1); b = y == pairs(p, 2);
    AUC(p, 1) = auc(sc(b), sc(a));
    AUC(p, 2) = median(arrayfun(@(s) auc(sc(b & subj == s), sc(a & subj == s)), subjects), 'omitnan');
    AUC(p, 3) = median(arrayfun(@(k) auc(sc(b & key == k), sc(a & key == k)), trials), 'omitnan');
    fprintf('%s: all windows pooled %.3f | within a person (median of 13) %.3f | within a trial (median of 146) %.3f\n', ...
        pairName{p}, AUC(p, :));
end
fprintf('Same for single inputs (within a trial, median AUC; > 0.5 = the higher level has the higher value):\n');
showIn = {'T_MNFrel', 'T_MDFrel', 'H_MNFrel', 'H_MDFrel', 'T_logRMSrel', 'H_logRMSrel', 'H_ZCrel', 'T_FI5rel'};
AUCin = nan(numel(showIn), 3);
for j = 1:numel(showIn)
    c = find(strcmp(INn, showIn{j})); if isempty(c), continue; end
    for p = 1:3
        a = y == pairs(p, 1); b = y == pairs(p, 2);
        AUCin(j, p) = median(arrayfun(@(k) auc(IN(b & key == k, c), IN(a & key == k, c)), trials), 'omitnan');
    end
    fprintf('  %-12s 0 vs 1 %.3f | 1 vs 2 %.3f | 0 vs 2 %.3f\n', showIn{j}, AUCin(j, :));
end

%% ---------- E. differences between people ----------
fprintf('\n=== E. Differences between people ===\n');
cf = fullfile(P.resDir, 'step3i_within.mat');
if exist(cf, 'file')
    load(cf, 'predW', 'nFail');
else
    spec = struct('family', 'Logistic', 'name', 'Logistic, ordinal', 'opt', struct('type', 'ordinal'));
    predW = nan(n, 1); nFail = 0;
    for i = 1:nT
        s = subjOfT(i); te = key == trials(i); tr = subj == s & ~te;
        idx = find(tr); idx = idx(1:P.clf.knnStep:end);
        try
            lastwarn('');
            mdl = fit_model(spec, IN(idx, :), y(idx), lv);
            [~, pp] = predict_model(mdl, IN(te, :));
            predW(te) = soft_vote(pp, key(te), P);
        catch
            nFail = nFail + 1;
        end
    end
    save(cf, 'predW', 'nFail');
end
ok = ~isnan(predW);
mW = class_metrics(y(ok), predW(ok), lv);
sbW = arrayfun(@(s) class_metrics(y(subj == s & ok), predW(subj == s & ok), lv).BA, subjects);
mL = class_metrics(y(ok), yhat(ok), lv);
fprintf('Per-person model (ordinal logistic, E3, trained on the same subject''s other trials; %d of %d trials could not be fitted):\n', nFail, nT);
fprintf('  BA %.3f, F1 %.3f, recall %.2f/%.2f/%.2f  vs cross-person model on the same windows BA %.3f, F1 %.3f\n', ...
    mW.BA, mW.F1, mW.recall, mL.BA, mL.F1);
d = sbW - sbLOSO;
fprintf('  per subject: per-person better in %d of %d, median diff %+.3f, sign test p = %.3f\n', sum(d > 0), nS, median(d, 'omitnan'), sign_test(d));
% MNF the model sees (15 s trailing mean) at the moment of each report
cM = find(strcmp(INn, 'T_MNFrel'));
mnfAt = nan(nT, 2);
for i = 1:nT
    r = find(key == trials(i)); tt = t(r);
    mnfAt(i, 1) = IN(r(find(tt >= o1(i), 1)), cM); mnfAt(i, 2) = IN(r(find(tt >= o2(i), 1)), cM);
end
fprintf('Target MNF (%% of start) at the first level 1 report: median %.1f, IQR %.1f-%.1f, 10th-90th %.1f-%.1f\n', ...
    median(mnfAt(:, 1)), prctile_s(mnfAt(:, 1), [25 75]), prctile_s(mnfAt(:, 1), [10 90]));
fprintf('Target MNF at the first level 2 report: median %.1f, IQR %.1f-%.1f, 10th-90th %.1f-%.1f\n', ...
    median(mnfAt(:, 2)), prctile_s(mnfAt(:, 2), [25 75]), prctile_s(mnfAt(:, 2), [10 90]));
fprintf('Trials where MNF at the level 2 report is still above the median MNF at the level 1 report: %d of %d\n', ...
    sum(mnfAt(:, 2) > median(mnfAt(:, 1))), nT);
smed = arrayfun(@(s) median(mnfAt(subjOfT == s, 1)), subjects);
fprintf('Per-subject median MNF at the level 1 report ranges from %.1f to %.1f\n', min(smed), max(smed));

%% ---------- F. delay ----------
fprintf('\n=== F. Score against labels shifted in time (positive shift = compare with the label from that many s earlier) ===\n');
lags = -60:5:60; baLag = zeros(size(lags)); hop = P.winSec*(1 - P.overlap);
for j = 1:numel(lags)
    L = round(lags(j)/hop); yy = nan(n, 1);
    for i = 1:nT
        r = find(key == trials(i)); src = (1:numel(r))' - L; okr = src >= 1 & src <= numel(r);
        yy(r(okr)) = y(r(src(okr)));
    end
    v = ~isnan(yy); baLag(j) = class_metrics(yy(v), yhat(v), lv).BA;
end
[bMax, jMax] = max(baLag);
fprintf('BA at shift 0: %.3f; best %.3f at %+d s. ', baLag(lags == 0), bMax, lags(jMax));
fprintf('(Inputs are a 15 s trailing mean and the vote another 15 s, so the output trails the EMG by about 15 s.)\n');
fprintf('  shift (s): %s\n  BA      : %s\n', sprintf('%6d', lags), sprintf('%6.3f', baLag));

%% ---------- G. per target muscle and per subject ----------
fprintf('\n=== G. By target muscle and by subject ===\n');
for k = 1:4
    r = tgt == k; mk = class_metrics(y(r), yhat(r), lv);
    fprintf('%s (%d trials): BA %.3f, F1 %.3f, recall %.2f/%.2f/%.2f\n', P.short{k}, numel(unique(key(r))), mk.BA, mk.F1, mk.recall);
end
fprintf('Per subject BA (cross-person / per-person / oracle):\n');
for f = 1:nS, fprintf('  S%-2d %.3f / %.3f / %.3f\n', subjects(f), sbLOSO(f), sbW(f), sbO(f)); end

%% ---------- figure F21 ----------
grey = [0.5 0.5 0.5]; blue = [0.22 0.49 0.72]; orange = [0.93 0.55 0.16]; green = [0.30 0.69 0.29];
fig = figure('Visible', 'off', 'Position', [0 0 1700 950]);
tl = tiledlayout(fig, 2, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
% 1 confusion
ax = nexttile; imagesc(ax, 100*Cn, [0 100]); colormap(ax, flipud(gray(256))*0.85 + 0.15); axis(ax, 'square');
for i = 1:3, for j = 1:3
    text(ax, j, i, sprintf('%.0f%%\n(%d)', 100*Cn(i, j), m0.C(i, j)), 'HorizontalAlignment', 'center', ...
        'Color', ternary(Cn(i, j) > 0.5, 'w', 'k'), 'FontSize', 10);
end, end
set(ax, 'XTick', 1:3, 'XTickLabel', {'0 fresh', '1 tired', '2 fatigued'}, 'YTick', 1:3, 'YTickLabel', {'0 fresh', '1 tired', '2 fatigued'});
xlabel(ax, 'Predicted'); ylabel(ax, 'Reported');
title(ax, sprintf('A. Confusion (row %%). F1 = %.2f / %.2f / %.2f', m0.f1), 'FontWeight', 'normal');
% 2 errors by distance
ax = nexttile; b = bar(ax, 100*Bshare(:, [1 3]), 'grouped'); b(1).FaceColor = [0.75 0.75 0.75]; b(2).FaceColor = orange;
hold(ax, 'on'); yyaxis(ax, 'right'); plot(ax, 1:numel(dLab), 100*Bshare(:, 2), 'k-o', 'LineWidth', 1.5, 'MarkerFaceColor', 'k');
ylabel(ax, 'Error rate in the bin (%)'); ylim(ax, [0 100]); ax.YAxis(2).Color = 'k'; yyaxis(ax, 'left'); hold(ax, 'off');
set(ax, 'XTick', 1:numel(dLab), 'XTickLabel', dLab); ylabel(ax, '% of windows / % of errors'); grid(ax, 'on'); ylim(ax, [0 35]);
legend(ax, {'share of windows', 'share of errors', 'error rate'}, 'Location', 'northeast');
xlabel(ax, 'Distance to the nearest reported change of level');
title(ax, sprintf('B. Errors pile up near the reported changes (BA %.2f -> %.2f without \\pm30 s)', m0.BA, tolBA(2)), 'FontWeight', 'normal');
% 3 AUC
ax = nexttile; b = bar(ax, AUC, 'grouped'); b(1).FaceColor = grey; b(2).FaceColor = blue; b(3).FaceColor = green;
yline(ax, 0.5, ':', 'chance'); ylim(ax, [0.4 1]); grid(ax, 'on');
set(ax, 'XTick', 1:3, 'XTickLabel', pairName); ylabel(ax, 'AUC of the model''s expected level');
legend(ax, {'across people', 'within a person', 'within a trial'}, 'Location', 'northoutside', 'Orientation', 'horizontal');
title(ax, 'D. Level 1 vs level 2 is the hardest pair', 'FontWeight', 'normal');
% 4 per subject: cross vs per-person vs oracle
ax = nexttile; hold(ax, 'on');
for f = 1:nS, plot(ax, [1 2], [sbLOSO(f) sbW(f)], '-', 'Color', [0.8 0.8 0.8]); end
plot(ax, ones(nS, 1), sbLOSO, 'o', 'Color', blue, 'MarkerFaceColor', blue);
plot(ax, 2*ones(nS, 1), sbW, 's', 'Color', orange, 'MarkerFaceColor', orange);
plot(ax, 3*ones(nS, 1), sbO, 'd', 'Color', grey, 'MarkerFaceColor', grey);
plot(ax, [0.7 1.3], m0.BA*[1 1], 'k-', 'LineWidth', 2); plot(ax, [1.7 2.3], mW.BA*[1 1], 'k-', 'LineWidth', 2);
plot(ax, [2.7 3.3], mO.BA*[1 1], 'k-', 'LineWidth', 2);
yline(ax, 1/3, ':', 'chance'); hold(ax, 'off'); grid(ax, 'on'); xlim(ax, [0.5 3.5]); ylim(ax, [0.2 1]);
set(ax, 'XTick', 1:3, 'XTickLabel', {'cross-person (app)', 'per-person model', 'trial-progress oracle'});
ylabel(ax, 'BA per subject (line = pooled)');
title(ax, 'E/C. A per-person model does not help; even the oracle is far from 1', 'FontWeight', 'normal');
% 5 lag scan
ax = nexttile; plot(ax, lags, baLag, 'k-o', 'LineWidth', 1.5, 'MarkerFaceColor', 'k'); grid(ax, 'on');
xline(ax, 0, ':'); xlabel(ax, 'Label shift (s; positive = label from earlier)'); ylabel(ax, 'BA');
title(ax, sprintf('F. Delay: best BA %.3f at %+d s', bMax, lags(jMax)), 'FontWeight', 'normal');
% 6 MNF at the reports, per subject
ax = nexttile; hold(ax, 'on');
for f = 1:nS
    r = subjOfT == subjects(f);
    plot(ax, f - 0.15 + 0.1*rand(sum(r), 1), mnfAt(r, 1), '.', 'Color', [1.00 0.75 0.00], 'MarkerSize', 12);
    plot(ax, f + 0.15 + 0.1*rand(sum(r), 1), mnfAt(r, 2), '.', 'Color', [0.89 0.10 0.11], 'MarkerSize', 12);
end
yline(ax, 100, ':'); hold(ax, 'off'); grid(ax, 'on'); xlim(ax, [0.5 nS + 0.5]);
set(ax, 'XTick', 1:nS, 'XTickLabel', arrayfun(@(s) sprintf('S%d', s), subjects, 'UniformOutput', false));
ylabel(ax, 'Target MNF at the report (% of start)');
legend(ax, {'first level 1 report', 'first level 2 report'}, 'Location', 'southwest');
title(ax, 'E. MNF at the moment of each report varies widely', 'FontWeight', 'normal');
title(tl, 'F21. Why the 3-level model reaches only BA 0.54 / macro-F1 0.54');
exportgraphics(fig, fullfile(P.figDir, 'F21_3class_errors.png'), 'Resolution', 150); close(fig);

save(fullfile(P.resDir, 'step3i_results.mat'), 'm0', 'mw', 'ms', 'Bshare', 'tolBA', 'tolF1', 'mO', 'sbO', 'thrO', 'f1', 'f2', ...
    'AUC', 'AUCin', 'showIn', 'mW', 'sbW', 'mnfAt', 'lags', 'baLag');
fprintf('\nDone in %.1f min.\n', toc(tStart)/60);
diary off;

%% ---------- local functions ----------
function a = auc(pos, neg)
% probability that a random positive scores higher than a random negative (ties count half)
    pos = pos(~isnan(pos)); neg = neg(~isnan(neg));
    if isempty(pos) || isempty(neg), a = NaN; return; end
    r = tiedrank([pos(:); neg(:)]);
    a = (sum(r(1:numel(pos))) - numel(pos)*(numel(pos) + 1)/2)/(numel(pos)*numel(neg));
end

function k = qwk(C)
    K = size(C, 1); [i, j] = ndgrid(1:K, 1:K); W = (i - j).^2/(K - 1)^2;
    E = sum(C, 2)*sum(C, 1)/sum(C(:));
    k = 1 - sum(W(:).*C(:))/sum(W(:).*E(:));
end

function y = movmean_trial(x, key, k)
    y = x; [~, ~, g] = unique(key);
    for i = 1:max(g), r = g == i; y(r) = movmean(x(r), [k-1 0]); end
end

function q = prctile_s(x, p)
    x = sort(x(~isnan(x))); q = interp1(linspace(0, 100, numel(x)), x, p);
end

function p = sign_test(d)
    d = d(~isnan(d) & d ~= 0); n = numel(d); k = min(sum(d > 0), sum(d < 0));
    if n == 0, p = 1; return; end
    p = min(1, 2*sum(arrayfun(@(i) nchoosek(n, i), 0:k))/2^n);
end

function v = ternary(c, a, b)
    if c, v = a; else, v = b; end
end
