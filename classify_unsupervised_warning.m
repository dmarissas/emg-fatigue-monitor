% classify_unsupervised_warning.m  (final model, 2026-12-06)
% Exhaustion warning from two fatigue states found WITHOUT labels.
%   Inputs   8 EMG inputs (lib/clf_inputs.m set 'all': MNF, MDF, RMS and RMS/MVC,
%            % of the person's first 20 s, target muscle + mean of the 3 others,
%            15 s trailing mean)
%   Model    k-means, 2 groups (lib/kmeans_fit.m), every 3rd training window;
%            no label and no trial end used; "fatigued" = centre with the lower target MNF
%   Score    d_fresh / (d_fresh + d_fatigued) (lib/kmeans_score.m), 15 s trailing mean
%   Alarm    first window with score >= 0.5 (nearer the fatigued centre), latched
% Test: a new person doing a new exercise (leave one subject out x leave one
% movement type out, 78 folds). The trial end is used only to score the result:
% per-subject AUC for "exhaustion within 60 s" (primary; 120 s secondary) and
% alarm timing (useful 20-180 s before the end). Reference: elapsed time used
% directly as the score (no model). Rules: analysis_plan_v2.md.
% Output: results/final_warning.txt, results/final_warning.mat,
%         results/figures/Fig06_final_warning.png

addpath(fullfile(fileparts(mfilename('fullpath')), 'lib'));
P = fatigue_params(); rng(20261206);
warning('off', 'stats:kmeans:FailedToConvergeRep'); warning('off', 'stats:kmeans:FailedToConverge');

S = load(fullfile(P.featDir, 'features_all.mat')); F = S.features;
keep = F.coverage >= P.minCoverage & ~(F.subject == 5 & F.trial == 10);
F = F(keep, :);
[~, o] = sortrows([F.subject, F.trial, F.t]); F = F(o, :);
subj = F.subject; key = F.subject*100 + F.trial; t = F.t; ET = F.duration; type = ceil(F.trial/2);
[IN, names] = clf_inputs(F{:, 10:37}, F.target, t, key, 'all', P);
an = t >= 20;
IN = IN(an, :); subj = subj(an); key = key(an); t = t(an); ET = ET(an); type = type(an);
n = numel(t); subjects = unique(subj); nS = numel(subjects); trials = unique(key); nT = numel(trials);
kv = round(P.clf.voteSec/(P.winSec*(1 - P.overlap)));
tn = {'flex DA', 'ext DP', 'curl BB', 'abd DM', 'comp DA', 'comp DP'};

% ---- 78 held-out models: without the test person and without the test movement ----
heldOut = cell(13, 6); raw = nan(n, 1);
for s = subjects'
    for m = 1:6
        te = subj == s & type == m; if ~any(te), continue; end
        tr = find(subj ~= s & type ~= m); tr = tr(1:P.clf.knnStep:end);
        mdl = kmeans_fit(IN(tr, :), names, P);
        heldOut{s, m} = mdl;
        raw(te) = kmeans_score(mdl, IN(te, :));
    end
end
PS = [raw, t];                                     % column 1 EMG score, column 2 elapsed time (reference)
for i = 1:nT, r = key == trials(i); PS(r, 1) = movmean(raw(r), [kv-1 0]); end

fid = fopen(fullfile(P.resDir, 'final_warning.txt'), 'w');
out = @(varargin) [fprintf(varargin{:}), fprintf(fid, varargin{:})];
out('Final model: exhaustion warning from 2 fatigue states found without labels (k-means, 8 EMG inputs)\n');
out('Test: new person + new exercise (78 folds), %d windows, %d trials, %d subjects\n', n, nT, nS);
cn = {'EMG (k-means score)', 'elapsed time (reference)'};
H = [60 120]; RES = struct();
for h = 1:numel(H)
    y = double(ET - t <= H(h));
    aucP = [auc(PS(:, 1), y), auc(PS(:, 2), y)];
    aucS = zeros(nS, 2);
    for j = 1:2, aucS(:, j) = arrayfun(@(s) auc(PS(subj == s, j), y(subj == s)), subjects); end
    out('\n===== Exhaustion within %d s (positives %.1f%%) =====\n', H(h), 100*mean(y));
    out('%-26s | pooled AUC | per-subject AUC mean (min-max), above 0.5\n', 'Score');
    for j = 1:2
        out('%-26s | %.3f      | %.3f (%.2f-%.2f), %d of %d\n', cn{j}, aucP(j), mean(aucS(:, j)), ...
            min(aucS(:, j)), max(aucS(:, j)), nnz(aucS(:, j) > 0.5), nS);
    end
    R = signflip(aucS(:, 1) - 0.5);
    out('%s EMG vs chance: mean AUC - 0.5 = %+.3f, 95%% CI [%+.3f, %+.3f], exact sign-flip p = %.4f\n', ...
        ternary(h == 1, 'PRIMARY', 'secondary'), R.mean, R.ci, R.p);
    Rt = signflip(aucS(:, 1) - aucS(:, 2));
    out('  EMG - elapsed time: D = %+.3f [%+.3f, %+.3f], p = %.4f, EMG higher in %d of %d subjects\n', ...
        Rt.mean, Rt.ci, Rt.p, nnz(aucS(:, 1) > aucS(:, 2)), nS);
    aucT = zeros(6, 2);
    out('  AUC per held-out movement type (EMG / time):');
    for m = 1:6
        r = type == m; aucT(m, :) = [auc(PS(r, 1), y(r)), auc(PS(r, 2), y(r))];
        out(' %s %.2f/%.2f;', tn{m}, aucT(m, :));
    end
    out('\n');
    RES(h).H = H(h); RES(h).aucP = aucP; RES(h).aucS = aucS; RES(h).R = R; RES(h).Rt = Rt;
    RES(h).aucT = aucT; RES(h).PS = PS; RES(h).y = y;
end

% ---- alarm ----
lead = nan(nT, 2); share = zeros(nT, 2);
for i = 1:nT
    r = find(key == trials(i)); q = find(PS(r, 1) >= 0.5, 1);
    if ~isempty(q), lead(i, 1) = ET(r(1)) - t(r(q)); end
    f = t(r)./ET(r); share(i, :) = [mean(PS(r(f <= 0.2), 1) >= 0.5), mean(PS(r(f >= 0.8), 1) >= 0.5)];
end
L = lead(:, 1);
out('\nAlarm (score >= 0.5, latched): in %d of %d trials (%.0f%%)\n', nnz(~isnan(L)), nT, 100*mean(~isnan(L)));
out('  useful (20-180 s before the end) %.0f%%, too early (> 180 s) %.0f%%, late (< 20 s) %.0f%%, no alarm %.0f%%\n', ...
    100*mean(L >= 20 & L <= 180), 100*mean(L > 180), 100*mean(L < 20), 100*mean(isnan(L)));
out('  lead before the end: median %.0f s (IQR %.0f-%.0f)\n', median(L, 'omitnan'), prctile(L, [25 75]));
out('  windows in the fatigued state (score >= 0.5): first 20%% of a trial %.0f%%, last 20%% %.0f%% (trial means)\n', ...
    100*mean(share(:, 1), 'omitnan'), 100*mean(share(:, 2), 'omitnan'));   % trials shorter than 100 s have no window in the first 20%
for i = 1:2, RES(i).lead = lead; end
fclose(fid);
save(fullfile(P.resDir, 'final_warning.mat'), 'RES', 'heldOut', 'names', 'subjects', 'trials', 'key', 't', 'ET', 'subj', 'type');   % v7, so Python (scipy) can read it

% ---- figure Fig06 ----
r1 = RES(1);
fig = figure('Visible', 'off', 'Position', [0 0 1300 430]);
subplot(1, 3, 1);
for s = 1:nS, plot([1 2], r1.aucS(s, [2 1]), '-o', 'Color', [0.18 0.46 0.71], 'MarkerFaceColor', [0.18 0.46 0.71]); hold on; end
yline(0.5, 'k:'); xlim([0.6 2.4]); ylim([0.2 1]); set(gca, 'XTick', [1 2], 'XTickLabel', {'elapsed time', 'EMG states'});
ylabel('per-subject AUC (new person, new exercise)');
title(sprintf('(a) Mean %.3f, all %d of %d above 0.5', mean(r1.aucS(:, 1)), nnz(r1.aucS(:, 1) > 0.5), nS));
subplot(1, 3, 2);
bar(r1.aucT); set(gca, 'XTickLabel', tn); yline(0.5, 'k:'); ylim([0.2 1]);
ylabel('AUC'); legend('EMG states', 'elapsed time', 'Location', 'northeast'); title('(b) Per held-out movement');
subplot(1, 3, 3);
Lc = min(L, 600); histogram(Lc, 0:30:630, 'FaceColor', [0.61 0.18 0.37]); hold on;
xline([20 180], 'k--'); xlabel('alarm lead before exhaustion (s; last bar >= 600)'); ylabel('trials');
title(sprintf('(c) Useful %.0f%%, too early %.0f%%, late/none %.0f%%', 100*mean(L >= 20 & L <= 180), ...
    100*mean(L > 180), 100*mean(L < 20 | isnan(L))));
exportgraphics(fig, fullfile(P.figDir, 'Fig06_final_warning.png'), 'Resolution', 120);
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
