% classify_exhaustion_newex.m  (Step N6b)
% Exhaustion warning for an exercise the model has never seen: leave one
% movement type out x leave one subject out. Rules fixed in analysis_plan_v2.md
% (Step N6b) before this run. Same data, target, model and smoothing as
% classify_exhaustion.m (Step N6).
%
%   N-EMG   E3 (22 EMG inputs)              candidate
%   N-TIME  log elapsed time                 reference
%   N-BOTH  E3 + log time                    descriptive
%   Primary per-subject AUC, D = AUC(N-EMG) - AUC(N-TIME), exact sign-flip test
%
% Output: results/stepN6b_newex.txt, results/stepN6b_newex.mat,
%         results/figures/F29_exhaustion_new_exercise.png

addpath(fullfile(fileparts(mfilename('fullpath')), 'lib'));
P = fatigue_params(); rng(20261202);

S = load(fullfile(P.featDir, 'features_all.mat')); F = S.features;
S2 = load(fullfile(P.proj, P.feat2Dir, 'features_v2.mat')); F2 = S2.features2;
keep = F.coverage >= P.minCoverage & ~(F.subject == 5 & F.trial == 10);
F = F(keep, :); F2 = F2(keep, :);
[~, o] = sortrows([F.subject, F.trial, F.t]); F = F(o, :); F2 = F2(o, :);
Xfeat = F{:, 10:37}; X2 = F2{:, 5:end};
subj = F.subject; key = F.subject*100 + F.trial; t = F.t; ET = F.duration; type = ceil(F.trial/2);
IN = clf_inputs(Xfeat, F.target, t, key, 'all+v2', P, X2);
INt = clf_inputs(Xfeat, F.target, t, key, 'time', P);
an = t >= 20;
IN = IN(an, :); INt = INt(an, :); subj = subj(an); key = key(an); t = t(an); ET = ET(an); type = type(an);
n = numel(t); subjects = unique(subj); nS = numel(subjects); trials = unique(key); nT = numel(trials);

spec = struct('family', 'LogisticL2', 'name', 'ridge logistic', 'opt', struct('lambda', 1e-4));
M = struct('name', {'N-EMG (EMG only)', 'N-TIME (time only)', 'N-BOTH (EMG + time)'}, 'X', {IN, INt, [IN INt]});
nM = numel(M); H = [60 120];
N6 = load(fullfile(P.resDir, 'stepN6_exhaustion.mat'), 'RES');
tn = {'flex DA', 'ext DP', 'curl BB', 'abd DM', 'comp DA', 'comp DP'};

fid = fopen(fullfile(P.resDir, 'stepN6b_newex.txt'), 'w');
out = @(varargin) [fprintf(varargin{:}), fprintf(fid, varargin{:})];
out('Step N6b: exhaustion warning for a NEW exercise (leave one movement type out x leave one subject out)\n');
out('%d windows, %d trials, %d subjects\n', n, nT, nS);
k = round(P.clf.voteSec/(P.winSec*(1 - P.overlap)));
RES = struct();
for h = 1:numel(H)
    y = double(ET - t <= H(h));
    PR = nan(n, nM);
    for s = subjects'
        for m = 1:6
            te = subj == s & type == m; if ~any(te), continue; end
            idx = find(subj ~= s & type ~= m); idx = idx(1:P.clf.knnStep:end);
            for j = 1:nM
                mdl = fit_model(spec, M(j).X(idx, :), y(idx), [0 1]);
                [~, post] = predict_model(mdl, M(j).X(te, :));
                PR(te, j) = post(:, 2);
            end
        end
    end
    PS = PR;
    for i = 1:nT, r = key == trials(i); PS(r, :) = movmean(PR(r, :), [k-1 0], 1); end

    aucP = arrayfun(@(j) auc(PS(:, j), y), 1:nM);
    aucS = zeros(nS, nM);
    for j = 1:nM, aucS(:, j) = arrayfun(@(s) auc(PS(subj == s, j), y(subj == s)), subjects); end
    out('\n===== Horizon %d s (positives %.1f%%) =====\n', H(h), 100*mean(y));
    out('%-22s | pooled AUC | per-subject AUC mean (min-max)\n', 'Model (new exercise)');
    for j = 1:nM
        out('%-22s | %.3f      | %.3f (%.2f-%.2f)\n', M(j).name, aucP(j), mean(aucS(:, j)), min(aucS(:, j)), max(aucS(:, j)));
    end
    R = signflip(aucS(:, 1) - aucS(:, 2));
    out('%s N-EMG - N-TIME: D = %+.3f, 95%% CI [%+.3f, %+.3f], exact sign-flip p = %.4f, EMG better in %d of %d subjects\n', ...
        ternary(h == 1, 'PRIMARY', 'secondary'), R.mean, R.ci, R.p, nnz(aucS(:, 1) > aucS(:, 2)), nS);
    Rb = signflip(aucS(:, 3) - aucS(:, 1));
    out('  N-BOTH - N-EMG (does time add to EMG?): D = %+.3f [%+.3f, %+.3f]\n', Rb.mean, Rb.ci);
    % loss from known to new exercise (N6: M1 EMG+type, R1 time+type)
    K = N6.RES(h);
    out('  Known exercise (N6): EMG+type pooled %.3f / per-subject %.3f;  time+type %.3f / %.3f\n', ...
        K.aucP(1), mean(K.aucS(:, 1)), K.aucP(2), mean(K.aucS(:, 2)));
    out('  New exercise (N6b):  EMG       pooled %.3f / per-subject %.3f;  time      %.3f / %.3f\n', ...
        aucP(1), mean(aucS(:, 1)), aucP(2), mean(aucS(:, 2)));
    Rx = signflip(aucS(:, 1) - K.aucS(:, 2));
    out('  New-exercise EMG vs known-exercise time+type: D = %+.3f [%+.3f, %+.3f]\n', Rx.mean, Rx.ci);
    out('  AUC per held-out movement type (EMG / time):');
    aucT = zeros(6, nM);
    for m = 1:6
        r = type == m; aucT(m, :) = arrayfun(@(j) auc(PS(r, j), y(r)), 1:nM);
        out(' %s %.2f/%.2f;', tn{m}, aucT(m, 1), aucT(m, 2));
    end
    out('\n');
    lead = nan(nT, nM);
    for i = 1:nT
        r = find(key == trials(i));
        for j = 1:nM
            q = find(PS(r, j) >= 0.5, 1);
            if ~isempty(q), lead(i, j) = ET(r(1)) - t(r(q)); end
        end
    end
    out('  Alarm (smoothed P >= 0.5, latched):\n');
    for j = 1:nM
        L = lead(:, j);
        out('    %-22s useful %3.0f%%, too early %3.0f%%, late/missed %3.0f%%, median lead %.0f s\n', M(j).name, ...
            100*mean(L >= 20 & L <= 180), 100*mean(L > 180), 100*mean(isnan(L) | L < 20), median(L, 'omitnan'));
    end
    RES(h).H = H(h); RES(h).aucP = aucP; RES(h).aucS = aucS; RES(h).R = R; RES(h).Rb = Rb; RES(h).Rx = Rx;
    RES(h).aucT = aucT; RES(h).lead = lead; RES(h).PS = PS; RES(h).y = y;
end
fclose(fid);
save(fullfile(P.resDir, 'stepN6b_newex.mat'), 'RES', 'M', 'subjects', 'trials', 'key', 't', 'ET', 'subj', 'type');

% ---- figure F29 ----
r1 = RES(1); K = N6.RES(1);
fig = figure('Visible', 'off', 'Position', [0 0 1300 450]);
subplot(1, 3, 1);
for s = 1:nS
    c = [0 0.45 0.74]; if r1.aucS(s, 1) < r1.aucS(s, 2), c = [0.85 0.33 0.1]; end
    plot([1 2], r1.aucS(s, [2 1]), '-o', 'Color', c, 'MarkerFaceColor', c); hold on;
end
yline(0.5, 'k:'); xlim([0.6 2.4]); ylim([0.2 1]); set(gca, 'XTick', [1 2], 'XTickLabel', {'time', 'EMG'});
ylabel('per-subject AUC (new exercise)');
title(sprintf('(a) New exercise: D %+.3f [%+.3f, %+.3f], p = %.4f', r1.R.mean, r1.R.ci, r1.R.p));
subplot(1, 3, 2);
bar([mean(K.aucS(:, 1)) mean(K.aucS(:, 2)); mean(r1.aucS(:, 1)) mean(r1.aucS(:, 2))]);
set(gca, 'XTickLabel', {'known exercise', 'new exercise'}); yline(0.5, 'k:'); ylim([0.3 0.9]);
ylabel('per-subject AUC, mean'); legend('EMG', 'time', 'Location', 'northeast');
title('(b) What is lost when the exercise is new');
subplot(1, 3, 3);
bar(r1.aucT(:, 1:2)); set(gca, 'XTickLabel', tn); yline(0.5, 'k:'); ylim([0.2 1]);
ylabel('AUC'); legend('EMG', 'time', 'Location', 'northeast'); title('(c) Per held-out movement type');
exportgraphics(fig, fullfile(P.figDir, 'F29_exhaustion_new_exercise.png'), 'Resolution', 120);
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
