% classify_svm.m  (Step 3h)
% True support vector machines next to logistic regression for the
% 3-level task (0 fresh / 1 getting tired / 2 fatigued), EMG only.
% Plan: PLAN.md, Step 3h. Everything below is fixed before the run.
% (The first run, 2026-12-02, also scored a 2-class task; that task was
% dropped the same day and is no longer computed or reported.)
%
%   Inputs     E3 'all+v2' (22) from lib/clf_inputs.m, no elapsed time
%   Models     Logistic    ordinal logistic regression, no setting
%              Linear SVM  hinge loss, SMO, box constraint C in {0.1, 1}
%              RBF SVM     hinge loss, SMO, gamma = 1/p, C in {0.1, 1, 10}
%              SVMs: one-vs-one; SVM scores -> softmax so the soft vote can
%              average them (lib/predict_model.m)
%              Time only   ordinal logistic on log(elapsed time), REFERENCE
%   Output     15 s soft vote + never step down (fixed)
%   Protocol   outer: leave one subject out (13 folds) = honest score
%              inner: grouped 4-fold CV over the 12 training subjects picks
%              C (SVMs) by balanced accuracy
%              training rows: every 3rd window (windows overlap 50%)
%   App model  ordinal logistic, E3, soft vote + never step down, fitted on
%              all 13 subjects -> archive/selfreport_classifier/app/fatigue_model_3class.mat (not used by the app)
%
% Folds are cached in results/step3h_cache, so a stopped run resumes.
% Set MAXFOLDS = 1 before running for a quick check of fold 1 only.
% Outputs: results/step3h_stats.txt, results/step3h_results.mat,
%          results/figures/F20_svm.png, archive/selfreport_classifier/app/fatigue_model_3class.mat

addpath(fullfile(fileparts(mfilename('fullpath')), 'lib'));
if ~exist('MAXFOLDS', 'var'), MAXFOLDS = Inf; end
P = fatigue_params(); lv = [0 1 2];
cacheDir = fullfile(P.resDir, 'step3h_cache'); if ~exist(cacheDir, 'dir'), mkdir(cacheDir); end
logFile = fullfile(P.resDir, ternary(isinf(MAXFOLDS), 'step3h_stats.txt', 'step3h_check.txt'));
if exist(logFile, 'file'), delete(logFile); end
diary(logFile);
tStart = tic;

%% ---------- data (same rows and order as Steps 3b-3g) ----------
S = load(fullfile(P.featDir, 'features_all.mat')); F = S.features;
S2 = load(fullfile(P.proj, P.feat2Dir, 'features_v2.mat')); F2 = S2.features2;
keep = F.coverage >= P.minCoverage;
F = F(keep, :); F2 = F2(keep, :);
[~, o] = sortrows([F.subject, F.trial, F.t]); F = F(o, :); F2 = F2(o, :);
Xfeat = F{:, 10:37}; X2 = F2{:, 5:end};
y = F.label; subj = F.subject; key = F.subject*100 + F.trial; t = F.t;
subjects = unique(subj); nS = numel(subjects); n = height(F);
trials = unique(key); nT = numel(trials);
dur = arrayfun(@(k) max(t(key == k)), trials);
durRow = zeros(n, 1); for i = 1:nT, durRow(key == trials(i)) = dur(i); end
fprintf('Main set: %d windows, %d trials, %d subjects\n', n, nT, nS);

%% ---------- inputs and configurations ----------
setLabel = 'E3 all+v2';
[IN, INn] = clf_inputs(Xfeat, F.target, t, key, 'all+v2', P, X2);
INt = clf_inputs(Xfeat, F.target, t, key, 'time', P);
assert(~any(contains(lower(INn), 'time')), 'time input found in %s', setLabel);
assert(all(isfinite(IN(:))), 'non-finite inputs in %s', setLabel);
modelName = {'Logistic', 'Linear SVM', 'RBF SVM', 'Time only (reference)'};
nM = numel(modelName);
cfg = struct('model', {}, 'spec', {}, 'label', {});
addc = @(cfg, m, fam, opt, lab) [cfg, struct('model', m, 'spec', struct('family', fam, 'name', lab, 'opt', opt), 'label', lab)];
cfg = addc(cfg, 1, 'Logistic', struct('type', 'ordinal'), 'Logistic');
for Cv = [0.1 1],    cfg = addc(cfg, 2, 'SVMlin', struct('C', Cv), sprintf('Linear SVM, C %g', Cv)); end
for Cv = [0.1 1 10], cfg = addc(cfg, 3, 'SVMrbf', struct('C', Cv), sprintf('RBF SVM, C %g', Cv)); end
cfg = addc(cfg, 4, 'Logistic', struct('type', 'ordinal'), 'Time only, logistic');
nCfg = numel(cfg); cfgModel = [cfg.model]';
isTimeCfg = cfgModel == 4;
step = P.clf.knnStep;
fprintf('%d configurations (%s); output: soft vote + never step down\n\n', nCfg, strjoin({cfg.label}, '; '));
Xof = @(c) ternary(isTimeCfg(c), INt, IN);

%% ---------- A. nested leave-one-subject-out ----------
POST = nan(n, 3, nCfg);                         % outer class probabilities, every configuration
IB3 = nan(nS, nCfg);                            % inner BA
nF = min(nS, MAXFOLDS);
for f = 1:nF
    cf = fullfile(cacheDir, sprintf('fold_%02d.mat', f));
    te = subj == subjects(f); tr = ~te;
    if exist(cf, 'file')
        C = load(cf, 'ib3', 'post');
        fprintf('fold %2d (subject %2d): loaded from cache\n', f, subjects(f));
    else
        tf = tic;
        inner = setdiff(subjects, subjects(f));
        grp = mod(0:numel(inner)-1, 4)' + 1;
        PIN = nan(n, 3, nCfg);
        for q = 1:4
            b = ismember(subj, inner(grp == q)); a = tr & ~b;
            assert(~any(a & te) && ~any(b & te), 'leakage: held-out subject inside the inner loop');
            PIN(b, :, :) = fit_predict(1:nCfg, a, b, y, lv, cfg, Xof, step);
        end
        C = struct(); C.ib3 = zeros(1, nCfg);
        for c = 1:nCfg, C.ib3(c) = class_metrics(y(tr), soft_vote(PIN(tr, :, c), key(tr), P), lv).BA; end
        C.post = {fit_predict(1:nCfg, tr, te, y, lv, cfg, Xof, step)};
        C.minutes = toc(tf)/60;
        save(cf, '-struct', 'C');
        fprintf('fold %2d (subject %2d): done in %.1f min (%.0f min so far)\n', f, subjects(f), C.minutes, toc(tStart)/60);
    end
    POST(te, :, :) = C.post{1}; IB3(f, :) = C.ib3;
end
if nF < nS
    fprintf('\nQuick check (%d fold): outer BA of every configuration on subject %d\n', nF, subjects(1));
    te = subj == subjects(1);
    for c = 1:nCfg
        fprintf('  %-26s %.3f (inner %.3f)\n', cfg(c).label, ...
            class_metrics(y(te), soft_vote(POST(te, :, c), key(te), P), lv).BA, IB3(1, c));
    end
    diary off; return;
end

%% ---------- A. picks and honest scores ----------
pick3 = zeros(nS, nM); pred = zeros(n, nM);
for f = 1:nS
    te = subj == subjects(f);
    for m = 1:nM
        ok = find(cfgModel == m);
        [~, i] = max(IB3(f, ok)); c = ok(i); pick3(f, m) = c;
        pred(te, m) = soft_vote(POST(te, :, c), key(te), P);
    end
end

fprintf('\n=== A1. C chosen by the inner loop (per outer fold) ===\n');
for m = 2:3
    fprintf('%-11s %s\n', modelName{m}, strjoin(arrayfun(@(c) cfg(c).label(numel(modelName{m})+3:end), pick3(:, m)', 'UniformOutput', false), ', '));
end

SB = zeros(nS, nM); MT = cell(1, nM);
for m = 1:nM
    MT{m} = class_metrics(y, pred(:, m), lv);
    SB(:, m) = arrayfun(@(s) class_metrics(y(subj == s), pred(subj == s, m), lv).BA, subjects);
end

fprintf('\n=== A2. Honest scores (leave one subject out; chance BA 0.333) ===\n');
fprintf('%-22s | BA    | macro-F1 | recall L0/L1/L2    | per-subject BA (SD) | vs Logistic         | vs time only\n', 'Model');
for m = 1:nM
    d1 = SB(:, m) - SB(:, 1); d4 = SB(:, m) - SB(:, 4);
    fprintf('%-22s | %.3f | %.3f    | %.2f / %.2f / %.2f | %.3f (%.3f)       | %2d/13 %+.3f p=%.2f | %2d/13 %+.3f p=%.2f\n', ...
        modelName{m}, MT{m}.BA, MT{m}.F1, MT{m}.recall, mean(SB(:, m)), std(SB(:, m)), ...
        sum(d1 > 0), median(d1), sign_test(d1), sum(d4 > 0), median(d4), sign_test(d4));
end
fprintf('Confusion matrix, Logistic (rows = reported 0/1/2, columns = predicted 0/1/2):\n');
disp(MT{1}.C);
fprintf('Confusion matrix, RBF SVM:\n'); disp(MT{3}.C);
R3e = load(fullfile(P.resDir, 'step3e_results.mat'), 'mP');
fprintf('(Step 3e whole nested search over 219 candidates: BA %.3f)\n', R3e.mP.BA);

fprintf('\nEvery configuration, outer BA (transparency only; do not pick from this list):\n');
baCfg = zeros(nCfg, 1);
for c = 1:nCfg
    baCfg(c) = class_metrics(y, soft_vote(POST(:, :, c), key, P), lv).BA;
    fprintf('  %-26s %.3f\n', cfg(c).label, baCfg(c));
end

%% ---------- B. duration shift ----------
fprintf('\n=== B. Duration shift: train on the shorter (longer) half of the training trials, test on the held-out subject''s longer (shorter) trials ===\n');
cf = fullfile(cacheDir, 'shift.mat');
if exist(cf, 'file')
    S = load(cf, 'predShift', 'maskShift'); predShift = S.predShift{1}; maskShift = S.maskShift;
else
    predShift = zeros(n, nM, 2); maskShift = false(n, 2);
    for f = 1:nS
        te = subj == subjects(f); tr = ~te;
        thr = median(dur(floor(trials/100) ~= subjects(f)));
        for dr = 1:2
            if dr == 1, a = tr & durRow <= thr; b = te & durRow > thr; else, a = tr & durRow > thr; b = te & durRow <= thr; end
            if ~any(b), continue; end
            maskShift(b, dr) = true;
            for m = 1:nM
                predShift(b, m, dr) = soft_vote(fit_predict(pick3(f, m), a, b, y, lv, cfg, Xof, step), key(b), P);
            end
        end
        fprintf('  shift fold %d done (%.0f min so far)\n', f, toc(tStart)/60);
    end
    S = struct('predShift', {{predShift}}, 'maskShift', maskShift); save(cf, '-struct', 'S');
end
B2 = zeros(nM, 3);
fprintf('%-22s | normal | short->long | long->short | mean drop\n', 'Model');
for m = 1:nM
    B2(m, 1) = MT{m}.BA;
    for dr = 1:2, r = maskShift(:, dr); B2(m, dr+1) = class_metrics(y(r), predShift(r, m, dr), lv).BA; end
    fprintf('%-22s | %.3f  | %.3f       | %.3f       | %+.3f\n', modelName{m}, B2(m, :), mean(B2(m, 2:3)) - B2(m, 1));
end

%% ---------- C. onset timing ----------
fprintf('\n=== C. Onset error per trial (first predicted level >= L minus first reported level >= L; negative = early) ===\n');
fprintf('%-22s | onset   | median err | median |err| | within 30 s | within 60 s | never\n', 'Model');
onsetErr = nan(nT, nM, 2);
for m = 1:nM
    for i = 1:nT
        r = key == trials(i); tt = t(r);
        for L = 1:2
            o1 = tt(find(y(r) >= L, 1)); k1 = find(pred(r, m) >= L, 1);
            if ~isempty(o1) && ~isempty(k1), onsetErr(i, m, L) = tt(k1) - o1; end
        end
    end
    for L = 1:2
        e = onsetErr(:, m, L);
        fprintf('%-22s | level %d | %+8.1f s | %9.1f s | %3d/%d     | %3d/%d     | %d\n', modelName{m}, L, ...
            median(e, 'omitnan'), median(abs(e), 'omitnan'), sum(abs(e) <= 30), nT, sum(abs(e) <= 60), nT, sum(isnan(e)));
    end
end
fprintf('(%d of %d trials reach level >= 1, %d reach level 2)\n', sum(arrayfun(@(k) any(y(key == k) >= 1), trials)), nT, ...
    sum(arrayfun(@(k) any(y(key == k) >= 2), trials)));

%% ---------- D. app model: ordinal logistic, fixed ----------
idx = (1:step:n)';
model.members = {fit_model(cfg(1).spec, IN(idx, :), y(idx), lv)};
model.setName = {setLabel}; model.inputNames = {INn};
model.classes = {'level 0 (fresh)', 'level 1 (getting tired)', 'level 2 (fatigued)'};
model.description = sprintf('%s | ordinal logistic regression | soft vote + never step down (fixed settings, Step 3h)', setLabel);
model.stage = 'soft vote+mono'; model.usesTime = false;
model.clf = P.clf; model.winSec = P.winSec; model.overlap = P.overlap; model.baseSec = P.baseSec;
model.welchSec = P.welchSec; model.feat2Names = P.feat2Names; model.feat2Rel = P.feat2Rel;
model.trainedOn = sprintf('every %d-th of %d windows, %d trials, %d subjects (Cerqueira main set)', step, n, nT, nS);
model.nestedBA = MT{1}.BA; model.nestedF1 = MT{1}.F1;
model.created = char(datetime('now', 'Format', 'yyyy-MM-dd HH:mm'));
model.note = ['Predict with lib/predict_model.m (columns = P(level 0), P(level 1), P(level 2)), then lib/soft_vote.m: ', ...
    '15 s trailing mean of the probabilities, most likely level, never step down.'];
save(fullfile(P.proj, 'archive', 'selfreport_classifier', 'app', 'fatigue_model_3class.mat'), 'model', '-v7.3');
fprintf('\n=== D. Saved archive/selfreport_classifier/app/fatigue_model_3class.mat: %s (nested BA %.3f) ===\n', model.description, model.nestedBA);

%% ---------- figure F20 ----------
grey = [0.5 0.5 0.5]; cols = [0.20 0.20 0.20; 0.22 0.49 0.72; 0.93 0.55 0.16; 0.70 0.70 0.70];
fig = figure('Visible', 'off', 'Position', [0 0 1500 520]);
tl = tiledlayout(fig, 1, 2, 'TileSpacing', 'compact');
nexttile; hold on;
for m = 1:nM
    bar(m, MT{m}.BA, 0.7, 'FaceColor', cols(m, :), 'EdgeColor', 'none');
    plot(m + 0.2*(rand(nS, 1) - 0.5), SB(:, m), 'k.', 'MarkerSize', 9);
    text(m, 0.96, sprintf('BA %.3f | F1 %.3f', MT{m}.BA, MT{m}.F1), 'HorizontalAlignment', 'center', 'FontSize', 9, 'FontWeight', 'bold');
end
yline(1/3, ':', 'chance', 'Color', grey); hold off; grid on; ylim([0.2 1]);
set(gca, 'XTick', 1:nM, 'XTickLabel', modelName);
ylabel('Balanced accuracy (bar: pooled; dots: subjects)');
title(sprintf('3 levels (%s), held-out subjects', setLabel), 'FontWeight', 'normal');
nexttile;
bar(B2, 'grouped'); colororder(gca, [0.30 0.69 0.29; 0.22 0.49 0.72; 0.93 0.55 0.16]);
hold on; yline(1/3, ':', 'chance', 'Color', grey); hold off;
set(gca, 'XTick', 1:nM, 'XTickLabel', modelName); ylim([0.2 1]); grid on;
legend({'normal LOSO', 'train short, test long', 'train long, test short'}, 'Location', 'northoutside', 'Orientation', 'horizontal');
ylabel('Balanced accuracy'); title('Duration shift', 'FontWeight', 'normal');
title(tl, 'F20. Support vector machines vs logistic regression, 3 levels, EMG only (time only = reference)');
exportgraphics(fig, fullfile(P.figDir, 'F20_svm.png'), 'Resolution', 150); close(fig);

save(fullfile(P.resDir, 'step3h_results.mat'), 'cfg', 'modelName', 'IB3', 'POST', 'pick3', 'pred', 'MT', 'SB', ...
    'baCfg', 'B2', 'onsetErr');
fprintf('\nDone in %.0f min.\n', toc(tStart)/60);
diary off;

%% ---------- local functions ----------
function PP = fit_predict(cs, a, b, y, lv, cfg, Xof, step)
% fit configurations cs on every step-th row of a; class probabilities for rows b
    idx = find(a); idx = idx(1:step:end);
    PP = zeros(nnz(b), numel(lv), numel(cs));
    for j = 1:numel(cs)
        X = Xof(cs(j));
        mdl = fit_model(cfg(cs(j)).spec, X(idx, :), y(idx), lv);
        [~, PP(:, :, j)] = predict_model(mdl, X(b, :));
    end
end

function p = sign_test(d)
    d = d(d ~= 0); n = numel(d); k = min(sum(d > 0), sum(d < 0));
    if n == 0, p = 1; return; end
    p = min(1, 2*sum(arrayfun(@(i) nchoosek(n, i), 0:k))/2^n);
end

function v = ternary(c, a, b)
    if c, v = a; else, v = b; end
end
