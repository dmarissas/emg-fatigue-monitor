% save_exhaustion_model.m  (Step N6, app model)
% Fits the EMG-only exhaustion-warning model on all 13 subjects and saves it
% for the app as app/exhaustion_model.mat. Same data, inputs, model and
% smoothing as N-EMG in classify_exhaustion_newex.m (Step N6b), so the
% honest scores of that run describe this model:
%
%   Inputs   E3 (22 EMG inputs, lib/clf_inputs.m 'all+v2'), no elapsed time,
%            no exercise type (so it can be used for a new exercise)
%   Target   y = 1 if exhaustion (end of the EMG) is within the next 60 s
%   Model    ridge logistic regression (fit_model 'LogisticL2', lambda 1e-4,
%            balanced class weights), every 3rd window with t >= 20 s
%   Output   P(exhaustion within 60 s), averaged over the trailing 15 s;
%            alarm when the smoothed P >= 0.5 (latched)
%
% A quick check at the end reloads the file, predicts the training data and
% compares with a direct fit (must be identical), and prints the in-sample
% AUC and the largest standardised weights. In-sample numbers are NOT the
% result; the result is N6b (per-subject AUC 0.708, leave one movement and
% one subject out).
% Output: app/exhaustion_model.mat, results/exhaustion_model_check.txt

addpath(fullfile(fileparts(mfilename('fullpath')), 'lib'));
P = fatigue_params(); H = 60;

S = load(fullfile(P.featDir, 'features_all.mat')); F = S.features;
S2 = load(fullfile(P.proj, P.feat2Dir, 'features_v2.mat')); F2 = S2.features2;
keep = F.coverage >= P.minCoverage & ~(F.subject == 5 & F.trial == 10);
F = F(keep, :); F2 = F2(keep, :);
[~, o] = sortrows([F.subject, F.trial, F.t]); F = F(o, :); F2 = F2(o, :);
Xfeat = F{:, 10:37}; X2 = F2{:, 5:end};
subj = F.subject; key = F.subject*100 + F.trial; t = F.t; ET = F.duration;
[IN, INn] = clf_inputs(Xfeat, F.target, t, key, 'all+v2', P, X2);
an = t >= 20;
IN = IN(an, :); subj = subj(an); key = key(an); t = t(an); ET = ET(an);
y = double(ET - t <= H);
n = numel(t); nS = numel(unique(subj)); trials = unique(key); nT = numel(trials);
idx = (1:P.clf.knnStep:n)';

spec = struct('family', 'LogisticL2', 'name', 'ridge logistic', 'opt', struct('lambda', 1e-4));
mdl = fit_model(spec, IN(idx, :), y(idx), [0 1]);

N6b = load(fullfile(P.resDir, 'stepN6b_newex.mat'), 'RES');
model.members = {mdl};
model.setName = 'all+v2'; model.inputNames = INn;
model.horizonSec = H; model.minTimeSec = 20; model.alarmThreshold = 0.5;
model.classes = {'not within 60 s', 'exhaustion within 60 s'};
model.description = 'E3 EMG only (22 inputs) | ridge logistic, lambda 1e-4 | P(exhaustion within 60 s), 15 s trailing mean, alarm at 0.5 (latched)';
model.usesTime = false; model.usesExercise = false;
model.clf = P.clf; model.winSec = P.winSec; model.overlap = P.overlap; model.baseSec = P.baseSec;
model.welchSec = P.welchSec; model.feat2Names = P.feat2Names; model.feat2Rel = P.feat2Rel;
model.trainedOn = sprintf('one in every %d of %d windows (t >= 20 s), %d trials, %d subjects (Cerqueira main set)', ...
    P.clf.knnStep, n, nT, nS);
model.honestAUC_newExercise = mean(N6b.RES(1).aucS(:, 1));   % N6b per-subject mean, 60 s
model.honestAUC_pooled_newExercise = N6b.RES(1).aucP(1);
% held-out models for an honest app demo: heldOut{s, m} is trained without
% subject s and without movement type m, exactly as the N6b folds
type = ceil(F.trial(an)/2);
model.heldOut = cell(13, 6);
for s = 1:13
    for m = 1:6
        j = find(subj ~= s & type ~= m); j = j(1:P.clf.knnStep:end);
        model.heldOut{s, m} = fit_model(spec, IN(j, :), y(j), [0 1]);
    end
end
model.created = char(datetime('now', 'Format', 'yyyy-MM-dd HH:mm'));
model.note = ['Inputs: lib/clf_inputs.m set ''all+v2'' with trialId = ones(n,1) (needs the first 20 s as baseline). ', ...
    'Predict with lib/predict_model.m (column 2 = P(exhaustion within 60 s)), then a trailing mean over ', ...
    'P.clf.voteSec = 15 s of the windows with t >= 20 s; alarm at the first window with smoothed P >= 0.5, kept on. ', ...
    'members{1} = all 13 subjects (for new data); heldOut{s, type} = without subject s and movement type ', ...
    'ceil(trial/2) (honest demo on Cerqueira trials, same as the N6b folds). Honest scores: Step N6b.'];
save(fullfile(P.proj, 'app', 'exhaustion_model.mat'), 'model', '-v7.3');

% ---- check ----
fid = fopen(fullfile(P.resDir, 'exhaustion_model_check.txt'), 'w');
out = @(varargin) [fprintf(varargin{:}), fprintf(fid, varargin{:})];
out('Saved app/exhaustion_model.mat (%s)\n%s\n', model.created, model.description);
out('Trained on %s; positives %.1f%%\n', model.trainedOn, 100*mean(y(idx)));
L = load(fullfile(P.proj, 'app', 'exhaustion_model.mat')); m2 = L.model.members{1};
[~, p1] = predict_model(mdl, IN); [~, p2] = predict_model(m2, IN);
out('Reloaded model = fitted model: max |dP| = %.2g\n', max(abs(p1(:, 2) - p2(:, 2))));
k = round(P.clf.voteSec/(P.winSec*(1 - P.overlap)));
PS = p2(:, 2);
for i = 1:nT, r = key == trials(i); PS(r) = movmean(p2(r, 2), [k-1 0]); end
out('In-sample AUC (optimistic, not the result): pooled %.3f; honest N6b new-exercise per-subject %.3f, pooled %.3f\n', ...
    auc(PS, y), model.honestAUC_newExercise, model.honestAUC_pooled_newExercise);
lead = nan(nT, 1);
for i = 1:nT
    r = find(key == trials(i)); q = find(PS(r) >= 0.5, 1);
    if ~isempty(q), lead(i) = ET(r(1)) - t(r(q)); end
end
out('In-sample alarm: useful (20-180 s) %.0f%%, too early %.0f%%, late/missed %.0f%%, median lead %.0f s\n', ...
    100*mean(lead >= 20 & lead <= 180), 100*mean(lead > 180), 100*mean(isnan(lead) | lead < 20), median(lead, 'omitnan'));
b = mdl.m.Beta(:); [~, o] = sort(abs(b), 'descend');
out('Standardised weights (largest first; positive = raises P(exhaustion)):\n');
for j = o(1:min(10, numel(b)))', out('  %-14s %+.3f\n', INn{j}, b(j)); end
fclose(fid);

function a = auc(score, y)
    y = y(:) == 1; npos = nnz(y); nneg = nnz(~y);
    r = tiedrank(score(:));
    a = (sum(r(y)) - npos*(npos + 1)/2)/(npos*nneg);
end
