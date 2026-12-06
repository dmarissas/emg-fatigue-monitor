% save_exhaustion_model.m  (app model)
% Saves the final warning model for the app as app/exhaustion_model.mat:
%   Inputs   8 EMG inputs (lib/clf_inputs.m set 'all'), no elapsed time, no exercise type
%   Model    k-means, 2 fatigue states found without labels (lib/kmeans_fit.m),
%            "fatigued" = centre with the lower target MNF
%   Score    d_fresh / (d_fresh + d_fatigued) (lib/kmeans_score.m), 15 s trailing mean
%   Alarm    score >= 0.5 (latched)
% members{1} is fitted on all 13 subjects (for new recordings). heldOut{s, type}
% are the 78 models of classify_unsupervised_warning.m (without subject s and
% movement type ceil(trial/2)), copied from results/final_warning.mat so the app
% demo gives exactly the tested numbers.
% The check at the end reloads the file, compares the scores with a direct
% computation (must be identical) and prints the two centres in input units.
% Output: app/exhaustion_model.mat, results/exhaustion_model_check.txt

addpath(fullfile(fileparts(mfilename('fullpath')), 'lib'));
P = fatigue_params(); rng(20261207); H = 60;
warning('off', 'stats:kmeans:FailedToConvergeRep'); warning('off', 'stats:kmeans:FailedToConverge');

S = load(fullfile(P.featDir, 'features_all.mat')); F = S.features;
keep = F.coverage >= P.minCoverage & ~(F.subject == 5 & F.trial == 10);
F = F(keep, :);
[~, o] = sortrows([F.subject, F.trial, F.t]); F = F(o, :);
subj = F.subject; key = F.subject*100 + F.trial; t = F.t; ET = F.duration;
[IN, INn] = clf_inputs(F{:, 10:37}, F.target, t, key, 'all', P);
an = t >= 20;
IN = IN(an, :); subj = subj(an); key = key(an); t = t(an); ET = ET(an);
y = double(ET - t <= H);
n = numel(t); nS = numel(unique(subj)); trials = unique(key); nT = numel(trials);
idx = (1:P.clf.knnStep:n)';

mdl = kmeans_fit(IN(idx, :), INn, P);
FW = load(fullfile(P.resDir, 'final_warning.mat'), 'RES', 'heldOut', 'names');
assert(isequal(FW.names, INn), 'inputs differ from results/final_warning.mat');

model.kind = 'kmeans2';
model.members = {mdl};
model.heldOut = FW.heldOut;
model.setName = 'all'; model.inputNames = INn;
model.horizonSec = H; model.minTimeSec = 20; model.alarmThreshold = 0.5;
model.states = {'fresh', 'fatigued'};
model.description = sprintf(['EMG only, %d inputs | k-means, 2 fatigue states found without labels | ', ...
    'score = d_fresh/(d_fresh+d_fatigued), 15 s trailing mean, alarm at 0.5 (latched)'], numel(INn));
model.usesTime = false; model.usesExercise = false; model.usesLabels = false;
model.clf = P.clf; model.winSec = P.winSec; model.overlap = P.overlap; model.baseSec = P.baseSec;
model.trainedOn = sprintf('one in every %d of %d windows (t >= 20 s), %d trials, %d subjects (Cerqueira main set)', ...
    P.clf.knnStep, n, nT, nS);
model.testAUC_newExercise = mean(FW.RES(1).aucS(:, 1));    % per-subject mean, exhaustion within 60 s
model.testAUC_pooled_newExercise = FW.RES(1).aucP(1);
model.created = char(datetime('now', 'Format', 'yyyy-MM-dd HH:mm'));
model.note = ['Inputs: lib/clf_inputs.m set ''all'' with trialId = ones(n,1) (needs the first 20 s as baseline). ', ...
    'Score with lib/kmeans_score.m, then a trailing mean over P.clf.voteSec = 15 s of the windows with t >= 20 s; ', ...
    'alarm at the first window with smoothed score >= 0.5, kept on. members{1} = all 13 subjects (for new data); ', ...
    'heldOut{s, type} = without subject s and movement type ceil(trial/2) (honest demo on Cerqueira trials). ', ...
    'Test results: classify_unsupervised_warning.m.'];
save(fullfile(P.proj, 'app', 'exhaustion_model.mat'), 'model', '-v7.3');

% ---- check ----
fid = fopen(fullfile(P.resDir, 'exhaustion_model_check.txt'), 'w');
out = @(varargin) [fprintf(varargin{:}), fprintf(fid, varargin{:})];
out('Saved app/exhaustion_model.mat (%s)\n%s\n', model.created, model.description);
out('Fitted on %s; no labels used\n', model.trainedOn);
L = load(fullfile(P.proj, 'app', 'exhaustion_model.mat'));
s1 = kmeans_score(mdl, IN); s2 = kmeans_score(L.model.members{1}, IN);
out('Reloaded model = fitted model: max |d score| = %.2g\n', max(abs(s1 - s2)));
k = round(P.clf.voteSec/(P.winSec*(1 - P.overlap)));
PS = s2;
for i = 1:nT, r = key == trials(i); PS(r) = movmean(s2(r), [k-1 0]); end
out('In-sample AUC (optimistic, not the result): pooled %.3f; test (new person + new exercise) per-subject %.3f, pooled %.3f\n', ...
    auc(PS, y), model.testAUC_newExercise, model.testAUC_pooled_newExercise);
lead = nan(nT, 1);
for i = 1:nT
    r = find(key == trials(i)); q = find(PS(r) >= 0.5, 1);
    if ~isempty(q), lead(i) = ET(r(1)) - t(r(q)); end
end
out('In-sample alarm: useful (20-180 s) %.0f%%, too early %.0f%%, late/missed %.0f%%, median lead %.0f s\n', ...
    100*mean(lead >= 20 & lead <= 180), 100*mean(lead > 180), 100*mean(isnan(lead) | lead < 20), median(lead, 'omitnan'));
out('The two states (centres in input units; MNF/MDF/RMS in %% of the first 20 s, RMSmvc in %% of MVC):\n');
out('  %-14s %9s %9s\n', 'input', 'fresh', 'fatigued');
for j = 1:numel(INn)
    v = mdl.Craw(:, j); nm = INn{j};
    if contains(nm, 'logRMSrel'), v = 100*exp(v); elseif contains(nm, 'log'), v = exp(v); end   % RMSrel is a ratio, RMSmvc already in %
    nm = strrep(nm, 'log', '');
    out('  %-14s %9.1f %9.1f\n', nm, v);
end
out('Share of all windows nearer the fatigued centre: %.0f%%\n', 100*mean(s2 >= 0.5));
fclose(fid);

function a = auc(score, y)
    y = y(:) == 1; npos = nnz(y); nneg = nnz(~y);
    r = tiedrank(score(:));
    a = (sum(r(y)) - npos*(npos + 1)/2)/(npos*nneg);
end
