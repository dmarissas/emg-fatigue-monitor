% classify_by_exercise.m  (Step N5, EXPLORATORY)
% Does a classifier of the 3-level self-report do better when it is built per
% exercise (movement type) and/or per muscle? Rules fixed in analysis_plan_v2.md
% (Step N5) before this run. Pipeline as Step 3h (classify_svm.m):
%   E3 'all+v2' inputs (22, no elapsed time), ordinal logistic, every 3rd window
%   for training, 15 s soft vote + never step down, leave one subject out.
%
%   A  pooled (= Step 3h, BA 0.543)
%   B  pooled + movement type (5 dummy inputs)
%   C  one model per movement type
%   D  pooled, target-muscle inputs only
%   E  per movement type, target-muscle inputs only
%   R  reference: time only, one model per movement type
%
% Output: results/stepN5_by_exercise.txt, results/stepN5_by_exercise.mat,
%         results/figures/F27_by_exercise.png

addpath(fullfile(fileparts(mfilename('fullpath')), 'lib'));
P = fatigue_params(); lv = [0 1 2];
rng(20261202);

S = load(fullfile(P.featDir, 'features_all.mat')); F = S.features;
S2 = load(fullfile(P.proj, P.feat2Dir, 'features_v2.mat')); F2 = S2.features2;
keep = F.coverage >= P.minCoverage;
F = F(keep, :); F2 = F2(keep, :);
[~, o] = sortrows([F.subject, F.trial, F.t]); F = F(o, :); F2 = F2(o, :);
Xfeat = F{:, 10:37}; X2 = F2{:, 5:end};
y = F.label; subj = F.subject; key = F.subject*100 + F.trial; t = F.t;
type = ceil(F.trial/2);
subjects = unique(subj); nS = numel(subjects); n = height(F);

[IN, INn] = clf_inputs(Xfeat, F.target, t, key, 'all+v2', P, X2);
INt = clf_inputs(Xfeat, F.target, t, key, 'time', P);
assert(~any(contains(lower(INn), 'time')), 'time input found');
D6 = dummyvar(categorical(type)); D6 = D6(:, 2:end);
isT = startsWith(INn, 'T_');
spec = struct('family', 'Logistic', 'name', 'Logistic', 'opt', struct('type', 'ordinal'));

V = struct('name', {'A pooled', 'B pooled + type', 'C per type', 'D pooled, target only', ...
    'E per type, target only', 'R time only per type'}, ...
    'X', {IN, [IN D6], IN, IN(:, isT), IN(:, isT), INt}, 'perType', {false, false, true, false, true, true});
nV = numel(V);
fprintf('%d windows, %d trials; E3 inputs %d (target-only %d)\n', n, numel(unique(key)), size(IN, 2), nnz(isT));

POST = nan(n, 3, nV); fails = zeros(1, nV);
for f = 1:nS
    te = subj == subjects(f); tr = ~te;
    for v = 1:nV
        if V(v).perType, groups = 1:6; else, groups = 0; end
        for g = groups
            if g == 0, a = tr; b = te; else, a = tr & type == g; b = te & type == g; end
            if ~any(b), continue; end
            idx = find(a); idx = idx(1:P.clf.knnStep:end);
            try
                mdl = fit_model(spec, V(v).X(idx, :), y(idx), lv);
                [~, POST(b, :, v)] = predict_model(mdl, V(v).X(b, :));
            catch err
                fails(v) = fails(v) + 1;
                fprintf('  fold %d, %s, type %d failed: %s\n', f, V(v).name, g, err.message);
                POST(b, :, v) = repmat([1 1 1]/3, nnz(b), 1);
            end
        end
    end
    fprintf('fold %2d done\n', f);
end

pred = zeros(n, nV); MT = cell(1, nV); SB = zeros(nS, nV);
for v = 1:nV
    pred(:, v) = soft_vote(POST(:, :, v), key, P);
    MT{v} = class_metrics(y, pred(:, v), lv);
    SB(:, v) = arrayfun(@(s) class_metrics(y(subj == s), pred(subj == s, v), lv).BA, subjects);
end

fid = fopen(fullfile(P.resDir, 'stepN5_by_exercise.txt'), 'w');
out = @(varargin) [fprintf(varargin{:}), fprintf(fid, varargin{:})];
out('Step N5 (exploratory): per-exercise and per-muscle classifiers, 3 levels, LOSO (chance BA 0.333)\n');
out('%-26s | BA    | macro-F1 | recall L0/L1/L2    | subj BA mean | vs A: mean diff [95%% CI], p, better in\n', 'Variant');
Rv = cell(1, nV);
for v = 1:nV
    d = SB(:, v) - SB(:, 1); Rv{v} = signflip(d);
    out('%-26s | %.3f | %.3f    | %.2f / %.2f / %.2f | %.3f        | %+.3f [%+.3f, %+.3f], p %.3f, %d/13\n', ...
        V(v).name, MT{v}.BA, MT{v}.F1, MT{v}.recall, mean(SB(:, v)), Rv{v}.mean, Rv{v}.ci, Rv{v}.p, nnz(d > 0));
end
out('Failed fits per variant: %s\n', mat2str(fails));
tn = {'flex DA', 'ext DP', 'curl BB', 'abd DM', 'comp DA', 'comp DP'};
out('\nBA by movement type:\n%-26s', ''); out(' %8s', tn{:}); out('\n');
for v = 1:nV
    out('%-26s', V(v).name);
    for g = 1:6, k = type == g; out(' %8.3f', class_metrics(y(k), pred(k, v), lv).BA); end
    out('\n');
end
fclose(fid);
save(fullfile(P.resDir, 'stepN5_by_exercise.mat'), 'MT', 'SB', 'Rv', 'pred', 'V', 'fails');

fig = figure('Visible', 'off', 'Position', [0 0 1300 500]);
subplot(1, 2, 1);
bar(cellfun(@(m) m.BA, MT)); hold on; yline(1/3, 'k:', 'chance'); yline(0.742, 'k--', 'label ceiling (oracle)');
set(gca, 'XTickLabel', {'A', 'B', 'C', 'D', 'E', 'R'}); ylabel('balanced accuracy (LOSO)'); ylim([0 0.8]);
title('A pooled · B +type · C per type · D target only · E per type+target · R time per type');
subplot(1, 2, 2);
M = zeros(6, nV);
for g = 1:6, for v = 1:nV, k = type == g; M(g, v) = class_metrics(y(k), pred(k, v), lv).BA; end, end
bar(M); set(gca, 'XTickLabel', tn); ylabel('balanced accuracy'); yline(1/3, 'k:');
legend({'A', 'B', 'C', 'D', 'E', 'R'}, 'Location', 'eastoutside'); title('By movement type');
exportgraphics(fig, fullfile(P.figDir, 'F27_by_exercise.png'), 'Resolution', 120);
fprintf('figure saved\n');

function R = signflip(v)
    v = v(:); n = numel(v);
    signs = 1 - 2*(dec2bin(0:2^n - 1, n) == '1');
    R.mean = mean(v); R.p = mean(abs(signs*v/n) >= abs(R.mean) - 1e-12);
    R.ci = prctile(mean(v(randi(n, n, 10000)), 1), [2.5 97.5]);
end
