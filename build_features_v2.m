% build_features_v2.m  (Step 3b)
% Extra features for every window: Welch MNF/MDF, the Dimitrov fatigue index
% FInsm5, a low/high band power ratio, spectral entropy, waveform length and
% zero-crossing rate (lib/window_features2.m), raw and relative to the first
% 20 s, for all four muscles.
%
% The windows are the same as in features/features_all.mat (same code path
% through lib/trial_features.m); the combine step checks this row by row.
%
% Output: features_v2/subject_<N>.mat, features_v2/features_v2.mat
% Run with SUBJ = [...] set beforehand to process only some subjects (used to
% run several MATLAB processes side by side). The combine step runs once all
% 13 subject files exist.

addpath(fullfile(fileparts(mfilename('fullpath')), 'lib'));
P = fatigue_params();
outDir = fullfile(P.proj, P.feat2Dir);
if ~exist(outDir, 'dir'), mkdir(outDir); end
if ~exist('SUBJ', 'var'), SUBJ = 1:13; end

n2 = numel(P.feat2Names);
vn2 = {};
for m = 1:4
    vn2 = [vn2, strcat(P.short{m}, '_', P.feat2Names), strcat(P.short{m}, '_', P.feat2Names, 'rel')]; %#ok<AGROW>
end

for s = SUBJ
    f = fullfile(outDir, sprintf('subject_%d.mat', s));
    if exist(f, 'file'), fprintf('subject %d: already done, skipping\n', s); continue; end
    tic;
    mvc = load_mvc(s, P);
    rows = cell(1, 12);
    for tr = 1:12
        D = load_trial(s, tr, P);
        W = trial_features(D, mvc, P, true);
        k = W.keep; n = nnz(k);
        rows{tr} = [repmat([s, tr], n, 1), W.tc(k), W.lab(k), W.X2(k, :)];
    end
    tbl = array2table(vertcat(rows{:}), 'VariableNames', [{'subject', 'trial', 't', 'label'}, vn2]);
    save(f, 'tbl');
    fprintf('subject %d: %d windows, %.0f s\n', s, height(tbl), toc);
end

done = arrayfun(@(k) exist(fullfile(outDir, sprintf('subject_%d.mat', k)), 'file') == 2, 1:13);
if all(done)
    parts = cell(13, 1);
    for s = 1:13, d = load(fullfile(outDir, sprintf('subject_%d.mat', s))); parts{s} = d.tbl; end
    features2 = vertcat(parts{:});
    A = load(fullfile(P.featDir, 'features_all.mat'));
    F1 = A.features;
    assert(height(F1) == height(features2), 'v2 table has %d rows, features_all has %d', height(features2), height(F1));
    assert(isequal(F1.subject, features2.subject) && isequal(F1.trial, features2.trial) && ...
        max(abs(F1.t - features2.t)) < 1e-9 && isequal(F1.label, features2.label), 'v2 rows do not match features_all');
    nBad = nnz(~isfinite(features2{:, 5:end}));
    save(fullfile(outDir, 'features_v2.mat'), 'features2');
    fprintf('combined: %d windows x %d columns, rows match features_all, %d non-finite values\n', ...
        height(features2), width(features2), nBad);
else
    fprintf('subjects still missing: %s\n', mat2str(find(~done)));
end
