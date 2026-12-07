% build_features.m
% Builds the window-level feature table for the Cerqueira et al. (2024) dataset.
% One row per 2 s window (50% overlap) per trial, all 13 subjects x 12 trials.
% Per muscle (BB, DA, DM, DP): MNF, MDF, RMS, RMS as %MVC, and MNF/MDF/RMS
% relative to the first 20 s of the trial.
%
% All processing goes through lib/ (load_trial, load_mvc, trial_features),
% the same code the EMG Fatigue Monitor app uses. Settings: lib/fatigue_params.m.
%
% Output: features/subject_<N>.mat (one table per subject, so a crash can resume),
%         features/features_all.mat and features/features_all.csv (all subjects),
%         features/mvc_values.csv and features/trial_log.csv (checks).
% Run with SUBJ = [...] set beforehand to process only some subjects.

addpath(fullfile(fileparts(mfilename('fullpath')), 'lib'));
P = fatigue_params();
if ~exist(P.featDir, 'dir'), mkdir(P.featDir); end

if ~exist('SUBJ', 'var'), SUBJ = 1:13; end
mvcLog = {}; trialLog = {};
for s = SUBJ
    subjFile = fullfile(P.featDir, sprintf('subject_%d.mat', s));
    if exist(subjFile, 'file')
        fprintf('subject %d: already done, skipping\n', s); continue
    end
    tic;
    [mvc, fsMVC] = load_mvc(s, P);
    for si = 1:2
        for m = 1:4
            sides = 'RL'; mvcLog(end+1, :) = {s, sides(si), P.short{m}, fsMVC(si, m), mvc(si, m)}; %#ok<SAGROW>
        end
    end

    rows = cell(1, 12);
    for tr = 1:12
        D = load_trial(s, tr, P);
        W = trial_features(D, mvc, P);
        n = numel(W.tc); k = W.keep;
        meta = [repmat([s, tr, D.si, D.target], n, 1), W.tc, W.tc/W.duration, ...
                repmat([W.duration, W.coverage], n, 1), W.lab];
        rows{tr} = [meta(k, :), W.X(k, :)];
        trialLog(end+1, :) = {s, tr, D.side, P.short{D.target}, D.fs, W.duration, D.labT(end), ...
            n, nnz(k), nnz(W.lab(k)==0), nnz(W.lab(k)==1), nnz(W.lab(k)==2), nnz(W.flat)}; %#ok<SAGROW>
        fprintf('  S%d T%d: %s, %.0f s EMG / %.0f s labels, %d windows\n', ...
            s, tr, D.side, W.duration, D.labT(end), nnz(k));
    end

    vn = [{'subject', 'trial', 'side', 'target', 't', 'tfrac', 'duration', 'coverage', 'label'}, ...
          reshape(cellfun(@(m, f) [m '_' f], repmat(P.short, numel(P.featNames), 1), ...
                  repmat(P.featNames', 1, 4), 'UniformOutput', false), 1, [])];
    tbl = array2table(vertcat(rows{:}), 'VariableNames', vn);
    save(subjFile, 'tbl');
    fprintf('subject %d: %d windows, %.0f s\n', s, height(tbl), toc);
end

% ---- logs, then combine once every subject is done ----
if ~isempty(mvcLog)
    writetable(cell2table(mvcLog, 'VariableNames', {'subject','side','muscle','fs','mvc_rms_V'}), ...
        fullfile(P.featDir, 'mvc_values.csv'), 'WriteMode', 'append');
end
if ~isempty(trialLog)
    writetable(cell2table(trialLog, 'VariableNames', {'subject','trial','side','target','fs', ...
        'emg_s','label_s','windows','kept','n0','n1','n2','flat'}), fullfile(P.featDir, 'trial_log.csv'), ...
        'WriteMode', 'append');
end
done = arrayfun(@(k) exist(fullfile(P.featDir, sprintf('subject_%d.mat', k)), 'file') == 2, 1:13);
if all(done)
    parts = cell(13, 1);
    for s = 1:13, d = load(fullfile(P.featDir, sprintf('subject_%d.mat', s))); parts{s} = d.tbl; end
    features = vertcat(parts{:});
    save(fullfile(P.featDir, 'features_all.mat'), 'features');
    try
        writetable(features, fullfile(P.featDir, 'features_all.csv'));
    catch err   % e.g. the CSV is open in Excel
        warning('features_all.csv not written (%s). Close the file and run build_features again.', err.message);
    end
    fprintf('done: %d windows, %d columns\n', height(features), width(features));
else
    fprintf('subjects still missing: %s\n', mat2str(find(~done)));
end
