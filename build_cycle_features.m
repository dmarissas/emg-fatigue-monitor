% build_cycle_features.m
% New objective, Step N0 (measurement quality): burst-locked fatigue indices.
%
% For every trial of all 13 subjects:
%   - detects each movement repetition (burst) of the target muscle
%     (lib/detect_cycles.m) and computes MNF, MDF, FInsm5 and RMS of all four
%     muscles in a 1 s window centred on each burst (lib/cycle_features.m);
%   - computes the same indices in 2 s and 4 s sliding windows (50% overlap)
%     for comparison.
% No fatigue label is used here; the label times are only stored for later steps.
%
% Output: features_v3/subject_<N>.mat (struct array T, one element per trial),
%         features_v3/cycles_all.mat (all trials), features_v3/trial_log_v3.csv
% Settings: lib/fatigue_params.m (P.cyc). Run with SUBJ = [...] set beforehand
% to process only some subjects.

addpath(fullfile(fileparts(mfilename('fullpath')), 'lib'));
P = fatigue_params();
outDir = fullfile(P.proj, P.cyc.dir);
if ~exist(outDir, 'dir'), mkdir(outDir); end
if ~exist('SUBJ', 'var'), SUBJ = 1:13; end

for s = SUBJ
    f = fullfile(outDir, sprintf('subject_%d.mat', s));
    if exist(f, 'file'), fprintf('subject %d: already done, skipping\n', s); continue; end
    tic;
    mvc = load_mvc(s, P);
    T = struct([]);
    for tr = 1:12
        D = load_trial(s, tr, P);
        C = cycle_features(D, P);
        r.subject = s; r.trial = tr; r.side = D.side; r.si = D.si; r.target = D.target;
        r.emgEnd = D.t(end); r.labEnd = D.labT(end); r.coverage = D.t(end)/D.labT(end);
        r.labT = D.labT; r.lab = D.lab; r.mvc = mvc(D.si, :);
        r.period = C.period; r.periodicity = C.periodicity;
        r.burst = C.burst; r.flatBurst = C.flatBurst; r.slide = C.slide;
        if isempty(T), T = r; else, T(end+1) = r; end %#ok<SAGROW>
        fprintf('  S%d T%d: period %.2f s (r %.2f), %d bursts in %.0f s (%.2f per period)\n', ...
            s, tr, C.period, C.periodicity, numel(C.burst.t), D.t(end), ...
            numel(C.burst.t)*C.period/D.t(end));
    end
    save(f, 'T');
    fprintf('subject %d done, %.0f s\n', s, toc);
end

done = arrayfun(@(k) exist(fullfile(outDir, sprintf('subject_%d.mat', k)), 'file') == 2, 1:13);
if all(done)
    parts = cell(13, 1);
    for s = 1:13, d = load(fullfile(outDir, sprintf('subject_%d.mat', s))); parts{s} = d.T; end
    TR = [parts{:}];
    save(fullfile(outDir, 'cycles_all.mat'), 'TR');
    lg = table([TR.subject]', [TR.trial]', {TR.side}', [TR.target]', [TR.emgEnd]', [TR.labEnd]', ...
        [TR.coverage]', [TR.period]', [TR.periodicity]', arrayfun(@(x) numel(x.burst.t), TR)', ...
        'VariableNames', {'subject','trial','side','target','emg_s','label_s','coverage', ...
        'period_s','periodicity','bursts'});
    writetable(lg, fullfile(outDir, 'trial_log_v3.csv'));
    fprintf('done: %d trials\n', numel(TR));
else
    fprintf('subjects still missing: %s\n', mat2str(find(~done)));
end
