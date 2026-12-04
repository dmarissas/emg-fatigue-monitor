% analysis_stepN0_reliability.m
% New objective, Step N0: which EMG fatigue index and which windowing measure
% fatigue most cleanly? This step uses NO fatigue label and NO report time, so
% the index chosen here cannot be tuned to the later results (Aims 1-2).
%
% Fixed settings (written before the run, 2026-12-02):
%   Trials     primary set = all trials except the technical exclusions:
%              EMG coverage < P.minCoverage (10 trials) and S5 T10 (artefacts,
%              Cerqueira 2024 section 4.1). No exclusion based on MNF behaviour.
%   Signal     target muscle of each trial.
%   Sources    'burst'  1 s window centred on each detected repetition
%              'slide2' 2 s sliding window, 50% overlap (as in Steps 1-3i)
%              'slide4' 4 s sliding window, 50% overlap (as in Cerqueira 2024)
%   Indices    MNF and MDF in % of the trial's first 15 s; FI5 and RMS as
%              log(value / first 15 s). All spectra: Welch, lib/spec_indices.m.
%   Trend      robust LOESS (smoothdata 'rloess') over max(30 s, 30% of the trial).
%   Noise      SD of the residual after a centred 20 s moving mean (the noise
%              left in a 20 s average, which is what a smoothed clock sees).
%   Scores     TNR_total = |trend(end) - trend(start)| / noise20
%              TNR_35    = |trend(0.35*duration) - trend(start)| / noise20
%              (35% = median time of the level-1 report over the dataset, a
%              fixed number, not read from any trial's labels)
%              direction = share of trials whose trend moves the expected way
%              (MNF, MDF down; FI5, RMS up)
%   Choice     primary index = source x spectral index (MNF, MDF, FI5) with the
%              highest median TNR_total over the primary set. RMS is reported but
%              not eligible: it measures intensity, used as its own block in Aim 2.
%   Gate       the chosen index passes if its median TNR_35 >= 1.
%
% Input : features_v3/cycles_all.mat (build_cycle_features.m)
% Output: results/stepN0_stats.txt, results/stepN0_results.mat,
%         results/figures/F22_measurement_quality.png

addpath(fullfile(fileparts(mfilename('fullpath')), 'lib'));
P = fatigue_params();
load(fullfile(P.proj, P.cyc.dir, 'cycles_all.mat'), 'TR');
nT = numel(TR);

techEx = [TR.coverage] < P.minCoverage | ([TR.subject] == 5 & [TR.trial] == 10);
compound = [TR.trial] >= 9;
srcNames = {'burst', 'slide2', 'slide4'};
idxNames = P.cyc.idxNames;              % MNF MDF FI5 RMS
expSign = [-1 -1 1 1];
baseSec = 15; noiseSec = 20;

TNRt = nan(nT, 3, 4); TNR35 = TNRt; dirOK = TNRt; noiseRaw = TNRt; nPts = nan(nT, 3);
for i = 1:nT
    R = TR(i);
    for k = 1:3
        [t, V, flat] = get_source(R, k);
        x0 = squeeze(V(~flat, R.target, :)); t = t(~flat);
        if numel(t) < 10, continue; end
        nPts(i, k) = numel(t);
        b = t <= t(1) + baseSec;
        for j = 1:4
            if j <= 2, x = 100*x0(:, j)/median(x0(b, j));
            else,      x = log(x0(:, j)/median(x0(b, j))); end
            span = max(30, 0.3*(t(end) - t(1)));
            tr = smoothdata(x, 'rloess', span, 'SamplePoints', t);
            res = x - tr;
            n20 = std(movmean(res, noiseSec, 'SamplePoints', t));
            d = tr(end) - tr(1);
            t35 = t(1) + 0.35*(t(end) - t(1));
            d35 = interp1(t, tr, t35) - tr(1);
            TNRt(i, k, j) = abs(d)/n20;
            TNR35(i, k, j) = abs(d35)/n20;
            dirOK(i, k, j) = sign(d) == expSign(j);
            noiseRaw(i, k, j) = 1.4826*mad(res, 1);
        end
    end
end

% burst detection quality
nB = arrayfun(@(r) numel(r.burst.t), TR);
perRatio = nB.*[TR.period]./[TR.emgEnd];      % ~1 if one burst per detected period
periodicity = [TR.periodicity];

% ---- summaries ----
use = ~techEx;
fid = fopen(fullfile(P.resDir, 'stepN0_stats.txt'), 'w');
out = @(varargin) [fprintf(varargin{:}), fprintf(fid, varargin{:})];
out('Step N0: measurement quality of burst-locked vs sliding-window fatigue indices\n');
out('Primary set: %d of %d trials (technical exclusions: %d)\n\n', nnz(use), nT, nnz(techEx));
out('Burst detection: period median %.2f s (single-joint %.2f, compound %.2f)\n', ...
    median([TR(use).period]), median([TR(use & ~compound).period]), median([TR(use & compound).period]));
out('  periodicity (autocorr peak) median: single-joint %.2f, compound %.2f; < 0.3 in %d single / %d compound trials\n', ...
    median(periodicity(use & ~compound)), median(periodicity(use & compound)), ...
    nnz(use & ~compound & periodicity < 0.3), nnz(use & compound & periodicity < 0.3));
out('  bursts x period / duration median: single-joint %.2f, compound %.2f (1 = one burst per period)\n\n', ...
    median(perRatio(use & ~compound)), median(perRatio(use & compound)));

groups = {use, use & ~compound, use & compound};
gName = {'all', 'single-joint (trials 1-8)', 'compound (trials 9-12)'};
S = struct();
for g = 1:3
    out('== %s, n = %d trials ==\n', gName{g}, nnz(groups{g}));
    out('%-8s %-5s %10s %10s %10s %12s\n', 'source', 'index', 'TNR_total', 'TNR_35', 'direction', 'noise/sample');
    for k = 1:3
        for j = 1:4
            m1 = median(TNRt(groups{g}, k, j), 'omitnan');
            m2 = median(TNR35(groups{g}, k, j), 'omitnan');
            m3 = mean(dirOK(groups{g}, k, j), 'omitnan');
            m4 = median(noiseRaw(groups{g}, k, j), 'omitnan');
            unit = '%'; if j >= 3, unit = 'log'; end
            out('%-8s %-5s %10.2f %10.2f %9.0f%% %9.3g %s\n', srcNames{k}, idxNames{j}, m1, m2, 100*m3, m4, unit);
            S.medTNRt(g, k, j) = m1; S.medTNR35(g, k, j) = m2; S.dir(g, k, j) = m3;
        end
    end
    out('\n');
end

% choice (primary set, spectral indices only)
M = squeeze(S.medTNRt(1, :, 1:3));
[~, best] = max(M(:)); [kBest, jBest] = ind2sub(size(M), best);
gateVal = S.medTNR35(1, kBest, jBest);
out('CHOICE: primary index = %s %s (median TNR_total %.2f)\n', srcNames{kBest}, idxNames{jBest}, M(kBest, jBest));
out('GATE: median TNR_35 = %.2f -> %s\n', gateVal, ternary(gateVal >= 1, 'PASS', 'FAIL'));
% paired comparison of the chosen source against the old 2 s windows, same index
dPair = TNRt(use, kBest, jBest) - TNRt(use, 2, jBest);
out('Chosen vs slide2 (same index): median paired TNR_total difference %.2f, better in %d of %d trials\n', ...
    median(dPair, 'omitnan'), nnz(dPair > 0), nnz(~isnan(dPair)));
fclose(fid);

choice.source = srcNames{kBest}; choice.index = idxNames{jBest};
save(fullfile(P.resDir, 'stepN0_results.mat'), 'TNRt', 'TNR35', 'dirOK', 'noiseRaw', 'nPts', ...
    'techEx', 'compound', 'srcNames', 'idxNames', 'S', 'choice', 'gateVal', 'perRatio', 'periodicity');

% ---- figure F22 ----
fig = figure('Visible', 'off', 'Position', [0 0 1300 900]);
ex = find([TR.subject] == 1 & [TR.trial] == 5);
R = TR(ex); D = load_trial(1, 5, P);
y = bandfilt(D.emg(:, R.target), D.fs, P.band, P.notch);
[tPk, ~, ~, env, tEnv] = detect_cycles(y, D.fs, P);
subplot(3, 2, [1 2]);
plot(tEnv, 1e6*env, 'k'); hold on; plot(tPk, 1e6*interp1(tEnv, env, tPk), 'rv', 'MarkerFaceColor', 'r');
xlim([20 60]); xlabel('time (s)'); ylabel('envelope (\muV)');
title(sprintf('(a) Burst detection, S1 T5 (biceps curl): period %.2f s, one 1 s window per red marker', R.period));
subplot(3, 2, [3 4]); hold on;
cols = lines(3);
for k = [2 3 1]
    [t, V, flat] = get_source(R, k); x = squeeze(V(~flat, R.target, jBest)); t = t(~flat);
    b = t <= t(1) + baseSec;
    if jBest <= 2, x = 100*x/median(x(b)); else, x = log(x/median(x(b))); end
    plot(t, x, '.', 'Color', cols(k, :), 'MarkerSize', 5, 'DisplayName', srcNames{k});
    plot(t, smoothdata(x, 'rloess', max(30, 0.3*(t(end)-t(1))), 'SamplePoints', t), '-', ...
        'Color', cols(k, :), 'LineWidth', 2, 'HandleVisibility', 'off');
end
xlabel('time (s)'); ylabel(idxNames{jBest}); legend('Location', 'best');
title(sprintf('(b) %s of the target muscle, S1 T5: three windowings with their robust trend', idxNames{jBest}));
for g = 2:3
    subplot(3, 2, 4 + g - 1);
    bar(squeeze(S.medTNRt(g, :, :))'); set(gca, 'XTickLabel', idxNames);
    ylabel('median TNR_{total}'); legend(srcNames, 'Location', 'southoutside', 'Orientation', 'horizontal');
    title(sprintf('(%s) Trend-to-noise, %s', char('c' + g - 2), gName{g}));
end
exportgraphics(fig, fullfile(P.figDir, 'F22_measurement_quality.png'), 'Resolution', 120);
fprintf('figure saved\n');

function [t, V, flat] = get_source(R, k)
    if k == 1, t = R.burst.t; V = R.burst.V; flat = R.flatBurst;
    else, t = R.slide{k-1}.t; V = R.slide{k-1}.V; flat = R.slide{k-1}.flat; end
end

function s = ternary(c, a, b)
    if c, s = a; else, s = b; end
end
