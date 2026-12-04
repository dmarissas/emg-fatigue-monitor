% analysis_descriptive.m  (Step 2)
% Figures F1-F5 and the descriptive statistics R1-R3 for the main set
% (trials whose EMG covers at least 90% of the labelled time).
%
% Outputs: results/figures/F1..F5_*.png, results/step2_stats.txt,
%          results/step2_tables.mat, results/spectra_cache.mat (group spectra)

addpath(fullfile(fileparts(mfilename('fullpath')), 'lib'));
P = fatigue_params();
if ~exist(P.figDir, 'dir'), mkdir(P.figDir); end
logFile = fullfile(P.resDir, 'step2_stats.txt');
if exist(logFile, 'file'), delete(logFile); end
diary(logFile);

S = load(fullfile(P.featDir, 'features_all.mat')); F = S.features;
M = F(F.coverage >= P.minCoverage, :);
nF = numel(P.featNames);
col = @(m, name) (m-1)*nF + find(strcmp(P.featNames, name));
X = M{:, 10:end};                                      % n x 28 feature block

% target and helper (mean of the other three muscles) values per window
featList = {'MNFrel', 'MDFrel', 'RMSrel', 'RMSmvc'};
TG = zeros(height(M), numel(featList)); HP = TG;
for j = 1:numel(featList)
    for k = 1:4
        sel = M.target == k;
        TG(sel, j) = X(sel, col(k, featList{j}));
        others = setdiff(1:4, k);
        HP(sel, j) = mean(X(sel, arrayfun(@(m) col(m, featList{j}), others)), 2);
    end
end
trialKey = M.subject*100 + M.trial;
trials = unique(trialKey);
fprintf('Main set: %d windows, %d trials, %d subjects\n\n', height(M), numel(trials), numel(unique(M.subject)));

exS = 1; exT = 5;                                      % example trial: S1 T5, right biceps
blue = [0 0.447 0.741]; orange = [0.85 0.325 0.098]; grey = [0.6 0.6 0.6];
levelCol = [0.30 0.69 0.29; 1.00 0.75 0.00; 0.89 0.10 0.11];

%% ---------- F1: example trial, raw / filtered EMG and envelope ----------
D = load_trial(exS, exT, P);
fig = figure('Visible', 'off', 'Position', [0 0 1400 900]);
tl = tiledlayout(4, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
for m = 1:4
    y = bandfilt(D.emg(:, m), D.fs, P.band, P.notch);
    [env, tEnv] = emg_envelope(y, D.fs, 'LE', 5);
    nexttile([1 2]);
    plot(D.t, 1e3*y, 'Color', grey); hold on;
    plot(D.t(1) + tEnv, 1e3*env, 'Color', orange, 'LineWidth', 1.2); hold off;
    ylabel('mV'); xlim([0 D.t(end)]); grid on;
    title(sprintf('%s%s', P.longName{m}, repmat(' (target)', 1, m == D.target)));
    if m == 4, xlabel('Time (s)'); end
    nexttile;
    z = D.t >= 20 & D.t <= 26;
    plot(D.t(z), 1e3*D.emg(z, m), 'Color', [0.75 0.75 0.75]); hold on;
    plot(D.t(z), 1e3*y(z), 'Color', blue); hold off;
    xlim([20 26]); grid on; title('Zoom 20-26 s: raw (grey) vs filtered');
    if m == 4, xlabel('Time (s)'); end
end
title(tl, sprintf('F1. Subject %d, trial %d (right biceps curl): filtered EMG with 5 Hz linear envelope', exS, exT));
exportgraphics(fig, fullfile(P.figDir, 'F1_example_emg.png'), 'Resolution', 150); close(fig);

%% ---------- group spectra: first vs last 10% of each trial (target muscle) ----------
cacheFile = fullfile(P.resDir, 'spectra_cache.mat');
if exist(cacheFile, 'file')
    C = load(cacheFile);
else
    C.early = []; C.late = []; C.key = [];
    for i = 1:numel(trials)
        s = floor(trials(i)/100); tr = mod(trials(i), 100);
        Dt = load_trial(s, tr, P);
        y = bandfilt(Dt.emg(:, Dt.target), Dt.fs, P.band, P.notch);
        win = round(P.winSec*Dt.fs); hop = round(win*(1 - P.overlap));
        n = floor((numel(y) - win)/hop) + 1;
        Pw = [];
        for k = 1:n
            [f, p] = emg_spectrum(y((k-1)*hop + (1:win)), Dt.fs);
            b = f >= P.band(1) & f <= P.band(2);
            if isempty(Pw), Pw = zeros(nnz(b), n); fB = f(b); end
            Pw(:, k) = p(b)/sum(p(b));                 % each window's spectrum, normalised to unit power
        end
        e = 1:max(1, round(0.1*n)); l = n - numel(e) + 1:n;
        C.early(:, i) = mean(Pw(:, e), 2); C.late(:, i) = mean(Pw(:, l), 2); C.key(i) = trials(i);
        C.f = fB;
        fprintf('  spectra %d/%d\n', i, numel(trials));
    end
    save(cacheFile, '-struct', 'C');
end

%% ---------- F2: spectrum early vs late ----------
fig = figure('Visible', 'off', 'Position', [0 0 1300 480]);
tl = tiledlayout(1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
ix = find(C.key == exS*100 + exT);
sm = @(v) movmean(v, 9);                               % light smoothing for display only
nexttile;
plot(C.f, sm(C.early(:, ix)), 'Color', blue, 'LineWidth', 1.5); hold on;
plot(C.f, sm(C.late(:, ix)), 'Color', orange, 'LineWidth', 1.5);
mE = sum(C.f.*C.early(:, ix)); mL = sum(C.f.*C.late(:, ix));
xline(mE, '--', 'Color', blue); xline(mL, '--', 'Color', orange); hold off;
xlim([20 300]); grid on; xlabel('Frequency (Hz)'); ylabel('Share of power per bin');
legend(sprintf('First 10%% (MNF %.0f Hz)', mE), sprintf('Last 10%% (MNF %.0f Hz)', mL), '', '', 'Location', 'northeast');
title(sprintf('Example: subject %d, trial %d, biceps', exS, exT));
nexttile;
gE = mean(C.early, 2); gL = mean(C.late, 2);
plot(C.f, sm(gE), 'Color', blue, 'LineWidth', 1.5); hold on;
plot(C.f, sm(gL), 'Color', orange, 'LineWidth', 1.5);
xline(sum(C.f.*gE), '--', 'Color', blue); xline(sum(C.f.*gL), '--', 'Color', orange); hold off;
xlim([20 300]); grid on; xlabel('Frequency (Hz)');
legend(sprintf('First 10%% (MNF %.0f Hz)', sum(C.f.*gE)), sprintf('Last 10%% (MNF %.0f Hz)', sum(C.f.*gL)), '', '', 'Location', 'northeast');
title(sprintf('All %d trials, target muscle (mean of normalised spectra)', numel(C.key)));
title(tl, 'F2. Power spectrum early vs late in the trial: power moves to lower frequencies');
exportgraphics(fig, fullfile(P.figDir, 'F2_spectrum_early_late.png'), 'Resolution', 150); close(fig);
mnfE = sum(C.f.*C.early, 1); mnfL = sum(C.f.*C.late, 1);
fprintf('F2: spectral MNF first 10%% vs last 10%%: median %.1f -> %.1f Hz, lower in %d of %d trials\n\n', ...
    median(mnfE), median(mnfL), nnz(mnfL < mnfE), numel(mnfE));

%% ---------- F3: MNF/MDF over time ----------
fig = figure('Visible', 'off', 'Position', [0 0 1300 520]);
tl = tiledlayout(1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
nexttile;
q = M.subject == exS & M.trial == exT; tq = M.t(q); lq = M.label(q);
hold on;
for L = 0:2       % shade the reported fatigue level
    idx = find(lq == L);
    if ~isempty(idx), patch([tq(idx(1)) tq(idx(end)) tq(idx(end)) tq(idx(1))], [40 40 160 160], levelCol(L+1,:), ...
            'FaceAlpha', 0.12, 'EdgeColor', 'none', 'HandleVisibility', 'off'); end
end
k = M.target(find(q, 1));
plot(tq, X(q, col(k, 'MNFrel')), '.-', 'Color', blue, 'MarkerSize', 6);
plot(tq, X(q, col(k, 'MDFrel')), '.-', 'Color', orange, 'MarkerSize', 6);
for m = setdiff(1:4, k), plot(tq, movmean(X(q, col(m, 'MNFrel')), 15), 'Color', [grey 0.8]); end
hold off; ylim([50 130]); xlim([0 max(tq)]); grid on;
xlabel('Time (s)'); ylabel('% of first 20 s');
legend('Biceps MNF', 'Biceps MDF', 'Helper MNF (15 s mean)', 'Location', 'southwest');
title(sprintf('Example: subject %d, trial %d (green/yellow/red = reported level 0/1/2)', exS, exT));
nexttile;
edges = 0:0.1:1; nb = numel(edges) - 1;
TB = nan(numel(trials), nb); HB = TB;
for i = 1:numel(trials)
    q = trialKey == trials(i);
    b = discretize(M.tfrac(q), edges);
    yT = TG(q, 1); yH = HP(q, 1);
    for j = 1:nb
        TB(i, j) = median(yT(b == j));
        HB(i, j) = median(yH(b == j));
    end
end
xc = edges(1:end-1) + 0.05;
hold on;
errorbar(xc*100, mean(TB, 'omitnan'), std(TB, 'omitnan'), '-o', 'Color', blue, 'LineWidth', 1.5, 'MarkerFaceColor', blue);
errorbar(xc*100, mean(HB, 'omitnan'), std(HB, 'omitnan'), '-s', 'Color', grey, 'LineWidth', 1.5, 'MarkerFaceColor', grey);
hold off; grid on; xlim([0 100]);
xlabel('Trial progress (%)'); ylabel('MNF, % of first 20 s (mean ± SD over trials)');
legend('Target muscle', 'Helper muscles (mean of 3)', 'Location', 'southwest');
title(sprintf('All %d trials', numel(trials)));
title(tl, 'F3. Mean frequency falls as the trial goes on, in the target and the helper muscles');
exportgraphics(fig, fullfile(P.figDir, 'F3_mnf_over_time.png'), 'Resolution', 150); close(fig);

%% ---------- per-trial and per-subject summaries ----------
nT = numel(trials);
R = table('Size', [nT 9], 'VariableTypes', repmat({'double'}, 1, 9), 'VariableNames', ...
    {'subject', 'trial', 'target', 'rhoTime', 'rhoLabel', 'rhoPartial', 'slopePerMin', 'rhoTimeHelper', 'rhoLabelHelper'});
lvlT = nan(nT, 3, numel(featList)); lvlH = lvlT;       % per-trial medians by level
for i = 1:nT
    q = trialKey == trials(i);
    t = M.t(q); lab = M.label(q); y = TG(q, 1);
    R.subject(i) = floor(trials(i)/100); R.trial(i) = mod(trials(i), 100); R.target(i) = M.target(find(q, 1));
    rTY = spearman_rank(t, y); rLY = spearman_rank(lab, y); rTL = spearman_rank(t, lab);
    R.rhoTime(i) = rTY; R.rhoLabel(i) = rLY;
    R.rhoPartial(i) = (rLY - rTY*rTL)/sqrt((1 - rTY^2)*(1 - rTL^2));   % label vs MNF, time held fixed
    p = polyfit(t/60, y, 1); R.slopePerMin(i) = p(1);
    R.rhoTimeHelper(i) = spearman_rank(t, HP(q, 1)); R.rhoLabelHelper(i) = spearman_rank(lab, HP(q, 1));
    for L = 0:2
        z = lab == L;
        if any(z), lvlT(i, L+1, :) = median(TG(q & ismember(M.label, L), :), 1); lvlH(i, L+1, :) = median(HP(q & ismember(M.label, L), :), 1); end
    end
end
subj = unique(R.subject);
sT = nan(numel(subj), 3, numel(featList)); sH = sT;      % per-subject medians by level
for j = 1:numel(subj)
    q = M.subject == subj(j);
    for L = 0:2
        sT(j, L+1, :) = median(TG(q & M.label == L, :), 1);
        sH(j, L+1, :) = median(HP(q & M.label == L, :), 1);
    end
end

%% ---------- R1: medians by level, target vs helper ----------
fprintf('R1. Medians by reported fatigue level (all main-set windows)\n');
fprintf('%-10s %-7s %9s %9s %9s\n', 'feature', 'muscle', 'level 0', 'level 1', 'level 2');
r1f = {}; r1m = {}; r1v = [];
for j = 1:numel(featList)
    vt = arrayfun(@(L) median(TG(M.label == L, j)), 0:2);
    vh = arrayfun(@(L) median(HP(M.label == L, j)), 0:2);
    fprintf('%-10s %-7s %9.2f %9.2f %9.2f\n', featList{j}, 'target', vt);
    fprintf('%-10s %-7s %9.2f %9.2f %9.2f\n', featList{j}, 'helper', vh);
    r1f = [r1f; featList(j); featList(j)]; r1m = [r1m; {'target'}; {'helper'}]; r1v = [r1v; vt; vh]; %#ok<AGROW>
end
R1 = table(r1f, r1m, r1v, 'VariableNames', {'feature', 'muscle', 'level0to2'});

%% ---------- R2: per-trial trend statistics ----------
fprintf('\nR2. Per-trial statistics (%d trials), target muscle MNF (%% of start)\n', nT);
rep = @(v) fprintf('  median %6.2f, IQR %6.2f to %6.2f, negative in %3d of %d trials\n', ...
    median(v, 'omitnan'), prctile(v, 25), prctile(v, 75), nnz(v < 0), nnz(~isnan(v)));
fprintf('Spearman(time, MNF):'); rep(R.rhoTime);
fprintf('Spearman(label, MNF):'); rep(R.rhoLabel);
fprintf('Partial Spearman(label, MNF | time):'); rep(R.rhoPartial);
fprintf('MNF slope (%% of start per minute):'); rep(R.slopePerMin);
fprintf('Helper muscles, Spearman(time, MNF):'); rep(R.rhoTimeHelper);
fprintf('Helper muscles, Spearman(label, MNF):'); rep(R.rhoLabelHelper);
fprintf('\nBy target muscle, median Spearman(label, MNF) and slope:\n');
for k = 1:4
    q = R.target == k;
    fprintf('  %-18s %2d trials  rho %6.2f  slope %6.2f %%/min\n', P.longName{k}, nnz(q), ...
        median(R.rhoLabel(q), 'omitnan'), median(R.slopePerMin(q)));
end

%% ---------- R3: group tests over subjects ----------
fprintf('\nR3. Group tests, subjects as units (n = %d), per-subject medians\n', numel(subj));
R3 = table();
names = {'Target MNFrel', 'Target MDFrel', 'Target RMSrel', 'Target RMS %MVC', 'Helper MNFrel', 'Helper RMSrel'};
data = {sT(:,:,1), sT(:,:,2), sT(:,:,3), sT(:,:,4), sH(:,:,1), sH(:,:,3)};
for j = 1:numel(names)
    Y = data{j};
    [Q, pF] = friedman3(Y);
    d = Y(:, 3) - Y(:, 1);
    [pS, nDown] = sign_test(d);
    fprintf('  %-16s Friedman Q = %5.2f, p = %.4f | level 2 vs 0: lower in %2d of %d subjects, sign test p = %.4f\n', ...
        names{j}, Q, pF, nDown, numel(d), pS);
    R3 = [R3; table(names(j), Q, pF, nDown, pS)]; %#ok<AGROW>
end
dropT = sT(:, 1, 1) - sT(:, 3, 1); dropH = sH(:, 1, 1) - sH(:, 3, 1);
[pTH, nTH] = sign_test(dropH - dropT);
fprintf('  Target vs helper: MNF drop (level 0 -> 2) larger in the target muscle in %d of %d subjects, sign test p = %.4f\n', ...
    nTH, numel(dropT), pTH);
fprintf('  Median MNF drop level 0 -> 2: target %.1f points, helper %.1f points\n', median(dropT), median(dropH));

%% ---------- F4: box charts by level, per-trial medians ----------
fig = figure('Visible', 'off', 'Position', [0 0 1400 450]);
tl = tiledlayout(1, 4, 'TileSpacing', 'compact', 'Padding', 'compact');
ylab = {'MNF (% of first 20 s)', 'MDF (% of first 20 s)', 'RMS (× first 20 s)', 'RMS (% MVC)'};
for j = 1:4
    nexttile;
    vT = lvlT(:, :, j); vH = lvlH(:, :, j);
    g = [repmat(0:2, nT, 1); repmat(0:2, nT, 1)];
    who = categorical([repmat({'Target'}, nT, 3); repmat({'Helper'}, nT, 3)], {'Target', 'Helper'});
    v = [vT; vH];
    ok = ~isnan(v);
    boxchart(categorical(g(ok)), v(ok), 'GroupByColor', who(ok), 'MarkerStyle', 'none');
    grid on; xlabel('Reported fatigue level'); ylabel(ylab{j});
    if j == 1, legend('Location', 'southwest'); end
    if j <= 2, ylim([60 120]); elseif j == 3, ylim([0.4 2.2]); else, ylim([0 90]); end
end
title(tl, sprintf('F4. Features by reported fatigue level (one value per trial and level, %d trials)', nT));
exportgraphics(fig, fullfile(P.figDir, 'F4_features_by_level.png'), 'Resolution', 150); close(fig);

%% ---------- F5: per-subject lines ----------
fig = figure('Visible', 'off', 'Position', [0 0 700 520]);
hold on;
cmap = lines(numel(subj));
yl = sT(:, 3, 1); [~, o] = sort(yl);              % spread the end labels so they do not overlap
for i = 2:numel(o), yl(o(i)) = max(yl(o(i)), yl(o(i-1)) + 0.8); end
for j = 1:numel(subj)
    plot(0:2, sT(j, :, 1), '-o', 'Color', cmap(j, :), 'LineWidth', 1.2, 'MarkerFaceColor', cmap(j, :));
    text(2.06, yl(j), sprintf('S%d', subj(j)), 'Color', cmap(j, :), 'FontSize', 9);
end
plot(0:2, median(sT(:, :, 1)), 'k-', 'LineWidth', 3);
hold off; grid on; xlim([-0.2 2.4]); xticks(0:2);
xlabel('Reported fatigue level'); ylabel('Target MNF, % of first 20 s (subject median)');
title('F5. Each subject''s MNF by fatigue level (black = median of subjects)');
exportgraphics(fig, fullfile(P.figDir, 'F5_subject_mnf_by_level.png'), 'Resolution', 150); close(fig);

save(fullfile(P.resDir, 'step2_tables.mat'), 'R', 'R1', 'R3', 'sT', 'sH', 'lvlT', 'lvlH', 'featList');
diary off;

%% ---------- local functions ----------
function [Q, p] = friedman3(Y)
% Friedman test for an n x k matrix (rows = subjects, columns = conditions).
    Y = Y(all(~isnan(Y), 2), :);
    [n, k] = size(Y);
    Rk = zeros(n, k);
    for i = 1:n, [~, o] = sort(Y(i, :)); Rk(i, o) = 1:k; end
    Q = 12/(n*k*(k+1))*sum(sum(Rk, 1).^2) - 3*n*(k+1);
    p = chi2_upper(Q, k - 1);
end

function [p, nNeg] = sign_test(d)
% Exact two-sided sign test of the median difference against 0 (zeros dropped).
    d = d(~isnan(d) & d ~= 0); n = numel(d); nNeg = nnz(d < 0);
    kMin = min(nNeg, n - nNeg);
    p = min(1, 2*sum(arrayfun(@(i) nchoosek(n, i), 0:kMin))/2^n);
end
