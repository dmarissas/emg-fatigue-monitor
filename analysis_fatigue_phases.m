% analysis_fatigue_phases.m  (Step 2b)
% MNF, MDF and RMS through the three reported stages in one picture:
%   level 0  fresh            from the start to the first report of level 1
%   level 1  getting tired    from the first level 1 to the first level 2
%   level 2  fatigued         from the first level 2 to the end (exhaustion)
% Trials differ in length (62 to 1490 s), so each trial's stage is
% stretched to the same width: 0-1 = level 0, 1-2 = level 1, 2-3 = level 2
% (time normalised within each stage). Each stage gets 10 bins; per trial
% the median of its windows in the bin, then the median over trials with
% the interquartile range. Values are % of the first 20 s (as in F3; RMS
% ratio x 100). Top panel MNF and MDF, bottom panel RMS.
% Every one of the 146 trials reaches level 2, so all trials are in every bin.
%
% Tests (subjects as units, n = 13): mean value in each stage, level 1
% below level 0 and level 2 below level 1 (sign tests); and per trial the
% change from the first to the last bin inside each stage.
%
% Outputs: results/figures/Fig01_fatigue_phases.png, results/step2b_stats.txt

addpath(fullfile(fileparts(mfilename('fullpath')), 'lib'));
P = fatigue_params();
logFile = fullfile(P.resDir, 'step2b_stats.txt');
if exist(logFile, 'file'), delete(logFile); end
diary(logFile);

S = load(fullfile(P.featDir, 'features_all.mat')); F = S.features;
M = F(F.coverage >= P.minCoverage, :);
[~, o] = sortrows([M.subject, M.trial, M.t]); M = M(o, :);
nF = numel(P.featNames);
col = @(m, name) (m-1)*nF + find(strcmp(P.featNames, name));
X = M{:, 10:37};
featList = {'MNFrel', 'MDFrel', 'RMSrel'};
TG = zeros(height(M), 3); HP = TG;
for j = 1:3
    for k = 1:4
        sel = M.target == k;
        TG(sel, j) = X(sel, col(k, featList{j}));
        HP(sel, j) = mean(X(sel, arrayfun(@(m) col(m, featList{j}), setdiff(1:4, k))), 2);
    end
end
TG(:, 3) = 100*TG(:, 3); HP(:, 3) = 100*HP(:, 3);   % RMS: ratio to the first 20 s -> % of first 20 s
V = [TG(:, 1:2), HP(:, 1:2), TG(:, 3), HP(:, 3)];
vName = {'Target MNF', 'Target MDF', 'Helper MNF', 'Helper MDF', 'Target RMS', 'Helper RMS'}; nV = 6;
key = M.subject*100 + M.trial; trials = unique(key); nT = numel(trials);
subjOf = floor(trials/100); subjects = unique(subjOf); nS = numel(subjects);
fprintf('Main set: %d windows, %d trials, %d subjects\n', height(M), nT, nS);

% ---------- stage position of every window ----------
nb = 10;                                     % bins per stage
B = nan(nT, 3*nb, nV);                       % trial x bin x measure
stageMean = nan(nT, 3, nV); stageLen = nan(nT, 3);
for i = 1:nT
    r = find(key == trials(i)); tt = M.t(r); yy = M.label(r); vv = V(r, :);
    assert(all(diff(yy) >= 0), 'labels go down in trial %d', trials(i));
    edgesT = [tt(1), tt(find(yy >= 1, 1)), tt(find(yy >= 2, 1)), tt(end) + 1];
    if numel(edgesT) < 4, continue; end      % (does not happen: every trial reaches level 2)
    for L = 0:2
        s = yy == L;
        stageLen(i, L+1) = edgesT(L+2) - edgesT(L+1);
        stageMean(i, L+1, :) = mean(vv(s, :), 1);
        u = (tt(s) - edgesT(L+1))/stageLen(i, L+1);          % 0..1 inside the stage
        b = min(nb, floor(u*nb) + 1) + L*nb;
        vs = vv(s, :);
        for j = unique(b)', B(i, j, :) = median(vs(b == j, :), 1); end
    end
end
fprintf('Stage length (s), median (IQR): level 0 %.0f (%.0f-%.0f), level 1 %.0f (%.0f-%.0f), level 2 %.0f (%.0f-%.0f)\n', ...
    [median(stageLen); prctile_cols(stageLen, 25); prctile_cols(stageLen, 75)]);
fprintf('Bins with data: %d to %d trials per bin (of %d)\n\n', min(sum(~isnan(B(:, :, 1)))), max(sum(~isnan(B(:, :, 1)))), nT);

% ---------- statistics ----------
stName = {'level 0 (fresh)', 'level 1 (getting tired)', 'level 2 (fatigued)'};
fprintf('=== Median over trials (%% of first 20 s) at the start, middle and end of each stage ===\n');
fprintf('%-11s', ''); for L = 0:2, fprintf(' | %-26s', stName{L+1}); end; fprintf('\n');
fprintf('%-11s', ''); for L = 0:2, fprintf(' | %-7s %-7s %-7s   ', 'start', 'middle', 'end'); end; fprintf('\n');
for v = 1:nV
    fprintf('%-11s', vName{v});
    for L = 0:2
        j = L*nb + [1 nb/2 nb];
        fprintf(' | %6.1f  %6.1f  %6.1f    ', median(B(:, j, v), 1, 'omitnan'));
    end
    fprintf('\n');
end

fprintf('\n=== Mean of each stage, subjects as units (median over the subject''s trials) ===\n');
fprintf('%-11s | level 0 | level 1 | level 2 | L1 < L0 in | sign p  | L2 < L1 in | sign p\n', 'Measure');
for v = 1:nV
    SM = zeros(nS, 3);
    for k = 1:nS, SM(k, :) = median(stageMean(subjOf == subjects(k), :, v), 1, 'omitnan'); end
    d1 = SM(:, 2) - SM(:, 1); d2 = SM(:, 3) - SM(:, 2);
    fprintf('%-11s | %6.1f  | %6.1f  | %6.1f  | %2d/13      | %.4f  | %2d/13      | %.4f\n', vName{v}, median(SM, 1), ...
        sum(d1 < 0), sign_test(d1), sum(d2 < 0), sign_test(d2));
end

fprintf('\n=== Change inside each stage, first to last bin (negative = frequency fell) ===\n');
fprintf('%-11s | stage                   | median change (IQR)       | fell in trials | subjects fell | sign p\n', 'Measure');
for v = 1:nV
    for L = 0:2
        d = B(:, L*nb + nb, v) - B(:, L*nb + 1, v);
        ds = arrayfun(@(s) median(d(subjOf == s), 'omitnan'), subjects);
        q = prctile_s(d, [25 75]);
        fprintf('%-11s | %-23s | %+6.1f (%+6.1f to %+6.1f) | %3d/%3d        | %2d/13         | %.4f\n', vName{v}, stName{L+1}, ...
            median(d, 'omitnan'), q, sum(d < 0), sum(~isnan(d)), sum(ds < 0), sign_test(ds));
    end
end
fprintf(['\nNotes: (1) values are %% of the first 20 s, which lies inside level 0 in every trial, so level 0 starts ', ...
    'near 100%% by construction. (2) MNF also falls with time and the stages follow each other in time, so this ', ...
    'shows the course of the decline, not that the reported level adds information beyond time (see R2).\n']);

% ---------- figure F19 ----------
blue = [0 0.447 0.741]; orange = [0.85 0.325 0.098]; grey = [0.40 0.40 0.40];
levelCol = [0.30 0.69 0.29; 1.00 0.75 0.00; 0.89 0.10 0.11];
x = ((1:3*nb) - 0.5)/nb;                     % bin centres on the 0-3 stage axis
fig = figure('Visible', 'off', 'Position', [0 0 1250 1100]);
tl = tiledlayout(fig, 2, 1, 'TileSpacing', 'compact', 'Padding', 'compact');
% top: frequency (MNF, MDF); bottom: amplitude (RMS)
ax = nexttile(tl);
draw_panel(ax, x, B, 1:4, vName, {blue, orange, grey, grey}, {'-', '-', '--', ':'}, [1 2], [76 104], ...
    stageLen, stName, levelCol, true);
title(ax, 'Frequency: MNF and MDF fall through all three stages', 'FontWeight', 'normal', 'FontSize', 12);
ax = nexttile(tl);
q = [prctile_cols(B(:, :, 5), 25), prctile_cols(B(:, :, 5), 75)];
ylR = [5*floor(min(q)/5), 5*ceil(max(q)/5)];
draw_panel(ax, x, B, 5:6, vName, {blue, grey}, {'-', '--'}, 1, ylR, stageLen, stName, levelCol, false);
title(ax, 'Amplitude: RMS drifts up a little (median about 100 to 105-115%), but not consistently across subjects', 'FontWeight', 'normal', 'FontSize', 12);
xlabel(ax, 'Progress through each reported stage (each stage stretched to the same width)');
title(tl, 'F19. EMG from fresh to fatigued (each trial''s reported stages lined up)', 'FontSize', 13);
exportgraphics(fig, fullfile(P.figDir, 'Fig01_fatigue_phases.png'), 'Resolution', 150); close(fig);
fprintf('\nSaved results/figures/Fig01_fatigue_phases.png\n');
diary off;

%% ---------- local functions ----------
function draw_panel(ax, x, B, vs, vName, cols, ls, bandOf, yl, stageLen, stName, levelCol, stageText)
% shaded stages, IQR bands for measures vs(bandOf), median lines for all measures vs
    hold(ax, 'on');
    for L = 0:2
        patch(ax, [L L+1 L+1 L], yl([1 1 2 2]), levelCol(L+1, :), 'FaceAlpha', 0.12, 'EdgeColor', 'none', 'HandleVisibility', 'off');
        if stageText
            text(ax, L + 0.5, yl(2) - 0.03*diff(yl), sprintf('%s\nmedian %.0f s', stName{L+1}, median(stageLen(:, L+1))), ...
                'HorizontalAlignment', 'center', 'VerticalAlignment', 'top', 'FontSize', 11, 'FontWeight', 'bold', ...
                'Color', 0.75*levelCol(L+1, :));
        end
    end
    for j = bandOf
        v = vs(j);
        q1 = prctile_cols(B(:, :, v), 25); q3 = prctile_cols(B(:, :, v), 75);
        fill(ax, [x, fliplr(x)], [q1, fliplr(q3)], cols{j}, 'FaceAlpha', 0.10, 'EdgeColor', 'none', 'HandleVisibility', 'off');
    end
    for j = 1:numel(vs)
        main = ismember(j, bandOf);
        plot(ax, x, median(B(:, :, vs(j)), 1, 'omitnan'), ls{j}, 'Color', cols{j}, 'LineWidth', 2.2 - 0.9*~main, ...
            'Marker', ternary(main, '.', 'none'), 'MarkerSize', 14);
    end
    xline(ax, [1 2], 'k-', {'first report of level 1', 'first report of level 2'}, 'LabelVerticalAlignment', 'bottom', ...
        'LabelOrientation', 'aligned', 'HandleVisibility', 'off', 'FontSize', 9);
    yline(ax, 100, ':', 'Color', [0.6 0.6 0.6], 'HandleVisibility', 'off');
    hold(ax, 'off'); grid(ax, 'on'); box(ax, 'on');
    xlim(ax, [0 3]); ylim(ax, yl);
    set(ax, 'XTick', 0:0.5:3, 'XTickLabel', {'start', '', 'level 1 report', '', 'level 2 report', '', 'end (exhaustion)'});
    ylabel(ax, '% of first 20 s (median over 146 trials; band = IQR)');
    legend(ax, vName(vs), 'Location', 'southwest');
end

function q = prctile_cols(A, p)
    q = nan(1, size(A, 2));
    for j = 1:size(A, 2), q(j) = prctile_s(A(:, j), p); end
end

function q = prctile_s(x, p)
    x = sort(x(~isnan(x)));
    if numel(x) < 2, q = nan(size(p)); return; end
    q = interp1(linspace(0, 100, numel(x)), x, p);
end

function p = sign_test(d)
    d = d(~isnan(d) & d ~= 0); n = numel(d); k = min(sum(d > 0), sum(d < 0));
    if n == 0, p = 1; return; end
    p = min(1, 2*sum(arrayfun(@(i) nchoosek(n, i), 0:k))/2^n);
end

function v = ternary(c, a, b)
    if c, v = a; else, v = b; end
end
