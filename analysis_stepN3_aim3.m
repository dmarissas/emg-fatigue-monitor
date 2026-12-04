% analysis_stepN3_aim3.m
% New objective, Step N3, Aim 3 (EXPLORATORY): do the non-target muscles take a
% larger share of the activity as the target muscle fatigues?
% Rules fixed in analysis_plan_v2.md (exploratory extension), before this run.
%
%   Outcome  per trial and non-target muscle: Theil-Sen slope of the 10 s block
%            means of L = log(RMS_m / RMS_target) (change from the first 15 s)
%            against t/ET (= change in log share from start to end of the trial)
%   Roles    synergist / antagonist / stabiliser per movement type (set before)
%   Test     per role: per-subject mean slope, exact sign-flip test, subject-
%            bootstrap CI; Holm across the 3 roles; H3: synergist slope > 0
%
% Output: results/stepN3_aim3.txt, results/stepN3_aim3.mat,
%         results/figures/F25_load_sharing.png

addpath(fullfile(fileparts(mfilename('fullpath')), 'lib'));
P = fatigue_params();
load(fullfile(P.proj, P.cyc.dir, 'cycles_all.mat'), 'TR');
B = muscle_blocks(TR, P);
rng(20261202);

% roles: rows = movement type 1..6, columns = BB DA DM DP; 0 target, 1 Syn, 2 Ant, 3 Stab
ROLE = [1 0 1 2; 2 2 1 0; 0 3 3 3; 3 1 0 1; 3 0 1 1; 3 1 1 0];
roleName = {'synergist', 'antagonist', 'stabiliser'};

rows = [];   % subject, trial, type, muscle, role, slope L, slope own MNF
for i = 1:numel(B)
    b = B(i); x = b.tb/b.ET;
    for m = 1:4
        r = ROLE(b.type, m); if r == 0, continue; end
        rows(end+1, :) = [b.subject, b.trial, b.type, m, r, theil_sen(x, b.L(:, m)), ...
                          theil_sen(x, b.dMNF(:, m))]; %#ok<SAGROW>
    end
end
subj = rows(:, 1); type = rows(:, 3); mus = rows(:, 4); role = rows(:, 5); sl = rows(:, 6); slMNF = rows(:, 7);

fid = fopen(fullfile(P.resDir, 'stepN3_aim3.txt'), 'w');
out = @(varargin) [fprintf(varargin{:}), fprintf(fid, varargin{:})];
out('Step N3, Aim 3 (exploratory): change in the share of non-target muscles, log(RMS_m/RMS_target)\n');
out('%d trials, %d muscle-trials. Slope = change in log share from start to end (exp(slope) = fold change)\n\n', numel(B), numel(sl));
pr = nan(1, 3); Rr = cell(1, 3);
for r = 1:3
    k = role == r; us = unique(subj(k));
    ms = arrayfun(@(s) mean(sl(k & subj == s)), us);
    Rr{r} = signflip(ms);
    pr(r) = Rr{r}.p;
    out('%-11s n = %3d muscle-trials, %2d subjects: median slope %+.3f (x%.2f), positive in %2.0f%% of trials;\n', ...
        roleName{r}, nnz(k), numel(us), median(sl(k)), exp(median(sl(k))), 100*mean(sl(k) > 0));
    out('            subject mean %+.3f, 95%% CI [%+.3f, %+.3f], sign-flip p = %.4f, positive in %d of %d subjects\n', ...
        Rr{r}.mean, Rr{r}.ci, Rr{r}.p, nnz(ms > 0), numel(ms));
end
[~, o] = sort(pr); lev = 0.05./(3:-1:1); sig = false(1, 3);
for k = 1:3, if pr(o(k)) <= lev(k), sig(o(k)) = true; else, break; end, end
out('Holm over the 3 roles: %s\n', strjoin(arrayfun(@(r) sprintf('%s %s', roleName{r}, ...
    ternary(sig(r), 'significant', 'n.s.')), 1:3, 'UniformOutput', false), ', '));

out('\nBy movement type and muscle (median slope, %% trials positive, own MNF slope in %% points):\n');
tn = {'flex DA', 'ext DP', 'curl BB', 'abd DM', 'comp DA', 'comp DP'};
for t = 1:6
    s = sprintf('  %-8s', tn{t});
    for m = 1:4
        k = type == t & mus == m;
        if any(k)
            s = [s sprintf(' %s(%s) %+.2f %3.0f%% MNF %+5.1f |', P.short{m}, roleName{ROLE(t, m)}(1:3), ...
                median(sl(k)), 100*mean(sl(k) > 0), median(slMNF(k)))]; %#ok<AGROW>
        end
    end
    out('%s\n', s);
end
% target's own amplitude, for context
tgtRMS = arrayfun(@(b) theil_sen(b.tb/b.ET, log(1 + b.dRMS(:, b.target)/100)), B);
out('\nContext: target log RMS slope median %+.3f, positive in %.0f%% of trials\n', median(tgtRMS), 100*mean(tgtRMS > 0));
synMNF = slMNF(role == 1);
out('Synergists'' own MNF slope median %+.1f points (falling in %.0f%%): they fatigue as well\n', ...
    median(synMNF), 100*mean(synMNF < 0));
fclose(fid);
save(fullfile(P.resDir, 'stepN3_aim3.mat'), 'rows', 'ROLE', 'Rr', 'pr', 'sig', 'tgtRMS');

% ---- figure F25 ----
fig = figure('Visible', 'off', 'Position', [0 0 1300 800]);
subplot(2, 2, 1); hold on;
cols = [0 0.45 0.74; 0.85 0.33 0.1; 0.47 0.67 0.19];
for r = 1:3
    k = role == r;
    swarm = r + 0.25*(rand(nnz(k), 1) - 0.5);
    plot(swarm, sl(k), '.', 'Color', cols(r, :), 'MarkerSize', 8);
    plot(r + [-0.2 0.2], median(sl(k))*[1 1], 'k-', 'LineWidth', 2);
end
yline(0, 'k:'); set(gca, 'XTick', 1:3, 'XTickLabel', roleName); xlim([0.5 3.5]);
ylabel('change in log share, start to end');
title('(a) Share of non-target muscles, per muscle-trial');
subplot(2, 2, 2); hold on;
for r = 1:3
    ci = Rr{r}.ci; errorbar(r, Rr{r}.mean, Rr{r}.mean - ci(1), ci(2) - Rr{r}.mean, 'o', ...
        'Color', cols(r, :), 'MarkerFaceColor', cols(r, :), 'LineWidth', 1.5);
end
yline(0, 'k:'); set(gca, 'XTick', 1:3, 'XTickLabel', roleName); xlim([0.5 3.5]);
ylabel('subject mean slope (95% CI)');
title(sprintf('(b) Per-subject means; Holm: %s', strjoin(roleName(sig), ', ')));
subplot(2, 2, [3 4]); hold on;
M = nan(6, 4);
for t = 1:6, for m = 1:4, k = type == t & mus == m; if any(k), M(t, m) = median(sl(k)); end, end, end
imagesc(M'); colormap(redblue_map()); clim([-1 1]*max(abs(M(:)))); colorbar;
set(gca, 'XTick', 1:6, 'XTickLabel', tn, 'YTick', 1:4, 'YTickLabel', P.short, 'YDir', 'reverse');
for t = 1:6, for m = 1:4
    if ROLE(t, m) == 0, text(t, m, 'target', 'HorizontalAlignment', 'center');
    else, text(t, m, sprintf('%s\n%+.2f', roleName{ROLE(t, m)}(1:3), M(t, m)), 'HorizontalAlignment', 'center'); end
end, end
xlim([0.5 6.5]); ylim([0.5 4.5]);
title('(c) Median change in log share by movement and muscle (red = share rises)');
exportgraphics(fig, fullfile(P.figDir, 'F25_load_sharing.png'), 'Resolution', 120);
fprintf('figure saved\n');

function s = theil_sen(x, y)
    ok = ~isnan(x) & ~isnan(y); x = x(ok); y = y(ok);
    [I, J] = find(triu(true(numel(x)), 1));
    s = median((y(J) - y(I))./(x(J) - x(I)));
end

function R = signflip(v)
    v = v(:); n = numel(v);
    signs = 1 - 2*(dec2bin(0:2^n - 1, n) == '1');
    R.mean = mean(v); R.p = mean(abs(signs*v/n) >= abs(R.mean) - 1e-12);
    R.ci = prctile(mean(v(randi(n, n, 10000)), 1), [2.5 97.5]);
end

function c = redblue_map()
    t = linspace(0, 1, 128)';
    c = [[t; ones(128, 1)], [t; flipud(t)], [ones(128, 1); flipud(t)]];
end

function s = ternary(c, a, b)
    if c, s = a; else, s = b; end
end
