% classify_freq_only_warning.m  (exploratory, 2026-12-22)
% The final test (classify_unsupervised_warning.m) rerun with FREQUENCY inputs
% only: target MNFrel, target MDFrel, helper MNFrel, helper MDFrel (4 inputs).
% The two log RMSrel and the two log RMS %MVC inputs are left out.
% Everything else is identical to the final model: k-means k = 2
% (lib/kmeans_fit.m), score d_fresh/(d_fresh + d_fatigued), 15 s trailing
% mean, alarm at score >= 0.5 latched, the same 78 folds (new person + new
% exercise), the same seed, 60 s primary and 120 s secondary scoring.
% Chosen after the main result was known, so it is an exploratory check,
% not a replacement test (logged as a deviation in the analysis plan, 2026-12-22).
% Compares paired, per person, with the saved final model (results/final_warning.mat,
% made by classify_unsupervised_warning.m). The final model and the app are not changed.
% Output: results/freq_only_warning.txt, results/freq_only_warning.mat,
%         results/figures/Fig07_freq_only_warning.png

addpath(fullfile(fileparts(mfilename('fullpath')), 'lib'));
P = fatigue_params(); rng(20261206);
warning('off', 'stats:kmeans:FailedToConvergeRep'); warning('off', 'stats:kmeans:FailedToConverge');

S = load(fullfile(P.featDir, 'features_all.mat')); F = S.features;
keep = F.coverage >= P.minCoverage & ~(F.subject == 5 & F.trial == 10);
F = F(keep, :);
[~, o] = sortrows([F.subject, F.trial, F.t]); F = F(o, :);
subj = F.subject; key = F.subject*100 + F.trial; t = F.t; ET = F.duration; type = ceil(F.trial/2);
[IN, names] = clf_inputs(F{:, 10:37}, F.target, t, key, 'all', P);
keepIn = {'T_MNFrel', 'T_MDFrel', 'H_MNFrel', 'H_MDFrel'};
[tf, iKeep] = ismember(keepIn, names); assert(all(tf), 'frequency inputs not found');
IN = IN(:, iKeep); names = names(iKeep);
an = t >= 20;
IN = IN(an, :); subj = subj(an); key = key(an); t = t(an); ET = ET(an); type = type(an);
n = numel(t); subjects = unique(subj); nS = numel(subjects); trials = unique(key); nT = numel(trials);
kv = round(P.clf.voteSec/(P.winSec*(1 - P.overlap)));
tn = {'flex DA', 'ext DP', 'curl BB', 'abd DM', 'comp DA', 'comp DP'};

% ---- the saved 8-input final model, for the paired comparison ----
B = load(fullfile(P.resDir, 'final_warning.mat'));
assert(isequal(B.key, key) && isequal(B.t, t), 'windows differ from final_warning.mat');

% ---- 78 held-out models with the 4 frequency inputs ----
heldOut = cell(13, 6); raw = nan(n, 1);
for s = subjects'
    for m = 1:6
        te = subj == s & type == m; if ~any(te), continue; end
        tr = find(subj ~= s & type ~= m); tr = tr(1:P.clf.knnStep:end);
        mdl = kmeans_fit(IN(tr, :), names, P);
        heldOut{s, m} = mdl;
        raw(te) = kmeans_score(mdl, IN(te, :));
    end
end
PS = [raw, t];                                     % column 1 EMG score (4 inputs), column 2 elapsed time
for i = 1:nT, r = key == trials(i); PS(r, 1) = movmean(raw(r), [kv-1 0]); end
S8 = B.RES(1).PS(:, 1);                            % smoothed score of the 8-input final model

fid = fopen(fullfile(P.resDir, 'freq_only_warning.txt'), 'w');
out = @(varargin) [fprintf(varargin{:}), fprintf(fid, varargin{:})];
out('Exploratory rerun: final model with FREQUENCY inputs only (4: %s)\n', strjoin(names, ', '));
out('Same k-means k = 2, score, 15 s mean, alarm rule, 78 folds (new person + new exercise), seed 20261206\n');
out('Compared paired, per person, with the saved 8-input final model (results/final_warning.mat)\n');
out('%d windows, %d trials, %d subjects\n', n, nT, nS);

H = [60 120]; RES = struct();
cn = {'8 inputs (final model)', '4 inputs (MNF + MDF)', 'elapsed time (reference)'};
for h = 1:numel(H)
    y = double(ET - t <= H(h));
    SC = [S8, PS(:, 1), t];
    aucS = zeros(nS, 3);
    for j = 1:3, aucS(:, j) = arrayfun(@(s) auc(SC(subj == s, j), y(subj == s)), subjects); end
    out('\n===== Exhaustion within %d s (positives %.1f%%) =====\n', H(h), 100*mean(y));
    out('%-26s | pooled AUC | per-subject AUC mean (min-max), above 0.5\n', 'Score');
    for j = 1:3
        out('%-26s | %.3f      | %.3f (%.2f-%.2f), %d of %d\n', cn{j}, auc(SC(:, j), y), mean(aucS(:, j)), ...
            min(aucS(:, j)), max(aucS(:, j)), nnz(aucS(:, j) > 0.5), nS);
    end
    R4 = signflip(aucS(:, 2) - 0.5);
    out('4 inputs vs chance: %+.3f [%+.3f, %+.3f], exact sign-flip p = %.4f\n', R4.mean, R4.ci, R4.p);
    Rd = signflip(aucS(:, 1) - aucS(:, 2));
    out('8 inputs - 4 inputs: D = %+.3f [%+.3f, %+.3f], p = %.4f, 8 inputs higher in %d of %d subjects\n', ...
        Rd.mean, Rd.ci, Rd.p, nnz(aucS(:, 1) > aucS(:, 2)), nS);
    Rt = signflip(aucS(:, 2) - aucS(:, 3));
    out('4 inputs - elapsed time: D = %+.3f [%+.3f, %+.3f], p = %.4f, 4 inputs higher in %d of %d subjects\n', ...
        Rt.mean, Rt.ci, Rt.p, nnz(aucS(:, 2) > aucS(:, 3)), nS);
    aucT = zeros(6, 3);
    out('  AUC per held-out movement type (8 / 4 inputs / time):');
    for m = 1:6
        r = type == m; aucT(m, :) = [auc(S8(r), y(r)), auc(PS(r, 1), y(r)), auc(t(r), y(r))];
        out(' %s %.2f/%.2f/%.2f;', tn{m}, aucT(m, :));
    end
    out('\n  per subject (8 / 4):');
    for i = 1:nS, out(' S%d %.2f/%.2f;', subjects(i), aucS(i, 1:2)); end
    out('\n');
    RES(h).H = H(h); RES(h).aucS = aucS; RES(h).R4 = R4; RES(h).Rd = Rd; RES(h).Rt = Rt;
    RES(h).aucT = aucT; RES(h).PS = PS; RES(h).y = y;
end

% ---- C-index, no cut-off: does the window with less time left score higher? ----
TL = ET - t; CI = zeros(nS, 3); SC = [S8, PS(:, 1), t];
for i = 1:nS
    r = subj == subjects(i);
    for j = 1:3, CI(i, j) = cindex(SC(r, j), TL(r)); end
end
out('\n===== C-index (all pairs of windows of one person, no cut-off) =====\n');
for j = 1:3
    out('%-26s | mean %.3f (%.2f-%.2f), above 0.5 in %d of %d\n', cn{j}, mean(CI(:, j)), min(CI(:, j)), ...
        max(CI(:, j)), nnz(CI(:, j) > 0.5), nS);
end
Rc = signflip(CI(:, 1) - CI(:, 2));
out('8 inputs - 4 inputs: D = %+.3f [%+.3f, %+.3f], p = %.4f, 8 inputs higher in %d of %d subjects\n', ...
    Rc.mean, Rc.ci, Rc.p, nnz(CI(:, 1) > CI(:, 2)), nS);

% ---- alarm ----
lead = nan(nT, 2); share = nan(nT, 4); SA = [S8, PS(:, 1)];
for i = 1:nT
    r = find(key == trials(i)); f = t(r)./ET(r);
    for j = 1:2
        q = find(SA(r, j) >= 0.5, 1);
        if ~isempty(q), lead(i, j) = ET(r(1)) - t(r(q)); end
        share(i, 2*j - 1) = mean(SA(r(f <= 0.2), j) >= 0.5); share(i, 2*j) = mean(SA(r(f >= 0.8), j) >= 0.5);
    end
end
out('\n===== Alarm (score >= 0.5, latched), %d trials =====\n', nT);
for j = 1:2
    L = lead(:, j);
    out('%-26s | fires in %d (%.0f%%), none %.0f%% | lead median %.0f s (IQR %.0f-%.0f) | fatigued share first/last 20%%: %.0f%% / %.0f%%\n', ...
        cn{j}, nnz(~isnan(L)), 100*mean(~isnan(L)), 100*mean(isnan(L)), median(L, 'omitnan'), prctile(L, [25 75]), ...
        100*mean(share(:, 2*j - 1), 'omitnan'), 100*mean(share(:, 2*j), 'omitnan'));
end
both = ~isnan(lead(:, 1)) & ~isnan(lead(:, 2));
out('Trials with an alarm in both: %d; 4-input alarm earlier in %d, later in %d, same time in %d; median difference (4 - 8 inputs lead) %+.0f s\n', ...
    nnz(both), nnz(lead(both, 2) > lead(both, 1)), nnz(lead(both, 2) < lead(both, 1)), nnz(lead(both, 2) == lead(both, 1)), ...
    median(lead(both, 2) - lead(both, 1)));
out('Alarm in 8 only: %d trials; in 4 only: %d trials\n', nnz(~isnan(lead(:, 1)) & isnan(lead(:, 2))), ...
    nnz(isnan(lead(:, 1)) & ~isnan(lead(:, 2))));

% ---- centres (mean over the 78 held-out models, input units) ----
C4 = zeros(2, numel(names)); C8 = zeros(2, numel(B.names)); k = 0;
for s = 1:13
    for m = 1:6
        if isempty(heldOut{s, m}), continue; end
        k = k + 1; C4 = C4 + heldOut{s, m}.Craw; C8 = C8 + B.heldOut{s, m}.Craw;
    end
end
C4 = C4/k; C8 = C8/k;
out('\nCentres fresh -> fatigued, mean of %d held-out models (MNF/MDF in %% of start; RMS as exp(log) %% of start or %% MVC)\n', k);
out('  4 inputs:'); for d = 1:numel(names), out(' %s %.1f -> %.1f;', names{d}, C4(1, d), C4(2, d)); end
out('\n  8 inputs:');
for d = 1:numel(B.names)
    c = C8(:, d); if contains(B.names{d}, 'log'), c = exp(c); end
    out(' %s %.1f -> %.1f;', B.names{d}, c(1), c(2));
end
out('\n');
fclose(fid);
save(fullfile(P.resDir, 'freq_only_warning.mat'), 'RES', 'CI', 'lead', 'share', 'heldOut', 'names', ...
    'subjects', 'trials', 'key', 't', 'ET', 'subj', 'type');

% ---- figure Fig07 ----
r1 = RES(1);
fig = figure('Visible', 'off', 'Position', [0 0 1300 430]);
subplot(1, 3, 1);
for s = 1:nS
    plot([1 2 3], r1.aucS(s, [3 2 1]), '-o', 'Color', [0.18 0.46 0.71], 'MarkerFaceColor', [0.18 0.46 0.71]); hold on;
end
yline(0.5, 'k:'); xlim([0.6 3.4]); ylim([0.2 1]);
set(gca, 'XTick', 1:3, 'XTickLabel', {'elapsed time', 'MNF+MDF (4)', 'final (8)'});
ylabel('per-subject AUC, 60 s (new person, new exercise)');
title(sprintf('(a) Mean %.3f / %.3f / %.3f', mean(r1.aucS(:, [3 2 1]))));
subplot(1, 3, 2);
bar(r1.aucT); set(gca, 'XTickLabel', tn); yline(0.5, 'k:'); ylim([0.2 1]);
ylabel('AUC'); legend('final (8)', 'MNF+MDF (4)', 'elapsed time', 'Location', 'northeast'); title('(b) Per held-out movement');
subplot(1, 3, 3);
edges = 0:30:630;
histogram(clip600(lead(:, 1)), edges, 'DisplayStyle', 'stairs', 'LineWidth', 1.5, 'EdgeColor', [0.18 0.46 0.71]); hold on;
histogram(clip600(lead(:, 2)), edges, 'DisplayStyle', 'stairs', 'LineWidth', 1.5, 'EdgeColor', [0.85 0.37 0.01]);
xlabel('alarm lead before exhaustion (s; last bar >= 600)'); ylabel('trials');
legend(sprintf('final (8): %.0f%% fire, median %.0f s', 100*mean(~isnan(lead(:, 1))), median(lead(:, 1), 'omitnan')), ...
    sprintf('MNF+MDF (4): %.0f%% fire, median %.0f s', 100*mean(~isnan(lead(:, 2))), median(lead(:, 2), 'omitnan')), ...
    'Location', 'northeast');
title('(c) Alarm lead');
exportgraphics(fig, fullfile(P.figDir, 'Fig07_freq_only_warning.png'), 'Resolution', 120);
fprintf('figure saved\n');

function x = clip600(x)
    % leads above 600 s go into the last bar; NaN (no alarm) stays out (min(NaN, 600) would give 600)
    x(x > 600) = 600;
end

function a = auc(score, y)
    y = y(:) == 1; npos = nnz(y); nneg = nnz(~y);
    if npos == 0 || nneg == 0, a = NaN; return; end
    r = tiedrank(score(:));
    a = (sum(r(y)) - npos*(npos + 1)/2)/(npos*nneg);
end

function c = cindex(s, tl)
    % pairs with different time left; concordant if the one with less time left scores higher; ties in score count 1/2
    s = s(:); tl = tl(:); conc = 0; tie = 0; tot = 0;
    for i = 1:numel(s) - 1
        j = i+1:numel(s); dt = sign(tl(j) - tl(i)); ds = sign(s(i) - s(j));
        u = dt ~= 0; v = ds(u).*dt(u);
        conc = conc + nnz(v > 0); tie = tie + nnz(v == 0); tot = tot + nnz(u);
    end
    c = (conc + 0.5*tie)/tot;
end

function R = signflip(v)
    v = v(:); v = v(~isnan(v)); n = numel(v);
    signs = 1 - 2*(dec2bin(0:2^n - 1, n) == '1');
    R.mean = mean(v); R.p = mean(abs(signs*v/n) >= abs(R.mean) - 1e-12);
    R.ci = prctile(mean(v(randi(n, n, 10000)), 1), [2.5 97.5]);
end
