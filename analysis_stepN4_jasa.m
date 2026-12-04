% analysis_stepN4_jasa.m
% New objective, Step N4 (EXPLORATORY): how MNF/MDF relate to RMS, and whether a
% joint spectrum-amplitude index (JASA) predicts better than MNF alone.
% Rules fixed in analysis_plan_v2.md (exploratory extension), before this run.
%
%   (i)   Spearman rho of 10 s block means: dMNF vs dRMS and dMDF vs dRMS, per
%         trial and muscle; target: per-subject mean rho, exact sign-flip test
%   (ii)  JASA quadrants of the target muscle in the first/middle/last third
%   (iii) JASA index J = dRMS/sigRMS - dMNF/sigMNF (sigmas from Step N0):
%         Aim 1 rerun (J clock vs time clock and vs MNF clock, LOSO and leave one
%         movement out) and Aim 2 rerun ((c) + J slope over the first 30 s)
%
% Output: results/stepN4_jasa.txt, results/stepN4_jasa.mat,
%         results/figures/F26_mnf_rms_jasa.png

addpath(fullfile(fileparts(mfilename('fullpath')), 'lib'));
P = fatigue_params();
load(fullfile(P.proj, P.cyc.dir, 'cycles_all.mat'), 'TR');
B = muscle_blocks(TR, P);
A = aim1_prepare(TR, P);
assert(isequal([A.subject; A.trial], [B.subject; B.trial]), 'trial order differs');
n = numel(B); subj = [B.subject]'; type = [B.type]'; ET = [B.ET]';
rng(20261202);
ROLE = [1 0 1 2; 2 2 1 0; 0 3 3 3; 3 1 0 1; 3 0 1 1; 3 1 1 0];
roleName = {'target', 'synergist', 'antagonist', 'stabiliser'};

fid = fopen(fullfile(P.resDir, 'stepN4_jasa.txt'), 'w');
out = @(varargin) [fprintf(varargin{:}), fprintf(fid, varargin{:})];
out('Step N4 (exploratory): MNF/MDF vs RMS and the JASA index, %d trials\n', n);

% ---- (i) correlations ----
rhoMNF = nan(n, 4); rhoMDF = nan(n, 4);
for i = 1:n
    for m = 1:4
        rhoMNF(i, m) = corr(B(i).dMNF(:, m), B(i).dRMS(:, m), 'Type', 'Spearman');
        rhoMDF(i, m) = corr(B(i).dMDF(:, m), B(i).dRMS(:, m), 'Type', 'Spearman');
    end
end
roleOf = ROLE(type, :);
out('\n(i) Spearman rho of 10 s block means within each trial (negative = MNF falls while RMS rises)\n');
for r = 0:3
    k = roleOf == r;
    out('  %-11s MNF-RMS median %+.2f (negative in %2.0f%%), MDF-RMS median %+.2f (negative in %2.0f%%), n = %d\n', ...
        roleName{r+1}, median(rhoMNF(k)), 100*mean(rhoMNF(k) < 0), median(rhoMDF(k)), 100*mean(rhoMDF(k) < 0), nnz(k));
end
tgt = sub2ind([n 4], (1:n)', [B.target]');
rT = rhoMNF(tgt); rTd = rhoMDF(tgt);
us = unique(subj); msT = arrayfun(@(s) mean(rT(subj == s)), us); msTd = arrayfun(@(s) mean(rTd(subj == s)), us);
RT = signflip(msT); RTd = signflip(msTd);
out('  target, per-subject mean rho MNF-RMS %+.2f [%+.2f, %+.2f], sign-flip p = %.4f, negative in %d of 13 subjects\n', ...
    RT.mean, RT.ci, RT.p, nnz(msT < 0));
out('  target, per-subject mean rho MDF-RMS %+.2f [%+.2f, %+.2f], sign-flip p = %.4f, negative in %d of 13 subjects\n', ...
    RTd.mean, RTd.ci, RTd.p, nnz(msTd < 0));
tn = {'flex DA', 'ext DP', 'curl BB', 'abd DM', 'comp DA', 'comp DP'};
out('  target MNF-RMS rho by type:'); for t = 1:6, out(' %s %+.2f;', tn{t}, median(rT(type == t))); end; out('\n');

% ---- (ii) JASA quadrants of the target ----
Q = zeros(3, 4);   % thirds x {fatigue, recovery, force up, force down}
for i = 1:n
    m = B(i).target; th = min(3, floor(3*B(i).tb/B(i).ET) + 1);
    dm = B(i).dMNF(:, m); dr = B(i).dRMS(:, m);
    q = 1*(dm < 0 & dr > 0) + 2*(dm > 0 & dr < 0) + 3*(dm > 0 & dr > 0) + 4*(dm < 0 & dr < 0);
    for j = 1:3, for c = 1:4, Q(j, c) = Q(j, c) + nnz(th == j & q == c); end, end
end
Qp = 100*Q./sum(Q, 2);
out('\n(ii) JASA quadrants of the target muscle, %% of 10 s blocks\n');
out('  %-14s %8s %9s %9s %10s\n', 'third', 'fatigue', 'recovery', 'force up', 'force down');
thn = {'first', 'middle', 'last'};
for j = 1:3, out('  %-14s %7.0f%% %8.0f%% %8.0f%% %9.0f%%\n', thn{j}, Qp(j, :)); end

% ---- (iii) JASA index in Aim 1 ----
AJ = A;
for i = 1:n
    cJ = movmean(B(i).J, [20 0], 'SamplePoints', B(i).tw); cJ(B(i).tw < 20) = NaN;
    AJ(i).c = cJ;
end
t1 = [A.t1]';
[pE, pT, use] = clock_predict(A, t1, 'loso');
pJ = clock_predict(AJ, t1, 'loso');
eE = abs(pE - t1); eT = abs(pT - t1); eJ = abs(pJ - t1);
RJT = subject_test(eT, eJ, subj); RJE = subject_test(eE, eJ, subj);
[pE2, pT2] = clock_predict(A, t1, 'lomo'); pJ2 = clock_predict(AJ, t1, 'lomo');
eE2 = abs(pE2 - t1); eT2 = abs(pT2 - t1); eJ2 = abs(pJ2 - t1);
RJT2 = subject_test(eT2, eJ2, subj); RJE2 = subject_test(eE2, eJ2, subj);
out('\n(iii-a) Aim 1 rerun with the JASA clock (%d trials)\n', nnz(use));
out('  LOSO median abs error: time %.1f s, MNF clock %.1f s, JASA clock %.1f s\n', median(eT(use)), median(eE(use)), median(eJ(use)));
out('    JASA - time: D %+.1f s [%+.1f, %+.1f], p = %.4f (exploratory); JASA better in %d of 13\n', RJT.meanD, RJT.ci, RJT.p, nnz(RJT.D < 0));
out('    JASA - MNF : D %+.1f s [%+.1f, %+.1f], p = %.4f (exploratory); JASA better in %d of 13\n', RJE.meanD, RJE.ci, RJE.p, nnz(RJE.D < 0));
out('  New exercise median abs error: time %.1f s, MNF clock %.1f s, JASA clock %.1f s\n', median(eT2(use)), median(eE2(use)), median(eJ2(use)));
out('    JASA - time: D %+.1f s [%+.1f, %+.1f]; JASA - MNF: D %+.1f s [%+.1f, %+.1f]\n', RJT2.meanD, RJT2.ci, RJE2.meanD, RJE2.ci);

% ---- (iii) JASA index in Aim 2 ----
[y, inten, rateM] = deal(nan(n, 1)); rateJ = nan(n, 1);
for i = 1:n
    y(i) = log(ET(i) - 30);
    b = A(i).tw <= 15; inten(i) = log(mean(A(i).rmsMVC(b)));
    k = A(i).tw <= 30;
    rateM(i) = theil_sen(A(i).tw(k), A(i).x(k));
    rateJ(i) = theil_sen(B(i).tw(k), B(i).J(k));
end
D6 = dummyvar(categorical(type)); D6 = D6(:, 2:end);
Xc = [ones(n, 1) D6 inten]; Xd = [Xc rateM]; XJ = [Xc rateJ];
pc = loso(Xc, y, subj); pd = loso(Xd, y, subj); pj = loso(XJ, y, subj);
rem = ET - 30; ec = abs(exp(pc) - rem); ed = abs(exp(pd) - rem); ej = abs(exp(pj) - rem);
R2 = @(p) 1 - sum((y - p).^2)/sum((y - mean(y)).^2);
RJ2 = subject_test(ec, ej, subj);
out('\n(iii-b) Aim 2 rerun: remaining time after 30 s\n');
out('  (c) type+intensity R2 %.2f, error %.1f s; (d) + MNF rate R2 %.2f, %.1f s; (dJ) + JASA rate R2 %.2f, %.1f s\n', ...
    R2(pc), median(ec), R2(pd), median(ed), R2(pj), median(ej));
out('  (dJ) - (c): D %+.1f s [%+.1f, %+.1f], p = %.4f (exploratory)\n', RJ2.meanD, RJ2.ci, RJ2.p);
fclose(fid);
save(fullfile(P.resDir, 'stepN4_jasa.mat'), 'rhoMNF', 'rhoMDF', 'RT', 'RTd', 'Q', 'Qp', 'RJT', 'RJE', ...
    'RJT2', 'RJE2', 'RJ2', 'eJ', 'eE', 'eT', 'use');

% ---- figure F26 ----
fig = figure('Visible', 'off', 'Position', [0 0 1300 800]);
subplot(2, 3, 1);
ex = find([B.subject] == 1 & [B.trial] == 5);
b = B(ex); m = b.target;
scatter(b.dRMS(:, m), b.dMNF(:, m), 25, b.tb/b.ET, 'filled'); colormap(gca, parula); cb = colorbar; cb.Label.String = 't / ET';
xline(0, 'k:'); yline(0, 'k:'); xlabel('\Delta RMS (% of start)'); ylabel('\Delta MNF (% of start)');
title('(a) JASA plane, S1 T5 (biceps curl), 10 s blocks');
text(0.95, 0.05, 'fatigue', 'Units', 'normalized', 'HorizontalAlignment', 'right');
subplot(2, 3, 2); hold on;
for r = 0:3
    k = roleOf == r;
    plot(r + 1 + 0.3*(rand(nnz(k), 1) - 0.5), rhoMNF(k), '.', 'MarkerSize', 6);
    plot(r + 1 + [-0.25 0.25], median(rhoMNF(k))*[1 1], 'k-', 'LineWidth', 2);
end
yline(0, 'k:'); set(gca, 'XTick', 1:4, 'XTickLabel', roleName); xlim([0.5 4.5]);
ylabel('Spearman \rho (MNF vs RMS)'); title('(b) MNF-RMS correlation within trials');
subplot(2, 3, 3);
bar(Qp, 'stacked'); set(gca, 'XTickLabel', thn); ylabel('% of blocks');
legend({'fatigue (MNF-, RMS+)', 'recovery (MNF+, RMS-)', 'force up (++)', 'force down (--)'}, 'Location', 'southoutside');
title('(c) JASA quadrants, target muscle');
subplot(2, 3, [4 5]);
M = [median(eT(use)) median(eE(use)) median(eJ(use)); median(eT2(use)) median(eE2(use)) median(eJ2(use))];
bar(M); set(gca, 'XTickLabel', {'known exercise (LOSO)', 'new exercise (leave one movement out)'});
ylabel('median abs error of the level-1 report (s)'); legend('time clock', 'MNF clock', 'JASA clock', 'Location', 'northwest');
title('(d) Aim 1 rerun with the JASA clock');
subplot(2, 3, 6);
bar([R2(pc) R2(pd) R2(pj)]); set(gca, 'XTickLabel', {'(c)', '(d) MNF', '(dJ) JASA'});
ylabel('LOSO R^2, log remaining time'); title('(e) Aim 2 rerun');
exportgraphics(fig, fullfile(P.figDir, 'F26_mnf_rms_jasa.png'), 'Resolution', 120);
fprintf('figure saved\n');

function p = loso(X, y, subj)
    p = nan(size(y));
    for s = unique(subj)', te = subj == s; b = X(~te, :)\y(~te); p(te) = X(te, :)*b; end
end

function s = theil_sen(x, y)
    [I, J] = find(triu(true(numel(x)), 1));
    s = median((y(J) - y(I))./(x(J) - x(I)));
end

function R = signflip(v)
    v = v(:); n = numel(v);
    signs = 1 - 2*(dec2bin(0:2^n - 1, n) == '1');
    R.mean = mean(v); R.p = mean(abs(signs*v/n) >= abs(R.mean) - 1e-12);
    R.ci = prctile(mean(v(randi(n, n, 10000)), 1), [2.5 97.5]);
end
