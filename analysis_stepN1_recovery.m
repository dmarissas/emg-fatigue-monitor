% analysis_stepN1_recovery.m
% New objective, Step N1a: model-recovery simulation for Aim 1 (rules fixed in
% analysis_plan_v2.md). Uses the real MNF traces but NO labels: report times are
% simulated from two known generators, and the exact Aim 1 test is run on them.
%   Generator E: report when the EMG clock reaches a trial threshold
%                theta_type * exp(N(0, sigma^2)); theta_type = median over the
%                trials of that type of the clock at 0.35 * ET.
%   Generator T: report at tau_type * exp(N(0, sigma^2)) seconds (capped at ET);
%                tau_type = median over the trials of that type of 0.35 * ET.
% The test should pick the true generator: significant (p < 0.05) in the right
% direction in >= 80% of datasets and in the wrong direction in <= 5% (sigma 0.25).
%
% Output: results/stepN1_recovery.txt, results/stepN1_recovery.mat

addpath(fullfile(fileparts(mfilename('fullpath')), 'lib'));
P = fatigue_params();
load(fullfile(P.proj, P.cyc.dir, 'cycles_all.mat'), 'TR');
A = aim1_prepare(TR, P);
n = numel(A); ET = [A.ET]'; type = [A.type]'; subj = [A.subject]';
rng(20261202);
nSim = 200; sigmas = [0.25 0.5];

% generator parameters (label-free)
c35 = nan(n, 1);
for i = 1:n
    k = find(A(i).tw <= 0.35*ET(i), 1, 'last');
    if ~isempty(k), c35(i) = A(i).c(k); end
end
thetaType = arrayfun(@(m) median(c35(type == m), 'omitnan'), 1:6);
tauType = arrayfun(@(m) median(0.35*ET(type == m)), 1:6);

fid = fopen(fullfile(P.resDir, 'stepN1_recovery.txt'), 'w');
out = @(varargin) [fprintf(varargin{:}), fprintf(fid, varargin{:})];
out('Step N1a: model-recovery simulation for Aim 1 (%d trials, %d datasets per cell)\n', n, nSim);
out('theta_type (MNF drop, points) = %s\n', mat2str(thetaType, 3));
out('tau_type (s) = %s\n\n', mat2str(tauType, 3));

res = struct();
genNames = {'E (EMG state)', 'T (time)'};
for g = 1:2
    for si = 1:numel(sigmas)
        sg = sigmas(si);
        pv = nan(nSim, 1); mD = nan(nSim, 1); nUse = nan(nSim, 1);
        for r = 1:nSim
            z = exp(sg*randn(n, 1));
            t1 = nan(n, 1);
            for i = 1:n
                if g == 1
                    k = find(A(i).tw >= 20 & A(i).c >= thetaType(type(i))*z(i), 1);
                    if isempty(k), t1(i) = ET(i); else, t1(i) = A(i).tw(k); end
                else
                    t1(i) = min(tauType(type(i))*z(i), ET(i));
                end
            end
            [pE, pT, use] = clock_predict(A, t1, 'loso');
            R = subject_test(abs(pT - t1), abs(pE - t1), subj, 1);
            pv(r) = R.p; mD(r) = R.meanD; nUse(r) = nnz(use);
        end
        right = (g == 1 & mD < 0) | (g == 2 & mD > 0);
        okRight = mean(pv < 0.05 & right); okWrong = mean(pv < 0.05 & ~right);
        out('Generator %-14s sigma %.2f: significant right %3.0f%%, significant wrong %3.0f%%, median mean D %+6.1f s, trials used %.0f\n', ...
            genNames{g}, sg, 100*okRight, 100*okWrong, median(mD), median(nUse));
        res.right(g, si) = okRight; res.wrong(g, si) = okWrong; res.medD(g, si) = median(mD);
    end
end
pass = all(res.right(:, 1) >= 0.8) && all(res.wrong(:, 1) <= 0.05);
out('\nRECOVERY at sigma 0.25: %s\n', ternary(pass, 'PASS (the Aim 1 test can tell the generators apart)', ...
    'FAIL (Aim 1 is reported descriptively only)'));
fclose(fid);
save(fullfile(P.resDir, 'stepN1_recovery.mat'), 'res', 'thetaType', 'tauType', 'sigmas', 'nSim', 'pass');

function s = ternary(c, a, b)
    if c, s = a; else, s = b; end
end
