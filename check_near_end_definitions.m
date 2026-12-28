% check_near_end_definitions.m  (check added after the main result, 2026-12-28)
% Does the result depend on how "near the end" is defined?
% Uses the saved held-out scores of the final model (results/final_warning.mat,
% made by classify_unsupervised_warning.m); nothing is refitted.
% For the EMG fatigue score and for elapsed time used directly as the score,
% the per-person AUC is computed under four definitions of "near the end":
%   1. the last 60 s of each trial   (planned, primary)
%   2. the last 120 s of each trial  (planned, second check)
%   3. the last 20% of each trial    (added afterwards)
%   4. no cut-off: concordance index over all pairs of windows of one person
%      with different time left (added afterwards)
% A fixed time before the end gives every trial the same number of positive
% windows. "The last 20%" takes most positives from long trials, which sit late
% in time, so it favours a clock.
% Output: results/near_end_definitions.txt

addpath(fullfile(fileparts(mfilename('fullpath')), 'lib'));
P = fatigue_params(); rng(20261206);
B = load(fullfile(P.resDir, 'final_warning.mat'));
t = B.t; ET = B.ET; subj = B.subj; subjects = B.subjects; nS = numel(subjects);
SC = [B.RES(1).PS(:, 1), t];                      % column 1 EMG score (15 s mean), column 2 elapsed time
TL = ET - t;                                       % time left until exhaustion

defs = {'last 60 s (planned, primary)', TL <= 60; ...
        'last 120 s (planned, second check)', TL <= 120; ...
        'last 20% of each trial (added afterwards)', TL <= 0.2*ET};

fid = fopen(fullfile(P.resDir, 'near_end_definitions.txt'), 'w');
out = @(varargin) [fprintf(varargin{:}), fprintf(fid, varargin{:})];
out('Per-person AUC of the final model (held-out scores) and of elapsed time, under four definitions of "near the end"\n');
out('%d windows, %d subjects\n\n', numel(t), nS);
out('%-44s | EMG score: mean (min-max), above 0.5 | elapsed time: mean (min-max) | EMG - time: D [95%% CI], p, EMG higher\n', 'Near the end means');

for d = 1:size(defs, 1)
    y = double(defs{d, 2}); A = zeros(nS, 2);
    for j = 1:2, A(:, j) = arrayfun(@(s) auc(SC(subj == s, j), y(subj == s)), subjects); end
    printrow(out, sprintf('%s (positives %.1f%%)', defs{d, 1}, 100*mean(y)), A, nS);
end

A = zeros(nS, 2);
for i = 1:nS
    r = subj == subjects(i);
    for j = 1:2, A(i, j) = cindex(SC(r, j), TL(r)); end
end
printrow(out, 'no cut-off: concordance index (added afterwards)', A, nS);
fclose(fid);

function printrow(out, label, A, nS)
    R = signflip(A(:, 1) - A(:, 2));
    out('%-44s | %.3f (%.2f-%.2f), %d of %d | %.3f (%.2f-%.2f) | %+.3f [%+.3f, %+.3f], p = %.4f, %d of %d\n', ...
        label, mean(A(:, 1)), min(A(:, 1)), max(A(:, 1)), nnz(A(:, 1) > 0.5), nS, ...
        mean(A(:, 2)), min(A(:, 2)), max(A(:, 2)), R.mean, R.ci, R.p, nnz(A(:, 1) > A(:, 2)), nS);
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
