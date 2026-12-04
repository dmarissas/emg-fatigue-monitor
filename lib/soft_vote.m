function [yMono, ySoft] = soft_vote(post, trialId, P)
%SOFT_VOTE  Causal soft vote over time, then "never step down".
%   [yMono, ySoft] = soft_vote(post, trialId, P), rows sorted by time
%   inside each trial:
%     ySoft  most likely level after averaging the class probabilities over
%            the last P.clf.voteSec seconds of the same trial
%     yMono  ySoft with "never step down" (running maximum in the trial)
%   Only past windows are used, so the app can do the same live. Unlike
%   SMOOTH_LEVELS, a confident window counts more than an unsure one.

    k = max(1, round(P.clf.voteSec/(P.winSec*(1 - P.overlap))));
    lv = P.clf.levels;
    ySoft = zeros(size(post, 1), 1); yMono = ySoft;
    [~, ~, g] = unique(trialId);
    for i = 1:max(g)
        r = find(g == i);
        A = movmean(post(r, :), [k-1 0], 1);
        A = A + (1:numel(lv))*1e-9;              % ties -> higher level
        [~, c] = max(A, [], 2);
        v = reshape(lv(c), [], 1);
        ySoft(r) = v;
        yMono(r) = cummax(v);
    end
end
