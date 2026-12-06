function [X, names] = clf_inputs(Xfeat, target, t, trialId, setName, P)
%CLF_INPUTS  Model input matrix.
%   [X, names] = clf_inputs(Xfeat, target, t, trialId, setName, P)
%     Xfeat    n x 28 window features from TRIAL_FEATURES (7 per muscle,
%              order P.featNames, muscles BB, DA, DM, DP)
%     target   n x 1 index of the trained muscle (1..4)
%     t        n x 1 elapsed time in the trial (s)
%     trialId  n x 1 trial grouping, rows sorted by time inside each trial
%              (the app passes ones(n,1))
%     setName  'all'   the 8 EMG inputs of the final model: MNFrel, MDFrel,
%                      log RMSrel, log RMSmvc of the target muscle and of the
%                      mean of the three helper muscles
%              'time'  log of elapsed time only (reference model in the test)
%
%   EMG inputs are averaged over the last P.clf.featSmoothSec seconds of
%   their own trial (trailing window, so only past data is used and the
%   app can compute the same thing live). RMS inputs and time are
%   log-transformed because they are skewed (trials last 62 to 1490 s).
%   The two log RMSmvc inputs are relative to the MVC reference, not to the
%   trial start. Used by classify_unsupervised_warning.m, save_exhaustion_model.m
%   and the app (app/fm_prepare.m).

    n = numel(t);
    switch setName
        case 'all'
            nF = numel(P.featNames);
            col = @(m, name) (m-1)*nF + find(strcmp(P.featNames, name));
            feats = {'MNFrel', 'MDFrel', 'RMSrel', 'RMSmvc'};
            isLog = [false false true true];
            lab = {'MNFrel', 'MDFrel', 'logRMSrel', 'logRMSmvc'};
            [TG, HP] = target_helper(Xfeat, target, col, feats);
            TG = trailing_mean(TG, trialId, P); HP = trailing_mean(HP, trialId, P);
            TG(:, isLog) = log(TG(:, isLog)); HP(:, isLog) = log(HP(:, isLog));
            X = [TG, HP]; names = [strcat('T_', lab), strcat('H_', lab)];
        case 'time'
            X = log(max(t(:), 1)); names = {'log_time'};
        otherwise
            error('clf_inputs: unknown input set "%s"', setName);
    end
    assert(size(X, 1) == n);
end

function [TG, HP] = target_helper(Xs, target, col, feats)
% target muscle value and mean of the three helper muscles, per feature
    n = size(Xs, 1); J = numel(feats);
    TG = zeros(n, J); HP = TG;
    for j = 1:J
        for k = 1:4
            sel = target == k;
            if ~any(sel), continue; end
            TG(sel, j) = Xs(sel, col(k, feats{j}));
            others = setdiff(1:4, k);
            HP(sel, j) = mean(Xs(sel, arrayfun(@(m) col(m, feats{j}), others)), 2);
        end
    end
end

function Y = trailing_mean(X, trialId, P)
    k = max(1, round(P.clf.featSmoothSec/(P.winSec*(1 - P.overlap))));
    Y = X;
    [~, ~, g] = unique(trialId);
    for i = 1:max(g)
        r = g == i;
        Y(r, :) = movmean(X(r, :), [k-1 0], 1);
    end
end
